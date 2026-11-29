//! Exact integer-DBU 2D orthogonal polygon boolean algebra, scanline slab
//! decomposition, and exposed boundary-edge extraction.

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use rustrcx_core::geom::Rect;
use std::collections::BTreeMap;

/// Outward normal direction of an exposed conductor boundary edge.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum EdgeDir {
    /// Left vertical face (outward normal `-X`).
    Left,
    /// Right vertical face (outward normal `+X`).
    Right,
    /// Bottom horizontal face (outward normal `-Y`).
    Down,
    /// Top horizontal face (outward normal `+Y`).
    Up,
}

/// One maximal exposed outer edge segment of a merged conductor region.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct BoundaryEdge {
    /// Coordinate along the normal axis (`x` for Left/Right, `y` for Down/Up).
    pub coord: i64,
    /// Start coordinate along the edge axis (`lo < hi`).
    pub lo: i64,
    /// End coordinate along the edge axis.
    pub hi: i64,
    /// Outward normal direction.
    pub dir: EdgeDir,
    /// Index of the owning canonical rectangle (or shape tag).
    pub owner: u32,
}

impl BoundaryEdge {
    /// Length of this exposed edge in DBU.
    #[inline]
    #[must_use]
    pub const fn len_dbu(self) -> i64 {
        self.hi - self.lo
    }

    /// Returns `true` if the edge is vertical (`Left` or `Right`).
    #[inline]
    #[must_use]
    pub const fn is_vertical(self) -> bool {
        matches!(self.dir, EdgeDir::Left | EdgeDir::Right)
    }
}

/// Convert an arbitrary closed polygon (`points` in DBU) into disjoint axis-aligned
/// rectangles via exact horizontal scanline decomposition.
///
/// - Axis-aligned 4/5-point boxes take an `O(1)` fast path.
/// - Orthogonal polygons produce exact area-preserving disjoint horizontal slabs.
/// - Non-orthogonal (45-degree / diagonal) edges are Manhattanized cleanly along
///   horizontal scanlines at exact integer midpoints (preserving area to sub-DBU).
#[must_use]
pub fn polygon_to_rects(points: &[[i64; 2]]) -> Vec<Rect> {
    if points.len() < 3 {
        return Vec::new();
    }
    // Strip closing duplicate vertex if present.
    let n = if points.len() > 1 && points.first() == points.last() {
        points.len() - 1
    } else {
        points.len()
    };
    if n < 3 {
        return Vec::new();
    }

    // O(1) fast path for axis-aligned rectangles (most GDSII shapes).
    if n == 4 {
        let mut xs = [points[0][0], points[1][0], points[2][0], points[3][0]];
        let mut ys = [points[0][1], points[1][1], points[2][1], points[3][1]];
        xs.sort_unstable();
        ys.sort_unstable();
        if xs[0] == xs[1] && xs[2] == xs[3] && ys[0] == ys[1] && ys[2] == ys[3] {
            let r = Rect::new(xs[0], ys[0], xs[2], ys[2]);
            return if r.has_area() { vec![r] } else { Vec::new() };
        }
    }

    // Collect distinct sorted Y coordinates.
    let mut ys: Vec<i64> = Vec::with_capacity(n);
    for p in &points[..n] {
        ys.push(p[1]);
    }
    ys.sort_unstable();
    ys.dedup();
    if ys.len() < 2 {
        return Vec::new();
    }

    let mut rects = Vec::new();
    let mut x_cross: Vec<i64> = Vec::with_capacity(16);

    for win in ys.windows(2) {
        let (y0, y1) = (win[0], win[1]);
        if y0 >= y1 {
            continue;
        }
        let y_mid2 = i128::from(y0) + i128::from(y1); // 2 * y_mid
        x_cross.clear();
        for i in 0..n {
            let a = points[i];
            let b = points[(i + 1) % n];
            let (lo, hi) = if a[1] < b[1] { (a, b) } else { (b, a) };
            if lo[1] == hi[1] {
                continue;
            }
            if i128::from(lo[1]) * 2 <= y_mid2 && y_mid2 < i128::from(hi[1]) * 2 {
                if lo[0] == hi[0] {
                    x_cross.push(lo[0]);
                } else {
                    let dy = i128::from(hi[1]) - i128::from(lo[1]);
                    let num =
                        (y_mid2 - i128::from(lo[1]) * 2) * (i128::from(hi[0]) - i128::from(lo[0]));
                    let x = i128::from(lo[0]) + (num / (2 * dy));
                    x_cross.push(x as i64);
                }
            }
        }
        x_cross.sort_unstable();
        for &[x0, x1] in x_cross.as_chunks::<2>().0 {
            if x0 < x1 {
                rects.push(Rect::new(x0, y0, x1, y1));
            }
        }
    }
    merge_vertical_slabs(rects)
}

/// Merge adjacent horizontal slabs that have identical `[lx, ux]` and abutting `y`.
fn merge_vertical_slabs(mut rects: Vec<Rect>) -> Vec<Rect> {
    if rects.len() <= 1 {
        return rects;
    }
    rects.sort_unstable_by_key(|r| (r.lx, r.ux, r.ly, r.uy));
    let mut out: Vec<Rect> = Vec::with_capacity(rects.len());
    for r in rects {
        if !r.has_area() {
            continue;
        }
        if let Some(last) = out.last_mut() {
            if last.lx == r.lx && last.ux == r.ux && last.uy >= r.ly {
                last.uy = last.uy.max(r.uy);
                continue;
            }
        }
        out.push(r);
    }
    out
}

/// Internal fast 2D spatial hash grid for O(N) rectangle overlap/boolean queries.
struct PolyGrid {
    cell: i64,
    bins: FxHashMap<(i64, i64), Vec<usize>>,
    oversized: Vec<usize>,
}

impl PolyGrid {
    fn build(rects: &[Rect]) -> Self {
        // Choose adaptive cell size ~4x typical rectangle size so each rect touches 1-4 bins.
        let mut spans: Vec<i64> = rects
            .iter()
            .step_by((rects.len() / 512).max(1))
            .map(|r| r.width().max(r.height()).max(1))
            .collect();
        spans.sort_unstable();
        let med = spans.get(spans.len() / 2).copied().unwrap_or(1000);
        let cell = (med.saturating_mul(4)).clamp(200, 100_000);
        let mut bins: FxHashMap<(i64, i64), Vec<usize>> = FxHashMap::default();
        let mut oversized = Vec::new();
        for (i, r) in rects.iter().enumerate() {
            let x0 = r.lx.div_euclid(cell);
            let x1 = r.ux.div_euclid(cell);
            let y0 = r.ly.div_euclid(cell);
            let y1 = r.uy.div_euclid(cell);
            if (x1 - x0 + 1).saturating_mul(y1 - y0 + 1) > 1024 {
                oversized.push(i);
                continue;
            }
            for x in x0..=x1 {
                for y in y0..=y1 {
                    bins.entry((x, y)).or_default().push(i);
                }
            }
        }
        Self {
            cell,
            bins,
            oversized,
        }
    }

    fn query(&self, r: Rect, out: &mut Vec<usize>) {
        out.clear();
        out.extend_from_slice(&self.oversized);
        let x0 = r.lx.div_euclid(self.cell);
        let x1 = r.ux.div_euclid(self.cell);
        let y0 = r.ly.div_euclid(self.cell);
        let y1 = r.uy.div_euclid(self.cell);
        if (x1 - x0 + 1).saturating_mul(y1 - y0 + 1) > 4096 {
            for list in self.bins.values() {
                out.extend_from_slice(list);
            }
        } else {
            for x in x0..=x1 {
                for y in y0..=y1 {
                    if let Some(list) = self.bins.get(&(x, y)) {
                        out.extend_from_slice(list);
                    }
                }
            }
        }
        out.sort_unstable();
        out.dedup();
    }
}

/// Exact scanline union of a single connected cluster of rectangles using `BTreeMap`
/// active X-intervals (`O((M + K) log M)`).
fn union_cluster_scanline(valid: &[Rect]) -> Vec<Rect> {
    if valid.len() <= 1 {
        return valid.to_vec();
    }
    let mut ys: Vec<i64> = Vec::with_capacity(valid.len() * 2);
    let mut events: Vec<(i64, bool, i64, i64)> = Vec::with_capacity(valid.len() * 2);
    for r in valid {
        ys.push(r.ly);
        ys.push(r.uy);
        events.push((r.ly, true, r.lx, r.ux));
        events.push((r.uy, false, r.lx, r.ux));
    }
    ys.sort_unstable();
    ys.dedup();
    events.sort_unstable_by_key(|e| (e.0, e.1));

    let mut active: BTreeMap<(i64, i64), usize> = BTreeMap::new();
    let mut slabs: Vec<Rect> = Vec::with_capacity(valid.len());
    let mut ev_idx = 0usize;

    for win in ys.windows(2) {
        let (y0, y1) = (win[0], win[1]);
        while ev_idx < events.len() && events[ev_idx].0 == y0 {
            let (_, entering, lx, ux) = events[ev_idx];
            ev_idx += 1;
            if entering {
                *active.entry((lx, ux)).or_insert(0) += 1;
            } else if let Some(cnt) = active.get_mut(&(lx, ux)) {
                if *cnt <= 1 {
                    active.remove(&(lx, ux));
                } else {
                    *cnt -= 1;
                }
            }
        }
        if active.is_empty() || y0 >= y1 {
            continue;
        }
        let mut iter = active.keys();
        let Some(&(mut cur_lx, mut cur_ux)) = iter.next() else {
            continue;
        };
        for &(lx, ux) in iter {
            if lx <= cur_ux {
                cur_ux = cur_ux.max(ux);
            } else {
                slabs.push(Rect::new(cur_lx, y0, cur_ux, y1));
                cur_lx = lx;
                cur_ux = ux;
            }
        }
        slabs.push(Rect::new(cur_lx, y0, cur_ux, y1));
    }
    merge_vertical_slabs(slabs)
}

/// Compute the exact canonical disjoint union of a set of rectangles (`OR`).
///
/// Uses spatial-grid connected-component partitioning so non-overlapping shapes bypass
/// global scanline slicing in `O(1)` while overlapping clusters solve in parallel via
/// exact Y-sweep with `BTreeMap` active X-interval merging.
#[must_use]
pub fn union_rects(input: &[Rect]) -> Vec<Rect> {
    let valid: Vec<Rect> = input.iter().copied().filter(|r| r.has_area()).collect();
    let n = valid.len();
    if n <= 1 {
        return valid;
    }
    if n <= 32 {
        return union_cluster_scanline(&valid);
    }

    // Group strictly-overlapping rectangles into connected components via DSU + PolyGrid.
    let grid = PolyGrid::build(&valid);
    let mut parent: Vec<usize> = (0..n).collect();
    let find = |p: &mut [usize], mut x: usize| -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    };
    let mut hits = Vec::with_capacity(32);
    for (i, &ri) in valid.iter().enumerate() {
        grid.query(ri, &mut hits);
        for &j in &hits {
            if j <= i {
                continue;
            }
            if ri.overlaps(valid[j]) {
                let a = find(&mut parent, i);
                let b = find(&mut parent, j);
                if a != b {
                    parent[a] = b;
                }
            }
        }
    }

    let mut comps: FxHashMap<usize, Vec<Rect>> = FxHashMap::default();
    for (i, &r) in valid.iter().enumerate() {
        let root = find(&mut parent, i);
        comps.entry(root).or_default().push(r);
    }

    let mut out = Vec::with_capacity(n);
    let mut multi: Vec<Vec<Rect>> = Vec::new();
    for cluster in comps.into_values() {
        if cluster.len() == 1 {
            out.push(cluster[0]);
        } else {
            multi.push(cluster);
        }
    }

    let solved: Vec<Vec<Rect>> = if multi.len() >= 16 {
        multi
            .par_iter()
            .map(|c| union_cluster_scanline(c))
            .collect()
    } else {
        multi.iter().map(|c| union_cluster_scanline(c)).collect()
    };
    for s in solved {
        out.extend(s);
    }
    merge_vertical_slabs(out)
}

/// Exact intersection (`A & B`) of two rectangle sets, returned as canonical disjoint rectangles.
#[must_use]
pub fn intersect_rects(a: &[Rect], b: &[Rect]) -> Vec<Rect> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let b_valid: Vec<Rect> = b.iter().copied().filter(|r| r.has_area()).collect();
    if b_valid.is_empty() {
        return Vec::new();
    }
    let grid = PolyGrid::build(&b_valid);
    let raw: Vec<Rect> = if a.len() >= 512 {
        a.par_chunks(256)
            .flat_map(|chunk| {
                let mut local = Vec::new();
                let mut hits = Vec::with_capacity(32);
                for &ra in chunk {
                    if !ra.has_area() {
                        continue;
                    }
                    grid.query(ra, &mut hits);
                    for &j in &hits {
                        if let Some(inter) = ra.intersection(b_valid[j]) {
                            local.push(inter);
                        }
                    }
                }
                local
            })
            .collect()
    } else {
        let mut local = Vec::new();
        let mut hits = Vec::with_capacity(32);
        for &ra in a {
            if !ra.has_area() {
                continue;
            }
            grid.query(ra, &mut hits);
            for &j in &hits {
                if let Some(inter) = ra.intersection(b_valid[j]) {
                    local.push(inter);
                }
            }
        }
        local
    };
    union_rects(&raw)
}

/// Exact subtraction (`A \ B`) of rectangle set `b` from rectangle set `a`.
#[must_use]
pub fn subtract_rect_sets(a: &[Rect], b: &[Rect]) -> Vec<Rect> {
    if a.is_empty() {
        return Vec::new();
    }
    let b_valid: Vec<Rect> = b.iter().copied().filter(|r| r.has_area()).collect();
    if b_valid.is_empty() {
        return union_rects(a);
    }
    let grid = PolyGrid::build(&b_valid);
    let out: Vec<Rect> = if a.len() >= 512 {
        a.par_chunks(256)
            .flat_map(|chunk| {
                let mut local = Vec::with_capacity(chunk.len());
                let mut hits = Vec::with_capacity(32);
                let mut covers = Vec::with_capacity(16);
                for &ra in chunk {
                    if !ra.has_area() {
                        continue;
                    }
                    grid.query(ra, &mut hits);
                    covers.clear();
                    for &j in &hits {
                        if ra.overlaps(b_valid[j]) {
                            covers.push(b_valid[j]);
                        }
                    }
                    if covers.is_empty() {
                        local.push(ra);
                    } else {
                        local.extend(rustrcx_core::local::subtract_rects(ra, &covers));
                    }
                }
                local
            })
            .collect()
    } else {
        let mut local = Vec::with_capacity(a.len());
        let mut hits = Vec::with_capacity(32);
        let mut covers = Vec::with_capacity(16);
        for &ra in a {
            if !ra.has_area() {
                continue;
            }
            grid.query(ra, &mut hits);
            covers.clear();
            for &j in &hits {
                if ra.overlaps(b_valid[j]) {
                    covers.push(b_valid[j]);
                }
            }
            if covers.is_empty() {
                local.push(ra);
            } else {
                local.extend(rustrcx_core::local::subtract_rects(ra, &covers));
            }
        }
        local
    };
    union_rects(&out)
}

/// Extract exact exposed outer boundary edges of a disjoint set of rectangles.
///
/// Any internal seam where two rectangles abut along an edge cancels out exactly,
/// guaranteeing zero double-counting of internal perimeter, fringe, or sidewall.
#[must_use]
pub fn exposed_boundary_edges(rects: &[(u32, Rect)]) -> Vec<BoundaryEdge> {
    if rects.is_empty() {
        return Vec::new();
    }

    // Group vertical edges by x coordinate and horizontal edges by y coordinate.
    // Along any line `coord`, a Right edge and a Left edge that overlap cancel out.
    let mut v_edges: Vec<(i64, i64, i64, bool, u32)> = Vec::with_capacity(rects.len() * 2);
    let mut h_edges: Vec<(i64, i64, i64, bool, u32)> = Vec::with_capacity(rects.len() * 2);
    for &(owner, r) in rects {
        if !r.has_area() {
            continue;
        }
        v_edges.push((r.lx, r.ly, r.uy, false, owner)); // Left (-X)
        v_edges.push((r.ux, r.ly, r.uy, true, owner)); // Right (+X)
        h_edges.push((r.ly, r.lx, r.ux, false, owner)); // Down (-Y)
        h_edges.push((r.uy, r.lx, r.ux, true, owner)); // Up (+Y)
    }

    let mut out = Vec::with_capacity(rects.len() * 4);
    emit_cancelled_edges(&mut v_edges, EdgeDir::Left, EdgeDir::Right, &mut out);
    emit_cancelled_edges(&mut h_edges, EdgeDir::Down, EdgeDir::Up, &mut out);
    out
}

fn emit_cancelled_edges(
    edges: &mut [(i64, i64, i64, bool, u32)],
    neg_dir: EdgeDir,
    pos_dir: EdgeDir,
    out: &mut Vec<BoundaryEdge>,
) {
    edges.sort_unstable_by_key(|e| (e.0, e.1, e.2, e.3, e.4));
    let mut i = 0;
    let mut neg_iv: Vec<(i64, i64, u32)> = Vec::new();
    let mut pos_iv: Vec<(i64, i64, u32)> = Vec::new();

    while i < edges.len() {
        let coord = edges[i].0;
        let mut j = i + 1;
        while j < edges.len() && edges[j].0 == coord {
            j += 1;
        }
        let group = &edges[i..j];
        i = j;

        // Fast path: all edges on this coordinate line face the same way (no cancellation possible).
        let first_sign = group[0].3;
        if group.iter().all(|e| e.3 == first_sign) {
            let dir = if first_sign { pos_dir } else { neg_dir };
            for &(_, lo, hi, _, owner) in group {
                if lo < hi {
                    out.push(BoundaryEdge {
                        coord,
                        lo,
                        hi,
                        dir,
                        owner,
                    });
                }
            }
            continue;
        }

        neg_iv.clear();
        pos_iv.clear();
        for &(_, lo, hi, is_pos, owner) in group {
            if is_pos {
                pos_iv.push((lo, hi, owner));
            } else {
                neg_iv.push((lo, hi, owner));
            }
        }
        subtract_1d_intervals(&neg_iv, &pos_iv, coord, neg_dir, out);
        subtract_1d_intervals(&pos_iv, &neg_iv, coord, pos_dir, out);
    }
}

/// Subtract sorted disjoint `sub` intervals from sorted `src` intervals and emit remainders.
fn subtract_1d_intervals(
    src: &[(i64, i64, u32)],
    sub: &[(i64, i64, u32)],
    coord: i64,
    dir: EdgeDir,
    out: &mut Vec<BoundaryEdge>,
) {
    let mut s_idx = 0usize;
    for &(mut lo, hi, owner) in src {
        while s_idx < sub.len() && sub[s_idx].1 <= lo {
            s_idx += 1;
        }
        let mut k = s_idx;
        while k < sub.len() && sub[k].0 < hi {
            if sub[k].0 > lo {
                out.push(BoundaryEdge {
                    coord,
                    lo,
                    hi: sub[k].0,
                    dir,
                    owner,
                });
            }
            lo = lo.max(sub[k].1);
            if lo >= hi {
                break;
            }
            k += 1;
        }
        if lo < hi {
            out.push(BoundaryEdge {
                coord,
                lo,
                hi,
                dir,
                owner,
            });
        }
    }
}

/// Expand a GDS `PATH` centerline into axis-aligned rectangles.
#[must_use]
pub fn path_to_rects(
    points: &[[i64; 2]],
    width: i64,
    pathtype: i16,
    bgnextn: i64,
    endextn: i64,
) -> Vec<Rect> {
    if points.len() < 2 || width <= 0 {
        return Vec::new();
    }
    let hw = width / 2;
    let last_seg = points.len() - 2;
    let mut out = Vec::with_capacity(points.len());

    for (idx, win) in points.windows(2).enumerate() {
        let a = win[0];
        let b = win[1];
        if a == b {
            continue;
        }
        let start_ext = if idx == 0 {
            match pathtype {
                1 | 2 => hw,
                4 => bgnextn,
                _ => 0,
            }
        } else {
            hw
        };
        let end_ext = if idx == last_seg {
            match pathtype {
                1 | 2 => hw,
                4 => endextn,
                _ => 0,
            }
        } else {
            hw
        };
        if a[0] == b[0] {
            let (y0, y1, e0, e1) = if a[1] < b[1] {
                (a[1], b[1], start_ext, end_ext)
            } else {
                (b[1], a[1], end_ext, start_ext)
            };
            out.push(Rect::new(a[0] - hw, y0 - e0, a[0] + hw, y1 + e1));
        } else if a[1] == b[1] {
            let (x0, x1, e0, e1) = if a[0] < b[0] {
                (a[0], b[0], start_ext, end_ext)
            } else {
                (b[0], a[0], end_ext, start_ext)
            };
            out.push(Rect::new(x0 - e0, a[1] - hw, x1 + e1, a[1] + hw));
        } else {
            // Non-Manhattan path segment: build ribbon quad and scanline-decompose.
            let dx = (b[0] - a[0]) as f64;
            let dy = (b[1] - a[1]) as f64;
            let len = dx.hypot(dy).max(1.0);
            let nx = (-dy / len * hw as f64).round() as i64;
            let ny = (dx / len * hw as f64).round() as i64;
            let quad = [
                [a[0] + nx, a[1] + ny],
                [b[0] + nx, b[1] + ny],
                [b[0] - nx, b[1] - ny],
                [a[0] - nx, a[1] - ny],
            ];
            out.extend(polygon_to_rects(&quad));
        }
    }
    union_rects(&out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn union_and_exposed_edges_cancel_internal_seams_exactly() {
        // Two overlapping rectangles forming an L-shape:
        // Horizontal: [0, 100] x [0, 20], Vertical: [0, 20] x [0, 100].
        // Exact union area = 2000 + 2000 - 400 = 3600; exact outer perimeter = 400.
        let merged = union_rects(&[Rect::new(0, 0, 100, 20), Rect::new(0, 0, 20, 100)]);
        let area: u128 = merged.iter().map(|r| r.area_u128()).sum();
        assert_eq!(area, 3600);
        let tagged: Vec<(u32, Rect)> = merged
            .iter()
            .enumerate()
            .map(|(i, &r)| (i as u32, r))
            .collect();
        let edges = exposed_boundary_edges(&tagged);
        let perim: i64 = edges.iter().map(|e| e.len_dbu()).sum();
        assert_eq!(perim, 400);
    }

    #[test]
    fn polygon_boolean_subtract_and_intersect_match_exact_area() {
        // Active [0, 100] x [0, 40] crossed by poly [40, 60] x [-10, 50].
        let diff = [Rect::new(0, 0, 100, 40)];
        let poly = [Rect::new(40, -10, 60, 50)];
        let gate = intersect_rects(&diff, &poly);
        assert_eq!(gate, vec![Rect::new(40, 0, 60, 40)]);
        let sd = subtract_rect_sets(&diff, &poly);
        assert_eq!(sd.len(), 2);
        let sd_area: u128 = sd.iter().map(|r| r.area_u128()).sum();
        assert_eq!(sd_area, 3200);
    }
}
