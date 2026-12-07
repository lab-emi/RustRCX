//! Exact integer-DBU 2D orthogonal polygon boolean algebra, scanline slab
//! decomposition, and exposed boundary-edge extraction.

use crate::spatial::RectIndex;
use rayon::prelude::*;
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
/// Uses spatial connected-component partitioning so non-overlapping shapes bypass
/// Exact rectilinear union of axis-aligned rectangles.
///
/// Uses a parallel Y-strip X-sweep to cluster strictly overlapping rectangles
/// without building a global BVH (falling back to `RectIndex` only for
/// pathological all-spanning vertical stacks), then solves each multi-rect
/// cluster in parallel via exact Y-sweep with `BTreeMap` active X-interval merging.
#[must_use]
pub fn union_rects(input: &[Rect]) -> Vec<Rect> {
    let mut valid: Vec<Rect> = input.iter().copied().filter(|r| r.has_area()).collect();
    let n = valid.len();
    if n <= 1 {
        return valid;
    }
    if n <= 32 {
        return union_cluster_scanline(&valid);
    }

    let mut parent: Vec<usize> = (0..n).collect();
    let find = |p: &mut [usize], mut x: usize| -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    };

    // Group strictly-overlapping rectangles into connected components.
    let mut used_strips = false;
    if n >= 256 {
        valid.par_sort_unstable_by_key(|r| (r.lx, r.ly, r.ux, r.uy));
        let (mut min_y, mut max_y) = (i64::MAX, i64::MIN);
        for &r in &valid {
            min_y = min_y.min(r.ly);
            max_y = max_y.max(r.uy);
        }
        let span_y = (i128::from(max_y) - i128::from(min_y)).max(1);
        let num_strips = (n / 24).clamp(64, 2048);
        let max_entries = n.saturating_mul(8);
        let mut counts = vec![0usize; num_strips];
        let mut total_entries = 0usize;
        let mut overflow = false;
        let strip_range = |r: Rect| -> (usize, usize) {
            let s0 = (((i128::from(r.ly) - i128::from(min_y)) * num_strips as i128) / span_y)
                .clamp(0, (num_strips - 1) as i128) as usize;
            let s1 = (((i128::from(r.uy - 1) - i128::from(min_y)) * num_strips as i128) / span_y)
                .clamp(s0 as i128, (num_strips - 1) as i128) as usize;
            (s0, s1)
        };
        for &r in &valid {
            let (s0, s1) = strip_range(r);
            total_entries += s1 - s0 + 1;
            if total_entries > max_entries {
                overflow = true;
                break;
            }
            for c in &mut counts[s0..=s1] {
                *c += 1;
            }
        }
        if !overflow {
            used_strips = true;
            let mut strips: Vec<Vec<usize>> = counts.into_iter().map(Vec::with_capacity).collect();
            for (i, &r) in valid.iter().enumerate() {
                let (s0, s1) = strip_range(r);
                for strip in &mut strips[s0..=s1] {
                    strip.push(i);
                }
            }
            let edges: Vec<Vec<(usize, usize)>> = strips
                .par_iter()
                .map(|strip| {
                    let mut local = Vec::new();
                    let m = strip.len();
                    for a in 0..m {
                        let i = strip[a];
                        let ri = valid[i];
                        for &j in &strip[a + 1..] {
                            let rj = valid[j];
                            if rj.lx >= ri.ux {
                                break;
                            }
                            if ri.ly < rj.uy && rj.ly < ri.uy {
                                local.push((i, j));
                            }
                        }
                    }
                    local
                })
                .collect();
            for batch in edges {
                for (i, j) in batch {
                    let a = find(&mut parent, i);
                    let b = find(&mut parent, j);
                    if a != b {
                        parent[a.max(b)] = a.min(b);
                    }
                }
            }
        }
    }
    if !used_strips {
        let grid = rect_index(&valid);
        if n >= 2048 {
            let edges: Vec<Vec<(usize, usize)>> = (0..n)
                .into_par_iter()
                .chunks(512)
                .map(|chunk| {
                    let mut local = Vec::new();
                    for i in chunk {
                        let ri = valid[i];
                        grid.visit(ri, |j| {
                            let j = j as usize;
                            if j > i && ri.overlaps(valid[j]) {
                                local.push((i, j));
                            }
                            true
                        });
                    }
                    local
                })
                .collect();
            for batch in edges {
                for (i, j) in batch {
                    let a = find(&mut parent, i);
                    let b = find(&mut parent, j);
                    if a != b {
                        parent[a.max(b)] = a.min(b);
                    }
                }
            }
        } else {
            for (i, &ri) in valid.iter().enumerate() {
                grid.visit(ri, |j| {
                    let j = j as usize;
                    if j > i && ri.overlaps(valid[j]) {
                        let a = find(&mut parent, i);
                        let b = find(&mut parent, j);
                        if a != b {
                            parent[a.max(b)] = a.min(b);
                        }
                    }
                    true
                });
            }
        }
    }

    // Group indices without allocating a separate vector for each singleton.
    let mut out = Vec::with_capacity(n);
    let mut groups = Vec::new();
    for (i, &r) in valid.iter().enumerate() {
        let root = find(&mut parent, i);
        if root == i && parent[i] == i {
            out.push(r);
        } else {
            groups.push((root, i));
        }
    }
    groups.par_sort_unstable();
    // The representatives of non-singleton groups were included above; replace
    // them with the canonical union of the whole cluster.
    if !groups.is_empty() {
        out.clear();
        let mut member_groups = groups.chunk_by(|a, b| a.0 == b.0).peekable();
        let mut clusters: Vec<Vec<Rect>> = Vec::new();
        for (i, &r) in valid.iter().enumerate() {
            if parent[i] != i {
                continue;
            }
            if member_groups.peek().is_some_and(|group| group[0].0 == i) {
                let group = member_groups.next().unwrap();
                let mut cluster = Vec::with_capacity(group.len() + 1);
                cluster.push(r);
                cluster.extend(group.iter().map(|&(_, j)| valid[j]));
                clusters.push(cluster);
            } else {
                out.push(r);
            }
        }
        if clusters.len() >= 16 {
            let merged: Vec<Vec<Rect>> = clusters
                .par_iter()
                .map(|c| union_cluster_scanline(c))
                .collect();
            for batch in merged {
                out.extend(batch);
            }
        } else {
            for cluster in &clusters {
                out.extend(union_cluster_scanline(cluster));
            }
        }
    }
    merge_vertical_slabs(out)
}

fn rect_index(rects: &[Rect]) -> RectIndex {
    RectIndex::new(rects.iter().enumerate().map(|(i, &r)| (i as u32, r)))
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
    let grid = rect_index(&b_valid);
    let raw: Vec<Rect> = if a.len() >= 512 {
        a.par_chunks(256)
            .flat_map_iter(|chunk| {
                let mut local = Vec::new();
                for &ra in chunk {
                    if !ra.has_area() {
                        continue;
                    }
                    grid.visit(ra, |j| {
                        if let Some(inter) = ra.intersection(b_valid[j as usize]) {
                            local.push(inter);
                        }
                        true
                    });
                }
                local
            })
            .collect()
    } else {
        let mut local = Vec::new();
        for &ra in a {
            if !ra.has_area() {
                continue;
            }
            grid.visit(ra, |j| {
                if let Some(inter) = ra.intersection(b_valid[j as usize]) {
                    local.push(inter);
                }
                true
            });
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
    let grid = rect_index(&b_valid);
    let out: Vec<Rect> = if a.len() >= 512 {
        a.par_chunks(256)
            .flat_map_iter(|chunk| {
                let mut local = Vec::with_capacity(chunk.len());
                let mut covers = Vec::with_capacity(16);
                for &ra in chunk {
                    if !ra.has_area() {
                        continue;
                    }
                    covers.clear();
                    grid.visit(ra, |j| {
                        if ra.overlaps(b_valid[j as usize]) {
                            covers.push(b_valid[j as usize]);
                        }
                        true
                    });
                    covers.sort_unstable_by_key(|r| (r.lx, r.ux, r.ly, r.uy));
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
        let mut covers = Vec::with_capacity(16);
        for &ra in a {
            if !ra.has_area() {
                continue;
            }
            covers.clear();
            grid.visit(ra, |j| {
                if ra.overlaps(b_valid[j as usize]) {
                    covers.push(b_valid[j as usize]);
                }
                true
            });
            covers.sort_unstable_by_key(|r| (r.lx, r.ux, r.ly, r.uy));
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
