//! Compact bounding-volume hierarchy for exact integer rectangle queries.

use rustrcx_core::geom::Rect;

const LEAF_SIZE: usize = 8;
const PAR_BUILD_MIN: usize = 8192;
const SPLIT_LARGE_MIN: usize = 256;

#[derive(Clone, Copy, Debug)]
struct Entry {
    id: u32,
    rect: Rect,
}

#[derive(Clone, Copy, Debug)]
struct Node {
    bounds: Rect,
    start: u32,
    end: u32,
    right: u32,
}

#[derive(Clone, Debug)]
pub(crate) struct RectIndex {
    entries: Vec<Entry>,
    nodes: Vec<Node>,
    /// Wide, thin-in-Y spanning rectangles sorted by `rect.ly`, with prefix max `rect.uy`.
    large_h: Vec<Entry>,
    large_h_max_uy: Vec<i64>,
    /// Tall, thin-in-X spanning rectangles sorted by `rect.lx`, with prefix max `rect.ux`.
    large_v: Vec<Entry>,
    large_v_max_ux: Vec<i64>,
    /// Chip-wide spanning rectangles in both axes.
    large_both: Vec<Entry>,
}

impl RectIndex {
    pub(crate) fn new(rects: impl IntoIterator<Item = (u32, Rect)>) -> Self {
        let mut all: Vec<_> = rects
            .into_iter()
            .map(|(id, rect)| Entry { id, rect })
            .collect();
        let mut large_h = Vec::new();
        let mut large_v = Vec::new();
        let mut large_both = Vec::new();
        let mut entries = if all.len() >= SPLIT_LARGE_MIN {
            let root = all[1..].iter().fold(all[0].rect, |b, e| b.union(e.rect));
            let root_w = (i128::from(root.ux) - i128::from(root.lx)).max(1);
            let root_h = (i128::from(root.uy) - i128::from(root.ly)).max(1);
            let mut small = Vec::with_capacity(all.len());
            for e in all.drain(..) {
                let wide = (i128::from(e.rect.ux) - i128::from(e.rect.lx)) * 4 >= root_w;
                let tall = (i128::from(e.rect.uy) - i128::from(e.rect.ly)) * 4 >= root_h;
                match (wide, tall) {
                    (false, false) => small.push(e),
                    (true, false) => large_h.push(e),
                    (false, true) => large_v.push(e),
                    (true, true) => large_both.push(e),
                }
            }
            small
        } else {
            all
        };

        large_h.sort_unstable_by_key(|e| (e.rect.ly, e.id));
        let mut large_h_max_uy = Vec::with_capacity(large_h.len());
        let mut max_uy = i64::MIN;
        for e in &large_h {
            max_uy = max_uy.max(e.rect.uy);
            large_h_max_uy.push(max_uy);
        }

        large_v.sort_unstable_by_key(|e| (e.rect.lx, e.id));
        let mut large_v_max_ux = Vec::with_capacity(large_v.len());
        let mut max_ux = i64::MIN;
        for e in &large_v {
            max_ux = max_ux.max(e.rect.ux);
            large_v_max_ux.push(max_ux);
        }

        let nodes = if entries.is_empty() {
            Vec::new()
        } else if entries.len() >= PAR_BUILD_MIN {
            Self::build_par(&mut entries, 0)
        } else {
            let mut nodes = Vec::with_capacity(entries.len() / (LEAF_SIZE / 2) + 4);
            Self::build(&mut entries, 0, &mut nodes);
            nodes
        };
        Self {
            entries,
            nodes,
            large_h,
            large_h_max_uy,
            large_v,
            large_v_max_ux,
            large_both,
        }
    }

    fn build_par(entries: &mut [Entry], start: usize) -> Vec<Node> {
        if entries.len() < PAR_BUILD_MIN {
            let mut nodes = Vec::with_capacity(entries.len() / (LEAF_SIZE / 2) + 4);
            Self::build(entries, start, &mut nodes);
            return nodes;
        }
        let bounds = entries[1..]
            .iter()
            .fold(entries[0].rect, |b, e| b.union(e.rect));
        let mid = entries.len() / 2;
        if bounds.width() > bounds.height() {
            entries.select_nth_unstable_by_key(mid, |e| (e.rect.lx.midpoint(e.rect.ux), e.id));
        } else {
            entries.select_nth_unstable_by_key(mid, |e| (e.rect.ly.midpoint(e.rect.uy), e.id));
        }
        let (left, right) = entries.split_at_mut(mid);
        let (left_nodes, right_nodes) = rayon::join(
            || Self::build_par(left, start),
            || Self::build_par(right, start + mid),
        );
        let right_offset = 1 + left_nodes.len();
        let mut nodes = Vec::with_capacity(1 + left_nodes.len() + right_nodes.len());
        nodes.push(Node {
            bounds,
            start: start as u32,
            end: (start + entries.len()) as u32,
            right: right_offset as u32,
        });
        for mut n in left_nodes {
            if n.right > 0 {
                n.right += 1;
            }
            nodes.push(n);
        }
        for mut n in right_nodes {
            if n.right > 0 {
                n.right += right_offset as u32;
            }
            nodes.push(n);
        }
        nodes
    }

    fn build(entries: &mut [Entry], start: usize, nodes: &mut Vec<Node>) {
        let index = nodes.len();
        let bounds = entries[1..]
            .iter()
            .fold(entries[0].rect, |b, e| b.union(e.rect));
        nodes.push(Node {
            bounds,
            start: start as u32,
            end: (start + entries.len()) as u32,
            right: 0,
        });
        if entries.len() > LEAF_SIZE {
            let mid = entries.len() / 2;
            if bounds.width() > bounds.height() {
                entries.select_nth_unstable_by_key(mid, |e| (e.rect.lx.midpoint(e.rect.ux), e.id));
            } else {
                entries.select_nth_unstable_by_key(mid, |e| (e.rect.ly.midpoint(e.rect.uy), e.id));
            }
            let (left, right) = entries.split_at_mut(mid);
            Self::build(left, start, nodes);
            nodes[index].right = nodes.len() as u32;
            Self::build(right, start + mid, nodes);
        }
    }

    #[inline]
    pub(crate) fn visit(&self, query: Rect, mut take: impl FnMut(u32) -> bool) {
        if !self.nodes.is_empty() && !self.visit_node(0, query, &mut take) {
            return;
        }
        if !self.large_h.is_empty() {
            let end = self.large_h.partition_point(|e| e.rect.ly <= query.uy);
            let mut k = end;
            while k > 0 {
                k -= 1;
                if self.large_h_max_uy[k] < query.ly {
                    break;
                }
                let e = self.large_h[k];
                if e.rect.touches(query) && !take(e.id) {
                    return;
                }
            }
        }
        if !self.large_v.is_empty() {
            let end = self.large_v.partition_point(|e| e.rect.lx <= query.ux);
            let mut k = end;
            while k > 0 {
                k -= 1;
                if self.large_v_max_ux[k] < query.lx {
                    break;
                }
                let e = self.large_v[k];
                if e.rect.touches(query) && !take(e.id) {
                    return;
                }
            }
        }
        for &e in &self.large_both {
            if e.rect.touches(query) && !take(e.id) {
                return;
            }
        }
    }

    fn visit_node(&self, i: usize, query: Rect, take: &mut impl FnMut(u32) -> bool) -> bool {
        let n = self.nodes[i];
        if !n.bounds.touches(query) {
            return true;
        }
        if n.right > 0 {
            self.visit_node(i + 1, query, take) && self.visit_node(n.right as usize, query, take)
        } else {
            self.entries[n.start as usize..n.end as usize]
                .iter()
                .all(|e| !e.rect.touches(query) || take(e.id))
        }
    }

    pub(crate) fn query(&self, rect: Rect, out: &mut Vec<u32>) {
        out.clear();
        self.visit(rect, |id| {
            out.push(id);
            true
        });
        out.sort_unstable();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mixed_small_and_spanning_rects_match_brute_force() {
        let mut rects = Vec::new();
        // 1,000 small rects across 100_000 x 100_000
        for i in 0..1000u32 {
            let x = ((i * 997) % 98_000) as i64;
            let y = ((i * 571) % 98_000) as i64;
            rects.push((i, Rect::new(x, y, x + 500, y + 300)));
        }
        // 40 horizontal rails
        for r in 0..40u32 {
            let y = (r as i64) * 2500;
            rects.push((1000 + r, Rect::new(0, y, 100_000, y + 200)));
        }
        // 20 vertical straps
        for c in 0..20u32 {
            let x = (c as i64) * 5000;
            rects.push((1040 + c, Rect::new(x, 0, x + 400, 100_000)));
        }
        // 2 chip-wide markers
        rects.push((1060, Rect::new(0, 0, 100_000, 100_000)));
        rects.push((1061, Rect::new(10_000, 10_000, 90_000, 90_000)));

        let idx = RectIndex::new(rects.iter().copied());
        let mut got = Vec::new();
        for q in [
            Rect::new(0, 0, 1000, 1000),
            Rect::new(24_900, 12_400, 25_600, 12_800),
            Rect::new(50_000, 50_000, 60_000, 55_000),
            Rect::new(99_000, 99_000, 100_000, 100_000),
        ] {
            idx.query(q, &mut got);
            let mut want: Vec<u32> = rects
                .iter()
                .filter(|(_, r)| r.touches(q))
                .map(|(id, _)| *id)
                .collect();
            want.sort_unstable();
            assert_eq!(got, want, "mismatch on query {q:?}");
        }
    }
}
