//! Compact bounding-volume hierarchy for exact integer rectangle queries.

use rustrcx_core::geom::Rect;

const LEAF_SIZE: usize = 8;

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
}

impl RectIndex {
    pub(crate) fn new(rects: impl IntoIterator<Item = (u32, Rect)>) -> Self {
        let mut entries: Vec<_> = rects
            .into_iter()
            .map(|(id, rect)| Entry { id, rect })
            .collect();
        let mut nodes = Vec::new();
        if !entries.is_empty() {
            Self::build(&mut entries, 0, &mut nodes);
        }
        Self { entries, nodes }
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
        if !self.nodes.is_empty() {
            self.visit_node(0, query, &mut take);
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
