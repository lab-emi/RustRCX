//! Track-aligned interval index for the lateral and crossover strip queries.
//! Each rectangle is stored once, independent of its length or die area.

use super::geometry::Shapes;
use super::{ExtractLimits, Owner, Shape, budget, invalid};
use crate::ir::{BuildFx, RouteLayer};
use crate::{Rect, Result};
use rayon::prelude::*;
use std::collections::HashMap;
use std::ops::Range;

#[derive(Clone, Copy)]
struct Span {
    start: i64,
    end: i64,
    max_end: i64,
    id: u32,
}

struct Track {
    low: i64,
    high: i64,
    max_high: i64,
    first: u32,
    end: u32,
}

#[derive(Default)]
struct Tracks {
    tracks: Vec<Track>,
    spans: Vec<Span>,
    /// A track's repeated lateral strip window has a constant-time lookup.
    lateral_windows: HashMap<(i64, i64), Range<u32>, BuildFx>,
}

type Entry = (i64, i64, i64, i64, u32);

impl Tracks {
    fn build(mut entries: Vec<Entry>, window: i64) -> Self {
        entries.par_sort_unstable();
        let mut spans = Vec::with_capacity(entries.len());
        let mut tracks = Vec::new();
        for group in entries.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)) {
            let (low, high, ..) = group[0];
            let first = spans.len() as u32;
            let mut max_end = i64::MIN;
            for &(_, _, start, end, id) in group {
                max_end = max_end.max(end);
                spans.push(Span {
                    start,
                    end,
                    max_end,
                    id,
                });
            }
            let max_high = tracks.last().map_or(high, |t: &Track| t.max_high.max(high));
            tracks.push(Track {
                low,
                high,
                max_high,
                first,
                end: spans.len() as u32,
            });
        }
        let lateral_windows = tracks
            .iter()
            .filter(|t| t.end - t.first > 1)
            .map(|t| {
                let lo = t.low - window;
                let hi = t.high + window;
                let first = tracks.partition_point(|t| t.max_high <= lo) as u32;
                let end = tracks.partition_point(|t| t.low < hi) as u32;
                ((lo, hi), first.min(end)..end)
            })
            .collect();
        Self {
            tracks,
            spans,
            lateral_windows,
        }
    }

    #[inline]
    fn visit<const VERTICAL: bool>(
        &self,
        query: Rect,
        lateral: bool,
        work: &mut usize,
        remaining: usize,
        visitor: &mut impl FnMut(u32, Rect) -> Result<bool>,
    ) -> Result<bool> {
        let (lo, hi, start, end) = axes::<VERTICAL>(query);
        let cached = lateral
            .then(|| self.lateral_windows.get(&(lo, hi)))
            .flatten();
        let (first, last) = cached.map_or_else(
            || {
                let first = self.tracks.partition_point(|t| t.max_high <= lo);
                let last = self.tracks.partition_point(|t| t.low < hi);
                (first.min(last), last)
            },
            |range| (range.start as usize, range.end as usize),
        );
        for track in &self.tracks[first..last] {
            *work += 1;
            if *work > remaining {
                return Err(budget("extraction track index work"));
            }
            if track.high <= lo {
                continue;
            }
            let spans = &self.spans[track.first as usize..track.end as usize];
            let first = spans.partition_point(|s| s.max_end <= start);
            for span in &spans[first..] {
                *work += 1;
                if *work > remaining {
                    return Err(budget("extraction track index work"));
                }
                if span.start >= end {
                    break;
                }
                if span.end > start {
                    let r = if VERTICAL {
                        Rect {
                            lx: track.low,
                            ly: span.start,
                            ux: track.high,
                            uy: span.end,
                        }
                    } else {
                        Rect {
                            lx: span.start,
                            ly: track.low,
                            ux: span.end,
                            uy: track.high,
                        }
                    };
                    if !visitor(span.id, r)? {
                        return Ok(false);
                    }
                }
            }
        }
        Ok(true)
    }
}

#[inline]
fn axes<const VERTICAL: bool>(r: Rect) -> (i64, i64, i64, i64) {
    if VERTICAL {
        (r.lx, r.ux, r.ly, r.uy)
    } else {
        (r.ly, r.uy, r.lx, r.ux)
    }
}

pub(super) struct TrackIndex {
    layers: Vec<[Tracks; 2]>,
    entries: usize,
    bytes: u64,
    virtual_ids: Range<u32>,
}

impl TrackIndex {
    /// Allow for sorting records, retained spans and worst-case distinct tracks.
    const BUILD_BYTES_PER_ENTRY: u64 = 176;

    pub(super) fn build(
        shapes: &Shapes<'_>,
        windows: &[i64],
        route_layers: &[RouteLayer],
        virtual_layers: Option<&[bool]>,
        limits: &ExtractLimits,
        allowance: u64,
        work: &mut usize,
    ) -> Result<Self> {
        let retained = shapes.retained_len();
        if retained > limits.max_bin_entries {
            return Err(budget("extraction track index entries"));
        }
        let fits = |n: usize| (n as u64).saturating_mul(Self::BUILD_BYTES_PER_ENTRY) <= allowance;
        if !fits(retained) {
            return Err(budget("extraction track index memory"));
        }
        let virtual_count = shapes.virtual_count();
        let indexed = virtual_layers.filter(|_| {
            virtual_count <= retained
                && retained + virtual_count <= limits.max_bin_entries
                && fits(retained + virtual_count)
        });
        let mut by_layer: Vec<[Vec<Entry>; 2]> =
            (0..windows.len()).map(|_| [vec![], vec![]]).collect();
        let mut add = |id,
                       Shape {
                           layer,
                           rect: r,
                           owner,
                       }|
         -> Result<()> {
            if !r.valid() {
                return Err(invalid("invalid conductor rectangle in track index"));
            }
            let tracks = by_layer
                .get_mut(layer as usize)
                .ok_or_else(|| invalid("conductor layer outside track index"))?;
            let (width, height) = (r.width(), r.height());
            // End extensions and short bodies can be shorter than their
            // width. Keep them grouped with longer bodies on the same track.
            let wire_width = route_layers[layer as usize].width;
            let vertical = match owner {
                Owner::Run(_) | Owner::Piece(_) if width == wire_width && height < wire_width => {
                    true
                }
                Owner::Run(_) | Owner::Piece(_) if height == wire_width && width < wire_width => {
                    false
                }
                _ => height > width,
            };
            let (lo, hi, start, end) = if vertical {
                axes::<true>(r)
            } else {
                axes::<false>(r)
            };
            tracks[usize::from(vertical)].push((lo, hi, start, end, id));
            Ok(())
        };
        for (id, shape) in shapes.owned() {
            add(id, *shape)?;
        }
        let mut entries = retained;
        if let Some(mask) = indexed {
            for (id, shape) in shapes.virtual_shapes() {
                if mask.get(shape.layer as usize) == Some(&true) {
                    add(id, shape)?;
                    entries += 1;
                }
            }
        }
        charge(work, entries, limits)?;
        let layers: Vec<_> = by_layer
            .into_par_iter()
            .zip(windows)
            .map(|([h, v], &window)| [Tracks::build(h, window), Tracks::build(v, window)])
            .collect();
        let bytes = layers
            .iter()
            .flatten()
            .map(|t| {
                t.tracks.capacity() * size_of::<Track>()
                    + t.spans.capacity() * size_of::<Span>()
                    + t.lateral_windows.capacity() * 32
            })
            .sum::<usize>() as u64
            + (layers.capacity() * size_of::<[Tracks; 2]>()) as u64;
        let start = shapes.virtual_offset() as u32;
        Ok(Self {
            layers,
            entries,
            bytes,
            virtual_ids: start
                ..start
                    + if indexed.is_some() {
                        virtual_count as u32
                    } else {
                        0
                    },
        })
    }

    pub(super) fn bytes(&self) -> u64 {
        self.bytes
    }
    pub(super) fn entries(&self) -> usize {
        self.entries
    }
    pub(super) fn has_virtual(&self) -> bool {
        !self.virtual_ids.is_empty()
    }
    pub(super) fn is_virtual(&self, id: u32) -> bool {
        self.virtual_ids.contains(&id)
    }
    pub(super) fn shape(&self, shapes: &Shapes<'_>, id: u32, layer: u32, rect: Rect) -> Shape {
        Shape {
            layer,
            rect,
            owner: shapes.get(id).owner,
        }
    }

    /// Visit each strictly intersecting rectangle once. The pair of orthogonal
    /// sweeps searches only occupied tracks and the live intervals along them.
    #[inline]
    pub(super) fn visit(
        &self,
        layer: u32,
        query: Rect,
        limits: &ExtractLimits,
        work: &mut usize,
        visitor: impl FnMut(u32, Rect) -> Result<bool>,
    ) -> Result<bool> {
        self.visit_window(layer, query, false, limits, work, visitor)
    }

    #[inline]
    pub(super) fn visit_lateral(
        &self,
        layer: u32,
        query: Rect,
        limits: &ExtractLimits,
        work: &mut usize,
        visitor: impl FnMut(u32, Rect) -> Result<bool>,
    ) -> Result<bool> {
        self.visit_window(layer, query, true, limits, work, visitor)
    }

    #[inline]
    fn visit_window(
        &self,
        layer: u32,
        query: Rect,
        lateral: bool,
        limits: &ExtractLimits,
        work: &mut usize,
        mut visitor: impl FnMut(u32, Rect) -> Result<bool>,
    ) -> Result<bool> {
        if query.lx > query.ux || query.ly > query.uy {
            return Err(invalid("invalid track index query"));
        }
        let Some([h, v]) = self.layers.get(layer as usize) else {
            return Ok(true);
        };
        let mut local = 0;
        let remaining = limits.max_work.saturating_sub(*work);
        let result = h
            .visit::<false>(query, lateral, &mut local, remaining, &mut visitor)
            .and_then(|done| {
                if done {
                    v.visit::<true>(query, lateral, &mut local, remaining, &mut visitor)
                } else {
                    Ok(false)
                }
            });
        charge(work, local, limits)?;
        result
    }
}

fn charge(work: &mut usize, local: usize, limits: &ExtractLimits) -> Result<()> {
    *work = work
        .checked_add(local)
        .filter(|&n| n <= limits.max_work)
        .ok_or_else(|| budget("extraction track index work"))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::extract::PassiveOwner;

    #[test]
    fn track_and_orthogonal_queries_match_direct_intersections() {
        let limits = ExtractLimits::default();
        let rects: Vec<_> = (0..256i64)
            .map(|i| {
                let track = i % 12 * 20 - 120;
                let from = (i / 12) * 55 - 550;
                let len = if i % 31 == 0 { 900 } else { i % 72 + 10 };
                if i % 2 == 0 {
                    Rect::new(from, track, from + len, track + 8)
                } else {
                    Rect::new(track, from, track + 8, from + len)
                }
            })
            .collect();
        let shapes = Shapes::new(
            rects
                .iter()
                .map(|&rect| Shape {
                    layer: 0,
                    rect,
                    owner: Owner::Passive(PassiveOwner::Ground),
                })
                .collect(),
            0,
            None,
            &limits,
        )
        .unwrap();
        let mut work = 0;
        let layers = [RouteLayer {
            name: "metal".into(),
            width: 8,
            spacing: 12,
            vertical: Some(false),
        }];
        let idx =
            TrackIndex::build(&shapes, &[16], &layers, None, &limits, u64::MAX, &mut work).unwrap();
        assert_eq!(idx.entries(), rects.len());
        for base in &rects {
            let test = Rect::new(base.lx, base.ly - 16, base.ux, base.uy + 16);
            let expected: Vec<_> = rects
                .iter()
                .enumerate()
                .filter(|(_, r)| r.overlaps(test))
                .map(|(i, _)| i as u32)
                .collect();
            for lateral in [false, true] {
                let mut actual = Vec::new();
                idx.visit_window(0, test, lateral, &limits, &mut work, |id, found| {
                    assert_eq!(found, rects[id as usize]);
                    actual.push(id);
                    Ok(true)
                })
                .unwrap();
                actual.sort_unstable();
                assert_eq!(actual, expected);
            }
        }
        let query = Rect::new(-2000, -2000, 2000, 2000);
        let mut work = limits.max_work - 2;
        let mut visits = 0;
        let result = idx.visit(0, query, &limits, &mut work, |_, _| {
            visits += 1;
            Ok(true)
        });
        assert!(matches!(result, Err(crate::Error::Budget(_))));
        assert_eq!(visits, 1);
    }
}
