//! Physical well regions and the contacted diffusion taps that bias them.

use crate::connectivity::{ConductorShape, Dsu};
use crate::poly::{subtract_rect_sets, union_rects};
use crate::spatial::RectIndex;
use rustrcx_core::geom::Rect;
use rustrcx_profile::{DeviceRecognitionRules, GdsLayerPair};
use serde::Serialize;
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub enum BulkCheckKind {
    FloatingWell,
    WrongRail,
    WellShort,
}

/// Bulk connectivity diagnostic anchored in the original GDS coordinate system.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct BulkCheckIssue {
    pub kind: BulkCheckKind,
    pub region: usize,
    pub nwell: bool,
    pub at_dbu: [i64; 2],
    /// Affected device, if the issue was reported at a device body.
    pub device: Option<usize>,
    pub nets: Vec<String>,
}

#[derive(Clone, Debug)]
pub(crate) struct WellRegion {
    pub nwell: bool,
    pub bbox: Option<Rect>,
    pub taps: Vec<u32>,
    pub net: u32,
}

#[derive(Clone, Debug)]
struct Regions {
    index: RectIndex,
    rects: Vec<Rect>,
    ids: Vec<usize>,
}

impl Regions {
    fn new(rects: Vec<Rect>, nwell: bool, regions: &mut Vec<WellRegion>) -> Self {
        let index = index_rects(&rects);
        let mut dsu = Dsu::new(rects.len());
        for (i, &rect) in rects.iter().enumerate() {
            index.visit(rect, |j| {
                if (i as u32) < j {
                    dsu.union(i as u32, j);
                }
                true
            });
        }
        let mut roots = vec![usize::MAX; rects.len()];
        let ids = rects
            .iter()
            .enumerate()
            .map(|(i, &r)| {
                let root = dsu.find(i as u32) as usize;
                if roots[root] == usize::MAX {
                    roots[root] = regions.len();
                    regions.push(WellRegion {
                        nwell,
                        bbox: Some(r),
                        taps: Vec::new(),
                        net: u32::MAX,
                    });
                }
                let id = roots[root];
                regions[id].bbox = regions[id].bbox.map(|b| b.union(r));
                id
            })
            .collect();
        Self { index, rects, ids }
    }

    fn locate(&self, body: Rect) -> Option<usize> {
        let mut best = None;
        self.index.visit(body, |i| {
            if let Some(intersection) = self.rects[i as usize].intersection(body) {
                let key = (
                    intersection.area_u128(),
                    std::cmp::Reverse(self.ids[i as usize]),
                );
                if best.is_none_or(|b| key > b) {
                    best = Some(key);
                }
            }
            true
        });
        best.map(|(_, id)| id.0)
    }
}

#[derive(Clone, Debug)]
pub(crate) struct WellTopology {
    pub regions: Vec<WellRegion>,
    pub issues: Vec<BulkCheckIssue>,
    nwell: Regions,
    pwell: Regions,
    orphan_nwell: usize,
}

pub(crate) fn index_rects(rects: &[Rect]) -> RectIndex {
    RectIndex::new(rects.iter().enumerate().map(|(i, &r)| (i as u32, r)))
}

pub(crate) fn indexed_overlap(index: &RectIndex, shapes: &[Rect], query: Rect) -> bool {
    let mut found = false;
    index.visit(query, |i| {
        found = shapes[i as usize].overlaps(query);
        !found
    });
    found
}

pub(crate) fn center(r: Rect) -> [i64; 2] {
    [r.lx.midpoint(r.ux), r.ly.midpoint(r.uy)]
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Rail {
    Power,
    Ground,
}

pub(crate) fn rail(name: &str) -> Option<Rail> {
    let upper = name.to_ascii_uppercase();
    let word = upper.split(['_', '!', ':']).next()?;
    match word {
        "VDD" | "AVDD" | "DVDD" | "VPWR" | "VCC" | "VDDIO" | "VDDA" | "VDDD" => Some(Rail::Power),
        "VSS" | "AVSS" | "DVSS" | "VGND" | "GND" | "VSSA" | "VSSD" | "0" => Some(Rail::Ground),
        _ => None,
    }
}

impl WellTopology {
    pub fn new(
        nwell: &[Rect],
        masks: &BTreeMap<GdsLayerPair, Vec<Rect>>,
        rules: &DeviceRecognitionRules,
        bbox: Option<Rect>,
    ) -> Self {
        let unmerged_pwell: Vec<_> = rules
            .extended
            .pwell
            .iter()
            .filter_map(|m| masks.get(m))
            .flatten()
            .copied()
            .collect();
        let buried: Vec<_> = rules
            .extended
            .deep_nwell
            .iter()
            .filter_map(|m| masks.get(m))
            .flatten()
            .copied()
            .collect();
        let mut pwell = subtract_rect_sets(&buried, nwell);
        pwell.extend(unmerged_pwell);
        let mut regions = vec![WellRegion {
            nwell: false,
            bbox,
            taps: Vec::new(),
            net: u32::MAX,
        }];
        let nwell = Regions::new(nwell.to_vec(), true, &mut regions);
        let pwell = Regions::new(union_rects(&pwell), false, &mut regions);
        let orphan_nwell = regions.len();
        regions.push(WellRegion {
            nwell: true,
            bbox: None,
            taps: Vec::new(),
            net: u32::MAX,
        });
        Self {
            regions,
            issues: Vec::new(),
            nwell,
            pwell,
            orphan_nwell,
        }
    }

    pub fn nwell_at(&self, body: Rect) -> bool {
        self.nwell.locate(body).is_some()
    }

    pub fn region(&self, body: Rect, nwell: bool) -> usize {
        if nwell {
            self.nwell.locate(body).unwrap_or(self.orphan_nwell)
        } else {
            self.pwell.locate(body).unwrap_or(0)
        }
    }

    pub fn locate_orphan_bodies(&mut self, gates: &[Rect], p_implants: &[Rect]) {
        let implant = index_rects(p_implants);
        for &gate in gates {
            if !self.nwell_at(gate) && indexed_overlap(&implant, p_implants, gate) {
                let bounds = &mut self.regions[self.orphan_nwell].bbox;
                *bounds = Some(bounds.map_or(gate, |bounds| bounds.union(gate)));
            }
        }
    }

    pub fn collect_taps(
        &mut self,
        shapes: &[ConductorShape],
        contacted: &[bool],
        gates: &[Rect],
        p_implants: &[Rect],
        n_implants: &[Rect],
        masks: &BTreeMap<GdsLayerPair, Vec<Rect>>,
        rules: &DeviceRecognitionRules,
    ) {
        let p_index = index_rects(p_implants);
        let n_index = index_rects(n_implants);
        let gate_index = index_rects(gates);
        let junction = rules
            .extended
            .junction
            .iter()
            .flat_map(|d| d.markers.iter());
        let edge_devices: Vec<_> = junction
            .chain(
                rules
                    .extended
                    .bipolar
                    .iter()
                    .filter(|rule| !rule.ring_collector)
                    .map(|rule| &rule.marker),
            )
            .filter_map(|m| masks.get(m))
            .flatten()
            .copied()
            .collect();
        let marker_index = index_rects(&edge_devices);
        let mut nearby = Vec::new();
        for (s, &has_contact) in shapes.iter().zip(contacted) {
            let separate = rules.tap_layer == Some(s.layer);
            let shared = rules.tap_layer.is_none() && rules.diff_layer == Some(s.layer);
            if !has_contact
                || (!separate && !shared)
                || indexed_overlap(&marker_index, &edge_devices, s.rect)
            {
                continue;
            }
            let is_nwell = self.nwell_at(s.rect);
            let p = indexed_overlap(&p_index, p_implants, s.rect);
            let n = indexed_overlap(&n_index, n_implants, s.rect);
            let mut matching = if is_nwell {
                !p && (n || rules.extended.unmarked_n_active)
            } else {
                p && !n
            };
            if matching && shared {
                gate_index.query(s.rect, &mut nearby);
                matching = !nearby.iter().any(|&i| {
                    let g = gates[i as usize];
                    let gx = g.lx.max(s.rect.lx) < g.ux.min(s.rect.ux);
                    let gy = g.ly.max(s.rect.ly) < g.uy.min(s.rect.uy);
                    gx || gy
                });
            }
            if matching {
                let id = self.region(s.rect, is_nwell);
                self.regions[id].taps.push(s.id);
            }
        }
    }
}
