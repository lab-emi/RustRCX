//! Fast local-region arbitrary-rectangle parasitic inspector for interactive
//! layout tools (`RustLayout`) and agent region queries (`rustrcx inspect-region`).

use crate::geom::Rect;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Layer-level 2.5D electrical model for arbitrary rectangles (aF/um^2, aF/um, ohm/sq).
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct LocalLayerModel {
    pub name: String,
    pub sheet_ohm_per_sq: f64,
    pub area_cap_af_per_um2: f64,
    pub perimeter_cap_af_per_um: f64,
    /// Sidewall coupling coefficient `K` in `C_sw = K / (d + offset)` (aF).
    pub sidewall_k_af: f64,
    /// Sidewall distance offset in um.
    pub sidewall_offset_um: f64,
    /// Maximum lateral coupling search distance in um.
    pub halo_um: f64,
}

/// Inter-layer overlap and sideoverlap model between `upper > lower`.
#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize)]
pub struct LocalLayerPair {
    pub upper: u32,
    pub lower: u32,
    pub overlap_af_per_um2: f64,
    pub sideoverlap_upper_af_per_um: f64,
    pub sideoverlap_lower_af_per_um: f64,
}

/// Complete local 2.5D technology description.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct LocalTech {
    pub dbu_per_um: f64,
    pub layers: Vec<LocalLayerModel>,
    pub pairs: Vec<LocalLayerPair>,
}

/// One conductor rectangle tagged with its logical layer and net ID.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct LocalShape {
    pub layer: u32,
    pub rect: Rect,
    pub net: u32,
}

/// Spatial coupling edge between two nets with exact DBU coordinates for UI overlay.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct CouplingHotspot {
    pub net_a: u32,
    pub net_b: u32,
    pub layer_a: u32,
    pub layer_b: u32,
    pub cap_ff: f64,
    pub anchor_a: [i64; 2],
    pub anchor_b: [i64; 2],
    pub kind: CouplingKind,
}

/// Physical mechanism of a coupling hotspot.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum CouplingKind {
    LateralSidewall,
    VerticalOverlap,
    VerticalSideOverlap,
}

/// Per-net summary produced by [`inspect_shapes`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct LocalNetSummary {
    pub net: u32,
    pub shapes: usize,
    pub area_um2: f64,
    pub ground_ff: f64,
    pub coupling_ff: f64,
    pub total_ff: f64,
    pub est_resistance_ohm: f64,
}

/// Output of [`inspect_shapes`].
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct LocalInspectReport {
    pub nets: Vec<LocalNetSummary>,
    pub hotspots: Vec<CouplingHotspot>,
    pub total_ground_ff: f64,
    pub total_coupling_ff: f64,
}

/// Subtract a slice of obscuring rectangles from `base`, returning disjoint rectangles.
#[must_use]
pub fn subtract_rects(base: Rect, covers: &[Rect]) -> Vec<Rect> {
    let mut pieces = vec![base];
    for &cov in covers {
        if !cov.has_area() {
            continue;
        }
        let mut next = Vec::with_capacity(pieces.len());
        for p in pieces {
            let Some(inter) = p.intersection(cov) else {
                next.push(p);
                continue;
            };
            if p.ly < inter.ly {
                next.push(Rect::new(p.lx, p.ly, p.ux, inter.ly));
            }
            if inter.uy < p.uy {
                next.push(Rect::new(p.lx, inter.uy, p.ux, p.uy));
            }
            if p.lx < inter.lx {
                next.push(Rect::new(p.lx, inter.ly, inter.lx, inter.uy));
            }
            if inter.ux < p.ux {
                next.push(Rect::new(inter.ux, inter.ly, p.ux, inter.uy));
            }
        }
        pieces = next;
        if pieces.is_empty() {
            break;
        }
    }
    pieces
}

/// Inspect a local collection of arbitrary-width conductor rectangles with exact
/// multi-layer vertical shielding and lateral nearest-neighbor sidewall coupling.
#[must_use]
pub fn inspect_shapes(
    shapes: &[LocalShape],
    tech: &LocalTech,
    max_hotspots: usize,
) -> LocalInspectReport {
    if shapes.is_empty() || tech.dbu_per_um <= 0.0 {
        return LocalInspectReport::default();
    }
    let dbu = tech.dbu_per_um;
    let inv_dbu = 1.0 / dbu;
    let inv_dbu2 = inv_dbu * inv_dbu;

    let mut pair_map: BTreeMap<(u32, u32), LocalLayerPair> = BTreeMap::new();
    for &p in &tech.pairs {
        pair_map.insert((p.upper, p.lower), p);
    }

    let mut by_layer: Vec<Vec<usize>> = vec![Vec::new(); tech.layers.len()];
    for (idx, s) in shapes.iter().enumerate() {
        if (s.layer as usize) < by_layer.len() && s.rect.has_area() {
            by_layer[s.layer as usize].push(idx);
        }
    }

    let mut net_stats: BTreeMap<u32, LocalNetSummary> = BTreeMap::new();
    let mut hotspots: Vec<CouplingHotspot> = Vec::new();
    let mut total_ground_ff = 0.0f64;
    let mut total_coupling_ff = 0.0f64;

    // 1. Area, multi-layer vertical shielded overlap, and perimeter/fringe capacitance.
    for (layer_idx, indices) in by_layer.iter().enumerate() {
        let model = &tech.layers[layer_idx];
        for &i in indices {
            let s = shapes[i];
            let area_um2 = s.rect.area_u128() as f64 * inv_dbu2;
            let w_um = s.rect.width() as f64 * inv_dbu;
            let h_um = s.rect.height() as f64 * inv_dbu;
            let perim_um = 2.0 * (w_um + h_um);
            let long_um = w_um.max(h_um);
            let short_um = w_um.min(h_um).max(1e-6);

            let entry = net_stats.entry(s.net).or_insert(LocalNetSummary {
                net: s.net,
                ..LocalNetSummary::default()
            });
            entry.shapes += 1;
            entry.area_um2 += area_um2;
            entry.est_resistance_ohm += model.sheet_ohm_per_sq * (long_um / short_um);

            // Walk lower layers from nearest downward; each layer shields layers below it.
            let mut remaining = vec![s.rect];
            for lower in (0..layer_idx).rev() {
                if remaining.is_empty() {
                    break;
                }
                let mut covers_this_layer = Vec::new();
                for &j in &by_layer[lower] {
                    let lo = shapes[j];
                    if !lo.rect.overlaps(s.rect) {
                        continue;
                    }
                    covers_this_layer.push(lo.rect);
                    let Some(pair) = pair_map.get(&(layer_idx as u32, lower as u32)) else {
                        continue;
                    };
                    let mut ov_area_dbu2 = 0u128;
                    for &rem in &remaining {
                        if let Some(inter) = rem.intersection(lo.rect) {
                            ov_area_dbu2 += inter.area_u128();
                        }
                    }
                    if ov_area_dbu2 > 0 && lo.net != s.net {
                        let c_ff =
                            (ov_area_dbu2 as f64 * inv_dbu2) * pair.overlap_af_per_um2 * 1e-3;
                        if c_ff > 0.0 {
                            total_coupling_ff += c_ff;
                            net_stats
                                .entry(s.net)
                                .or_insert(LocalNetSummary {
                                    net: s.net,
                                    ..LocalNetSummary::default()
                                })
                                .coupling_ff += c_ff;
                            net_stats
                                .entry(lo.net)
                                .or_insert(LocalNetSummary {
                                    net: lo.net,
                                    ..LocalNetSummary::default()
                                })
                                .coupling_ff += c_ff;
                            if let Some(inter) = s.rect.intersection(lo.rect) {
                                let mid = [(inter.lx + inter.ux) / 2, (inter.ly + inter.uy) / 2];
                                hotspots.push(CouplingHotspot {
                                    net_a: s.net.min(lo.net),
                                    net_b: s.net.max(lo.net),
                                    layer_a: s.layer,
                                    layer_b: lo.layer,
                                    cap_ff: c_ff,
                                    anchor_a: mid,
                                    anchor_b: mid,
                                    kind: CouplingKind::VerticalOverlap,
                                });
                            }
                        }
                    }
                }
                if !covers_this_layer.is_empty() {
                    let mut next_rem = Vec::new();
                    for rem in remaining {
                        next_rem.extend(subtract_rects(rem, &covers_this_layer));
                    }
                    remaining = next_rem;
                }
            }

            // Unshielded bottom face goes to substrate.
            let unshielded_dbu2: u128 = remaining.iter().map(|r| r.area_u128()).sum();
            let c_area_ff = (unshielded_dbu2 as f64 * inv_dbu2) * model.area_cap_af_per_um2 * 1e-3;
            let c_perim_ff = perim_um * model.perimeter_cap_af_per_um * 1e-3;
            let c_gnd = c_area_ff + c_perim_ff;
            total_ground_ff += c_gnd;
            net_stats.get_mut(&s.net).expect("net inserted").ground_ff += c_gnd;
        }

        // 2. Lateral same-layer sidewall coupling (pair counted once for i < j).
        let halo_dbu = (model.halo_um.max(2.0) * dbu).ceil() as i64;
        if model.sidewall_k_af <= 0.0 {
            continue;
        }
        for pos_a in 0..indices.len() {
            let a = shapes[indices[pos_a]];
            for pos_b in (pos_a + 1)..indices.len() {
                let b = shapes[indices[pos_b]];
                if a.net == b.net {
                    continue;
                }
                // Check horizontal facing (overlapping Y, separated X).
                let oy = a.rect.uy.min(b.rect.uy) - a.rect.ly.max(b.rect.ly);
                let dx = if a.rect.ux <= b.rect.lx {
                    b.rect.lx - a.rect.ux
                } else if b.rect.ux <= a.rect.lx {
                    a.rect.lx - b.rect.ux
                } else {
                    -1
                };
                if oy > 0 && dx > 0 && dx <= halo_dbu {
                    let dist_um = dx as f64 * inv_dbu;
                    let denom = (dist_um + model.sidewall_offset_um).max(0.01);
                    let run_um = oy as f64 * inv_dbu;
                    let c_ff = (model.sidewall_k_af / denom) * run_um * 1e-3;
                    if c_ff > 0.0 {
                        total_coupling_ff += c_ff;
                        net_stats.get_mut(&a.net).expect("net").coupling_ff += c_ff;
                        net_stats.get_mut(&b.net).expect("net").coupling_ff += c_ff;
                        let my = (a.rect.ly.max(b.rect.ly) + a.rect.uy.min(b.rect.uy)) / 2;
                        let (xa, xb) = if a.rect.ux <= b.rect.lx {
                            (a.rect.ux, b.rect.lx)
                        } else {
                            (a.rect.lx, b.rect.ux)
                        };
                        hotspots.push(CouplingHotspot {
                            net_a: a.net.min(b.net),
                            net_b: a.net.max(b.net),
                            layer_a: a.layer,
                            layer_b: b.layer,
                            cap_ff: c_ff,
                            anchor_a: [xa, my],
                            anchor_b: [xb, my],
                            kind: CouplingKind::LateralSidewall,
                        });
                    }
                    continue;
                }
                // Check vertical facing (overlapping X, separated Y).
                let ox = a.rect.ux.min(b.rect.ux) - a.rect.lx.max(b.rect.lx);
                let dy = if a.rect.uy <= b.rect.ly {
                    b.rect.ly - a.rect.uy
                } else if b.rect.uy <= a.rect.ly {
                    a.rect.ly - b.rect.uy
                } else {
                    -1
                };
                if ox > 0 && dy > 0 && dy <= halo_dbu {
                    let dist_um = dy as f64 * inv_dbu;
                    let denom = (dist_um + model.sidewall_offset_um).max(0.01);
                    let run_um = ox as f64 * inv_dbu;
                    let c_ff = (model.sidewall_k_af / denom) * run_um * 1e-3;
                    if c_ff > 0.0 {
                        total_coupling_ff += c_ff;
                        net_stats.get_mut(&a.net).expect("net").coupling_ff += c_ff;
                        net_stats.get_mut(&b.net).expect("net").coupling_ff += c_ff;
                        let mx = (a.rect.lx.max(b.rect.lx) + a.rect.ux.min(b.rect.ux)) / 2;
                        let (ya, yb) = if a.rect.uy <= b.rect.ly {
                            (a.rect.uy, b.rect.ly)
                        } else {
                            (a.rect.ly, b.rect.uy)
                        };
                        hotspots.push(CouplingHotspot {
                            net_a: a.net.min(b.net),
                            net_b: a.net.max(b.net),
                            layer_a: a.layer,
                            layer_b: b.layer,
                            cap_ff: c_ff,
                            anchor_a: [mx, ya],
                            anchor_b: [mx, yb],
                            kind: CouplingKind::LateralSidewall,
                        });
                    }
                }
            }
        }
    }

    for summary in net_stats.values_mut() {
        summary.total_ff = summary.ground_ff + summary.coupling_ff;
    }
    hotspots.sort_by(|a, b| {
        b.cap_ff
            .total_cmp(&a.cap_ff)
            .then_with(|| a.net_a.cmp(&b.net_a))
            .then_with(|| a.net_b.cmp(&b.net_b))
    });
    if max_hotspots > 0 && hotspots.len() > max_hotspots {
        hotspots.truncate(max_hotspots);
    }

    LocalInspectReport {
        nets: net_stats.into_values().collect(),
        hotspots,
        total_ground_ff,
        total_coupling_ff,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vertical_shielding_prevents_double_counting_and_detects_sidewall() {
        let tech = LocalTech {
            dbu_per_um: 1000.0,
            layers: vec![
                LocalLayerModel {
                    name: "M1".into(),
                    sheet_ohm_per_sq: 0.125,
                    area_cap_af_per_um2: 26.0,
                    perimeter_cap_af_per_um: 36.0,
                    sidewall_k_af: 45.56,
                    sidewall_offset_um: 0.268,
                    halo_um: 5.0,
                },
                LocalLayerModel {
                    name: "M2".into(),
                    sheet_ohm_per_sq: 0.125,
                    area_cap_af_per_um2: 18.4,
                    perimeter_cap_af_per_um: 33.0,
                    sidewall_k_af: 50.0,
                    sidewall_offset_um: 0.308,
                    halo_um: 5.0,
                },
            ],
            pairs: vec![LocalLayerPair {
                upper: 1,
                lower: 0,
                overlap_af_per_um2: 133.9,
                sideoverlap_upper_af_per_um: 49.5,
                sideoverlap_lower_af_per_um: 31.0,
            }],
        };
        let shapes = vec![
            LocalShape {
                layer: 0,
                rect: Rect::new(0, 0, 10_000, 1000),
                net: 1,
            },
            LocalShape {
                layer: 0,
                rect: Rect::new(0, 1200, 10_000, 2200),
                net: 2,
            },
            LocalShape {
                layer: 1,
                rect: Rect::new(2000, 0, 4000, 1000),
                net: 3,
            },
        ];
        let report = inspect_shapes(&shapes, &tech, 16);
        assert_eq!(report.nets.len(), 3);
        assert!(report.total_coupling_ff > 0.0);
        // Net 3 is fully shielded by Net 1 underneath: its area cap to substrate must be 0,
        // so its ground cap is purely perimeter = 2*(2 + 1)*33 aF = 0.198 fF.
        let n3 = report.nets.iter().find(|n| n.net == 3).expect("net 3");
        assert!((n3.ground_ff - 0.198).abs() < 1e-9, "got {}", n3.ground_ff);
        // Overlap coupling between Net 3 and Net 1 = 2 um^2 * 133.9 aF/um^2 = 0.2678 fF.
        assert!(
            (n3.coupling_ff - 0.2678).abs() < 1e-9,
            "got {}",
            n3.coupling_ff
        );
        assert!(
            report
                .hotspots
                .iter()
                .any(|h| h.kind == CouplingKind::LateralSidewall && h.net_a == 1 && h.net_b == 2)
        );
    }
}
