//! Parallel arbitrary-polygon 2.5D parasitic capacitance extractor with exact
//! multi-layer vertical shielding, exposed-edge fringe & sideoverlap, nearest-neighbor
//! lateral sidewall visibility, lateral fringe screening, diagonal coupling, and via cap.

use crate::connectivity::{ConnectedLayout, RectGrid};
use crate::poly::{BoundaryEdge, EdgeDir, exposed_boundary_edges};
use rayon::prelude::*;
use rustrcx_core::geom::Rect;
use rustrcx_core::local::{CouplingHotspot, CouplingKind, subtract_rects};
use rustrcx_profile::{ConductorKind, LayerPairCap, ProcessStack};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Extracted 2.5D capacitance breakdown for a [`ConnectedLayout`].
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Cap25dResult {
    /// Grounded (to substrate) capacitance per net, in femtofarads (`fF`).
    pub ground_ff: Vec<f64>,
    /// Symmetric cross-net coupling capacitance `(net_a < net_b) -> fF`.
    pub coupling_ff: BTreeMap<(u32, u32), f64>,
    /// Per-shape ground capacitance (`fF`) for distributed RC attachment.
    pub shape_ground_ff: Vec<f64>,
    /// Per-shape coupling attributions `(shape_a, shape_b, ff)` for distributed RCC.
    pub shape_couplings: Vec<(u32, u32, f64)>,
    /// Top spatial coupling hotspots for `RustLayout` visualization.
    pub hotspots: Vec<CouplingHotspot>,
    /// Component breakdown diagnostics (`fF`).
    pub total_area_ff: f64,
    pub total_perimeter_ff: f64,
    pub total_overlap_ff: f64,
    pub total_sideoverlap_ff: f64,
    pub total_sidewall_ff: f64,
    pub total_diagonal_ff: f64,
    pub total_via_ff: f64,
}

impl Cap25dResult {
    /// Total grounded capacitance across all nets (`fF`).
    #[must_use]
    pub fn total_ground_ff(&self) -> f64 {
        self.ground_ff.iter().sum()
    }

    /// Total coupling capacitance (each cross-net pair counted once, `fF`).
    #[must_use]
    pub fn total_coupling_ff(&self) -> f64 {
        self.coupling_ff.values().sum()
    }

    /// Per-net total capacitance (`ground + sum of incident couplings`, `fF`).
    #[must_use]
    pub fn net_totals_ff(&self) -> Vec<f64> {
        let mut totals = self.ground_ff.clone();
        for (&(a, b), &c) in &self.coupling_ff {
            totals[a as usize] += c;
            totals[b as usize] += c;
        }
        totals
    }
}

#[derive(Default)]
struct LayerAccum {
    shape_ground_ff: Vec<(u32, f64)>,
    shape_couplings: Vec<(u32, u32, f64)>,
    hotspots: Vec<CouplingHotspot>,
    area_ff: f64,
    perimeter_ff: f64,
    overlap_ff: f64,
    sideoverlap_ff: f64,
    sidewall_ff: f64,
    diagonal_ff: f64,
}

impl LayerAccum {
    fn merge_from(&mut self, other: Self) {
        self.shape_ground_ff.extend(other.shape_ground_ff);
        self.shape_couplings.extend(other.shape_couplings);
        self.hotspots.extend(other.hotspots);
        self.area_ff += other.area_ff;
        self.perimeter_ff += other.perimeter_ff;
        self.overlap_ff += other.overlap_ff;
        self.sideoverlap_ff += other.sideoverlap_ff;
        self.sidewall_ff += other.sidewall_ff;
        self.diagonal_ff += other.diagonal_ff;
    }
}

/// Auxiliary spatial context for intrinsic MOSFET channel exclusion and NWell substrate coupling.
struct WellGateContext {
    gate_grid: RectGrid,
    nwell_grid: RectGrid,
    nwell_net: Option<(u32, u32)>, // (net_id, anchor_shape_id)
}

/// Compute exact 2.5D multi-layer shielded capacitances for every conductor shape in `layout`.
#[must_use]
pub fn extract_cap_25d(
    layout: &ConnectedLayout,
    stack: &ProcessStack,
    include_diagonal: bool,
    max_hotspots: usize,
) -> Cap25dResult {
    let n_layers = stack.conductors.len();
    let n_nets = layout.nets.len();
    let n_shapes = layout.shapes.len();
    if n_shapes == 0 || n_layers == 0 {
        return Cap25dResult {
            ground_ff: vec![0.0; n_nets],
            shape_ground_ff: vec![0.0; n_shapes],
            ..Cap25dResult::default()
        };
    }

    let dbu = layout.dbu_per_um;
    let inv_dbu = 1.0 / dbu;
    let inv_dbu2 = inv_dbu * inv_dbu;
    let pair_table = stack.pair_table();

    // Build per-layer spatial grids in parallel.
    let grid_cell = (dbu * 4.0).round().max(100.0) as i64;
    let grids: Vec<RectGrid> = (0..n_layers)
        .into_par_iter()
        .map(|li| {
            let items: Vec<(u32, Rect)> = layout.shapes_by_layer[li]
                .iter()
                .map(|&id| (id, layout.shapes[id as usize].rect))
                .collect();
            RectGrid::build(&items, grid_cell)
        })
        .collect();

    // Extract exposed outer boundary edges per layer in parallel.
    // Grouping by net ensures internal seams between same-net abutting rectangles cancel out.
    let edges_by_layer: Vec<Vec<BoundaryEdge>> = (0..n_layers)
        .into_par_iter()
        .map(|li| {
            if !stack.conductors[li].extract_parasitics || layout.shapes_by_layer[li].is_empty() {
                return Vec::new();
            }
            let tagged: Vec<(u32, Rect)> = layout.shapes_by_layer[li]
                .iter()
                .map(|&id| (id, layout.shapes[id as usize].rect))
                .collect();
            exposed_boundary_edges(&tagged)
        })
        .collect();

    // Build auxiliary grids for MOSFET gate channel exclusion and NWell well-tie attribution.
    let gate_items: Vec<(u32, Rect)> = layout
        .gate_rects
        .iter()
        .enumerate()
        .map(|(i, &r)| (i as u32, r))
        .collect();
    let nwell_items: Vec<(u32, Rect)> = layout
        .nwell_rects
        .iter()
        .enumerate()
        .map(|(i, &r)| (i as u32, r))
        .collect();
    let nwell_net = if !layout.nwell_rects.is_empty() {
        layout
            .nets
            .iter()
            .find(|n| {
                let up = n.name.to_ascii_uppercase();
                up == "VDD" || up == "VPWR" || up == "DVDD" || up == "VCC"
            })
            .and_then(|n| {
                layout
                    .shapes
                    .iter()
                    .find(|s| s.net == n.id)
                    .map(|s| (n.id, s.id))
            })
    } else {
        None
    };
    let wg_ctx = WellGateContext {
        gate_grid: RectGrid::build(&gate_items, grid_cell),
        nwell_grid: RectGrid::build(&nwell_items, grid_cell),
        nwell_net,
    };

    // Parallel per-layer capacitance extraction (with inner chunk parallelism for huge layers).
    let layer_accums: Vec<LayerAccum> = (0..n_layers)
        .into_par_iter()
        .map(|li| {
            extract_single_layer(
                li,
                layout,
                stack,
                &grids,
                &edges_by_layer[li],
                &pair_table,
                &wg_ctx,
                inv_dbu,
                inv_dbu2,
                include_diagonal,
            )
        })
        .collect();

    // Deterministically merge layer accumulators in layer order.
    let mut ground_ff = vec![0.0f64; n_nets];
    let mut shape_ground_ff = vec![0.0f64; n_shapes];
    let mut coupling_ff: BTreeMap<(u32, u32), f64> = BTreeMap::new();
    let mut shape_couplings: Vec<(u32, u32, f64)> = Vec::new();
    let mut hotspots: Vec<CouplingHotspot> = Vec::new();
    let mut total_area_ff = 0.0;
    let mut total_perimeter_ff = 0.0;
    let mut total_overlap_ff = 0.0;
    let mut total_sideoverlap_ff = 0.0;
    let mut total_sidewall_ff = 0.0;
    let mut total_diagonal_ff = 0.0;

    for acc in layer_accums {
        total_area_ff += acc.area_ff;
        total_perimeter_ff += acc.perimeter_ff;
        total_overlap_ff += acc.overlap_ff;
        total_sideoverlap_ff += acc.sideoverlap_ff;
        total_sidewall_ff += acc.sidewall_ff;
        total_diagonal_ff += acc.diagonal_ff;

        for (sid, gff) in acc.shape_ground_ff {
            if gff > 0.0 {
                let s = &layout.shapes[sid as usize];
                if !s.excluded && !layout.nets[s.net as usize].is_excluded {
                    shape_ground_ff[sid as usize] += gff;
                    ground_ff[s.net as usize] += gff;
                }
            }
        }
        for (sa, sb, cff) in acc.shape_couplings {
            if cff <= 0.0 {
                continue;
            }
            let a = &layout.shapes[sa as usize];
            let b = &layout.shapes[sb as usize];
            if a.net == b.net {
                continue;
            }
            if a.excluded && b.excluded {
                continue;
            }
            let (na, nb) = if a.net < b.net {
                (a.net, b.net)
            } else {
                (b.net, a.net)
            };
            *coupling_ff.entry((na, nb)).or_insert(0.0) += cff;
            shape_couplings.push((sa, sb, cff));
        }
        hotspots.extend(acc.hotspots);
    }

    // Add via cut capacitance.
    let mut total_via_ff = 0.0;
    for v in &layout.vias {
        let via_def = &stack.vias[v.via_layer];
        if via_def.cap_af_per_cut <= 0.0 {
            continue;
        }
        let s_up = &layout.shapes[v.upper_shape as usize];
        if s_up.excluded || layout.nets[v.net as usize].is_excluded {
            continue;
        }
        let c_ff = f64::from(v.cut_count) * via_def.cap_af_per_cut * 1e-3;
        shape_ground_ff[v.upper_shape as usize] += c_ff;
        ground_ff[v.net as usize] += c_ff;
        total_via_ff += c_ff;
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

    Cap25dResult {
        ground_ff,
        coupling_ff,
        shape_ground_ff,
        shape_couplings,
        hotspots,
        total_area_ff,
        total_perimeter_ff,
        total_overlap_ff,
        total_sideoverlap_ff,
        total_sidewall_ff,
        total_diagonal_ff,
        total_via_ff,
    }
}

fn extract_single_layer(
    li: usize,
    layout: &ConnectedLayout,
    stack: &ProcessStack,
    grids: &[RectGrid],
    edges: &[BoundaryEdge],
    pair_table: &BTreeMap<(usize, usize), LayerPairCap>,
    wg_ctx: &WellGateContext,
    inv_dbu: f64,
    inv_dbu2: f64,
    include_diagonal: bool,
) -> LayerAccum {
    let cond = &stack.conductors[li];
    if !cond.extract_parasitics {
        return LayerAccum::default();
    }

    // ------------------------------------------------------------------
    // 1. Face Area & Exact Multi-Layer Vertical Shielded Overlap
    //    (chunk-parallelized inside large layers for full multi-core scaling)
    // ------------------------------------------------------------------
    let shape_ids = &layout.shapes_by_layer[li];
    let mut acc = if shape_ids.len() >= 512 {
        let chunks: Vec<LayerAccum> = shape_ids
            .par_chunks(256)
            .map(|chunk| {
                extract_layer_area_chunk(
                    li, chunk, layout, stack, grids, pair_table, wg_ctx, inv_dbu2,
                )
            })
            .collect();
        let mut merged = LayerAccum::default();
        for c in chunks {
            merged.merge_from(c);
        }
        merged
    } else {
        extract_layer_area_chunk(
            li, shape_ids, layout, stack, grids, pair_table, wg_ctx, inv_dbu2,
        )
    };

    // ------------------------------------------------------------------
    // 2. Exposed Edges: Exact 1D Nearest-Neighbor Lateral Sidewall,
    //    Screened Fringe / SideOverlap (Upper & Lower), and Diagonal
    //    (chunk-parallelized inside large layers)
    // ------------------------------------------------------------------
    let edge_acc = if edges.len() >= 1024 {
        let chunks: Vec<LayerAccum> = edges
            .par_chunks(512)
            .map(|chunk| {
                extract_layer_edge_chunk(
                    li,
                    chunk,
                    layout,
                    stack,
                    grids,
                    pair_table,
                    wg_ctx,
                    inv_dbu,
                    include_diagonal,
                )
            })
            .collect();
        let mut merged = LayerAccum::default();
        for c in chunks {
            merged.merge_from(c);
        }
        merged
    } else {
        extract_layer_edge_chunk(
            li,
            edges,
            layout,
            stack,
            grids,
            pair_table,
            wg_ctx,
            inv_dbu,
            include_diagonal,
        )
    };
    acc.merge_from(edge_acc);
    acc
}

#[allow(clippy::too_many_arguments)]
fn extract_layer_area_chunk(
    li: usize,
    shape_ids: &[u32],
    layout: &ConnectedLayout,
    stack: &ProcessStack,
    grids: &[RectGrid],
    pair_table: &BTreeMap<(usize, usize), LayerPairCap>,
    wg_ctx: &WellGateContext,
    inv_dbu2: f64,
) -> LayerAccum {
    let mut acc = LayerAccum::default();
    let cond = &stack.conductors[li];
    let is_poly = cond.kind == ConductorKind::Poly;
    let mut hits: Vec<u32> = Vec::with_capacity(64);
    let mut covers: Vec<Rect> = Vec::with_capacity(32);

    for &sid in shape_ids {
        let s = layout.shapes[sid as usize];
        let mut remaining = vec![s.rect];

        // Subtract intrinsic MOSFET gate channel area (`poly & diff`) from field-poly area extraction
        // so `Cox` / `Cgb` is never double-counted alongside the extracted MOSFET device model.
        if is_poly && !layout.gate_rects.is_empty() {
            wg_ctx.gate_grid.query(s.rect, &mut hits);
            covers.clear();
            for &gid in &hits {
                let gr = layout.gate_rects[gid as usize];
                if gr.overlaps(s.rect) {
                    covers.push(gr);
                }
            }
            if !covers.is_empty() {
                let mut next = Vec::with_capacity(remaining.len());
                for rem in remaining {
                    next.extend(subtract_rects(rem, &covers));
                }
                remaining = next;
            }
        }

        for lower in (0..li).rev() {
            if remaining.is_empty() {
                break;
            }
            if !stack.conductors[lower].extract_parasitics {
                continue;
            }
            grids[lower].query(s.rect, &mut hits);
            if hits.is_empty() {
                continue;
            }
            covers.clear();
            let pair = pair_table.get(&(li, lower));

            for &lo_id in &hits {
                let lo = layout.shapes[lo_id as usize];
                if !lo.rect.overlaps(s.rect) {
                    continue;
                }
                covers.push(lo.rect);

                if lo.net == s.net || (s.excluded && lo.excluded) {
                    continue;
                }
                if let Some(pair) = pair {
                    let mut ov_dbu2 = 0u128;
                    for &rem in &remaining {
                        if let Some(inter) = rem.intersection(lo.rect) {
                            ov_dbu2 += inter.area_u128();
                        }
                    }
                    if ov_dbu2 > 0 {
                        let c_ff = (ov_dbu2 as f64 * inv_dbu2) * pair.overlap_af_per_um2 * 1e-3;
                        acc.overlap_ff += c_ff;
                        acc.shape_couplings.push((sid, lo_id, c_ff));
                        if let Some(inter) = s.rect.intersection(lo.rect) {
                            let mid = [(inter.lx + inter.ux) / 2, (inter.ly + inter.uy) / 2];
                            acc.hotspots.push(CouplingHotspot {
                                net_a: s.net.min(lo.net),
                                net_b: s.net.max(lo.net),
                                layer_a: li as u32,
                                layer_b: lower as u32,
                                cap_ff: c_ff,
                                anchor_a: mid,
                                anchor_b: mid,
                                kind: CouplingKind::VerticalOverlap,
                            });
                        }
                    }
                }
            }
            if !covers.is_empty() {
                let mut next = Vec::with_capacity(remaining.len());
                for rem in remaining {
                    next.extend(subtract_rects(rem, &covers));
                }
                remaining = next;
            }
        }

        // Unshielded bottom face couples to substrate (`z = 0`), or to `NWell` net for field poly over NWell.
        if !remaining.is_empty() && cond.area_cap_af_per_um2 > 0.0 {
            if is_poly {
                if let Some((nw_net, nw_shape)) = wg_ctx.nwell_net {
                    if s.net != nw_net {
                        wg_ctx.nwell_grid.query(s.rect, &mut hits);
                        covers.clear();
                        for &nwid in &hits {
                            let nr = layout.nwell_rects[nwid as usize];
                            if nr.overlaps(s.rect) {
                                covers.push(nr);
                            }
                        }
                        if !covers.is_empty() {
                            let mut sub_dbu2 = 0u128;
                            let mut nw_dbu2 = 0u128;
                            for rem in remaining {
                                let total_a = rem.area_u128();
                                let outside: u128 = subtract_rects(rem, &covers)
                                    .iter()
                                    .map(|r| r.area_u128())
                                    .sum();
                                sub_dbu2 += outside;
                                nw_dbu2 += total_a.saturating_sub(outside);
                            }
                            if sub_dbu2 > 0 {
                                let c_ff =
                                    (sub_dbu2 as f64 * inv_dbu2) * cond.area_cap_af_per_um2 * 1e-3;
                                acc.area_ff += c_ff;
                                acc.shape_ground_ff.push((sid, c_ff));
                            }
                            if nw_dbu2 > 0 {
                                let c_ff =
                                    (nw_dbu2 as f64 * inv_dbu2) * cond.area_cap_af_per_um2 * 1e-3;
                                acc.overlap_ff += c_ff;
                                acc.shape_couplings.push((sid, nw_shape, c_ff));
                            }
                            continue;
                        }
                    }
                }
            }
            let unshielded_dbu2: u128 = remaining.iter().map(|r| r.area_u128()).sum();
            let c_ff = (unshielded_dbu2 as f64 * inv_dbu2) * cond.area_cap_af_per_um2 * 1e-3;
            acc.area_ff += c_ff;
            acc.shape_ground_ff.push((sid, c_ff));
        }
    }
    acc
}

#[allow(clippy::too_many_arguments)]
fn extract_layer_edge_chunk(
    li: usize,
    edges: &[BoundaryEdge],
    layout: &ConnectedLayout,
    stack: &ProcessStack,
    grids: &[RectGrid],
    pair_table: &BTreeMap<(usize, usize), LayerPairCap>,
    wg_ctx: &WellGateContext,
    inv_dbu: f64,
    include_diagonal: bool,
) -> LayerAccum {
    let mut acc = LayerAccum::default();
    let cond = &stack.conductors[li];
    let is_poly = cond.kind == ConductorKind::Poly;
    let n_layers = stack.conductors.len();
    let halo_dbu = (cond.halo_um.max(1.0) / inv_dbu).ceil() as i64;
    let h_eff = cond.z_bottom_um.max(0.25);

    let mut hits: Vec<u32> = Vec::with_capacity(64);
    let mut neighbors: Vec<(i64, i64, i64, u32)> = Vec::with_capacity(32);
    let mut uncov: Vec<(i64, i64)> = Vec::with_capacity(16);
    let mut next_uncov: Vec<(i64, i64)> = Vec::with_capacity(16);

    for &edge in edges {
        let s = layout.shapes[edge.owner as usize];
        let search_box = edge_halo_box(edge, halo_dbu);

        // 2a. Same-layer lateral sidewall nearest-neighbor visibility sweep.
        neighbors.clear();
        if cond.sidewall_k_af > 0.0 {
            grids[li].query(search_box, &mut hits);
            for &nid in &hits {
                if nid == edge.owner {
                    continue;
                }
                let nb = layout.shapes[nid as usize];
                if let Some((dist, ov_lo, ov_hi)) = facing_span(edge, nb.rect, halo_dbu) {
                    neighbors.push((dist, ov_lo, ov_hi, nid));
                }
            }
            neighbors.sort_unstable_by_key(|n| (n.0, n.3));
        }

        uncov.clear();
        uncov.push((edge.lo, edge.hi));

        // Track fringe screening weight per sub-interval: closer neighbors absorb part of
        // the edge's vertical fringe field into the lateral sidewall capacitor.
        let mut screened_len_um = 0.0f64;

        for &(dist, n_lo, n_hi, nb_id) in &neighbors {
            if uncov.is_empty() {
                break;
            }
            let nb = layout.shapes[nb_id as usize];
            let dist_um = dist as f64 * inv_dbu;
            let denom = (dist_um + cond.sidewall_offset_um).max(0.02);
            // Smooth electrostatic field-line conservation factor (0 at touching, 1 at far).
            let vertical_retention = 1.0 - (-dist_um / (0.85 * h_eff)).exp();

            next_uncov.clear();
            let mut vis_dbu = 0i64;
            for &(u_lo, u_hi) in &uncov {
                let a = u_lo.max(n_lo);
                let b = u_hi.min(n_hi);
                if a < b {
                    vis_dbu += b - a;
                    if u_lo < a {
                        next_uncov.push((u_lo, a));
                    }
                    if b < u_hi {
                        next_uncov.push((b, u_hi));
                    }
                } else {
                    next_uncov.push((u_lo, u_hi));
                }
            }
            std::mem::swap(&mut uncov, &mut next_uncov);

            if vis_dbu > 0 {
                let vis_um = vis_dbu as f64 * inv_dbu;
                screened_len_um += vis_um * vertical_retention;

                // Each side of a facing different-net pair adds half -> exact symmetry & single count.
                if nb.net != s.net && !(s.excluded && nb.excluded) {
                    let c_half_ff = 0.5 * (cond.sidewall_k_af / denom) * vis_um * 1e-3;
                    acc.sidewall_ff += c_half_ff;
                    acc.shape_couplings.push((edge.owner, nb_id, c_half_ff));
                    if edge.owner < nb_id && c_half_ff > 0.005 {
                        let (p_a, p_b) = edge_midpoint_pair(edge, dist);
                        acc.hotspots.push(CouplingHotspot {
                            net_a: s.net.min(nb.net),
                            net_b: s.net.max(nb.net),
                            layer_a: li as u32,
                            layer_b: li as u32,
                            cap_ff: c_half_ff * 2.0,
                            anchor_a: p_a,
                            anchor_b: p_b,
                            kind: CouplingKind::LateralSidewall,
                        });
                    }
                }
            }
        }

        // Unobstructed edge intervals keep 100% of vertical fringe.
        for &(u_lo, u_hi) in &uncov {
            screened_len_um += (u_hi - u_lo) as f64 * inv_dbu;
        }

        let total_edge_um = edge.len_dbu() as f64 * inv_dbu;
        if total_edge_um <= 0.0 || screened_len_um <= 0.0 {
            continue;
        }
        let fringe_scale = (screened_len_um / total_edge_um).clamp(0.0, 1.0);

        // 2b. Downward Fringe / SideOverlap onto nearest lower conductor plate or substrate.
        let edge_strip = edge_footprint_rect(edge, 1);
        let mut rem_down = vec![(edge.lo, edge.hi)];
        for lower in (0..li).rev() {
            if rem_down.is_empty() {
                break;
            }
            if !stack.conductors[lower].extract_parasitics {
                continue;
            }
            let Some(pair) = pair_table.get(&(li, lower)) else {
                continue;
            };
            grids[lower].query(edge_strip, &mut hits);
            for &lo_id in &hits {
                if rem_down.is_empty() {
                    break;
                }
                let lo = layout.shapes[lo_id as usize];
                if !lo.rect.touches(edge_strip) {
                    continue;
                }
                let (c_lo, c_hi) = if edge.is_vertical() {
                    (lo.rect.ly, lo.rect.uy)
                } else {
                    (lo.rect.lx, lo.rect.ux)
                };
                next_uncov.clear();
                let mut hit_dbu = 0i64;
                for &(r_lo, r_hi) in &rem_down {
                    let a = r_lo.max(c_lo);
                    let b = r_hi.min(c_hi);
                    if a < b {
                        hit_dbu += b - a;
                        if r_lo < a {
                            next_uncov.push((r_lo, a));
                        }
                        if b < r_hi {
                            next_uncov.push((b, r_hi));
                        }
                    } else {
                        next_uncov.push((r_lo, r_hi));
                    }
                }
                std::mem::swap(&mut rem_down, &mut next_uncov);
                if hit_dbu > 0 && lo.net != s.net && !(s.excluded && lo.excluded) {
                    let hit_um = hit_dbu as f64 * inv_dbu * fringe_scale;
                    let c_ff = hit_um * pair.sideoverlap_upper_af_per_um * 1e-3;
                    acc.sideoverlap_ff += c_ff;
                    acc.shape_couplings.push((edge.owner, lo_id, c_ff));
                }
            }
        }

        // Unshielded downward edge length goes to substrate perimeter capacitance
        // (for `Poly`, exclude intrinsic MOSFET channel edges and attribute NWell spans to NWell net).
        if !rem_down.is_empty() && cond.perimeter_cap_af_per_um > 0.0 {
            if is_poly && !layout.gate_rects.is_empty() {
                wg_ctx.gate_grid.query(edge_strip, &mut hits);
                for &gid in &hits {
                    let gr = layout.gate_rects[gid as usize];
                    if !gr.touches(edge_strip) {
                        continue;
                    }
                    let (g_lo, g_hi) = if edge.is_vertical() {
                        (gr.ly, gr.uy)
                    } else {
                        (gr.lx, gr.ux)
                    };
                    next_uncov.clear();
                    for &(r_lo, r_hi) in &rem_down {
                        let a = r_lo.max(g_lo);
                        let b = r_hi.min(g_hi);
                        if a < b {
                            if r_lo < a {
                                next_uncov.push((r_lo, a));
                            }
                            if b < r_hi {
                                next_uncov.push((b, r_hi));
                            }
                        } else {
                            next_uncov.push((r_lo, r_hi));
                        }
                    }
                    std::mem::swap(&mut rem_down, &mut next_uncov);
                }
            }

            if !rem_down.is_empty() {
                let mut nw_dbu = 0i64;
                let nw_target = if is_poly {
                    wg_ctx.nwell_net.filter(|&(nw_net, _)| s.net != nw_net)
                } else {
                    None
                };
                if let Some((_, nw_shape)) = nw_target {
                    wg_ctx.nwell_grid.query(edge_strip, &mut hits);
                    for &nwid in &hits {
                        let nr = layout.nwell_rects[nwid as usize];
                        if !nr.touches(edge_strip) {
                            continue;
                        }
                        let (n_lo, n_hi) = if edge.is_vertical() {
                            (nr.ly, nr.uy)
                        } else {
                            (nr.lx, nr.ux)
                        };
                        next_uncov.clear();
                        for &(r_lo, r_hi) in &rem_down {
                            let a = r_lo.max(n_lo);
                            let b = r_hi.min(n_hi);
                            if a < b {
                                nw_dbu += b - a;
                                if r_lo < a {
                                    next_uncov.push((r_lo, a));
                                }
                                if b < r_hi {
                                    next_uncov.push((b, r_hi));
                                }
                            } else {
                                next_uncov.push((r_lo, r_hi));
                            }
                        }
                        std::mem::swap(&mut rem_down, &mut next_uncov);
                    }
                    if nw_dbu > 0 {
                        let nw_um = nw_dbu as f64 * inv_dbu * fringe_scale;
                        let c_ff = nw_um * cond.perimeter_cap_af_per_um * 1e-3;
                        acc.sideoverlap_ff += c_ff;
                        acc.shape_couplings.push((edge.owner, nw_shape, c_ff));
                    }
                }
                if !rem_down.is_empty() {
                    let sub_dbu: i64 = rem_down.iter().map(|&(a, b)| b - a).sum();
                    let sub_um = sub_dbu as f64 * inv_dbu * fringe_scale;
                    let c_ff = sub_um * cond.perimeter_cap_af_per_um * 1e-3;
                    acc.perimeter_ff += c_ff;
                    acc.shape_ground_ff.push((edge.owner, c_ff));
                }
            }
        }

        // 2c. Upward SideOverlap onto nearest upper plate directly above this edge.
        let mut rem_up = vec![(edge.lo, edge.hi)];
        for upper in (li + 1)..n_layers {
            if rem_up.is_empty() {
                break;
            }
            if !stack.conductors[upper].extract_parasitics {
                continue;
            }
            let Some(pair) = pair_table.get(&(upper, li)) else {
                continue;
            };
            grids[upper].query(edge_strip, &mut hits);
            for &up_id in &hits {
                if rem_up.is_empty() {
                    break;
                }
                let up = layout.shapes[up_id as usize];
                if !up.rect.touches(edge_strip) {
                    continue;
                }
                let (c_lo, c_hi) = if edge.is_vertical() {
                    (up.rect.ly, up.rect.uy)
                } else {
                    (up.rect.lx, up.rect.ux)
                };
                next_uncov.clear();
                let mut hit_dbu = 0i64;
                for &(r_lo, r_hi) in &rem_up {
                    let a = r_lo.max(c_lo);
                    let b = r_hi.min(c_hi);
                    if a < b {
                        hit_dbu += b - a;
                        if r_lo < a {
                            next_uncov.push((r_lo, a));
                        }
                        if b < r_hi {
                            next_uncov.push((b, r_hi));
                        }
                    } else {
                        next_uncov.push((r_lo, r_hi));
                    }
                }
                std::mem::swap(&mut rem_up, &mut next_uncov);
                if hit_dbu > 0 && up.net != s.net && !(s.excluded && up.excluded) {
                    let hit_um = hit_dbu as f64 * inv_dbu * fringe_scale;
                    let c_ff = hit_um * pair.sideoverlap_lower_af_per_um * 1e-3;
                    acc.sideoverlap_ff += c_ff;
                    acc.shape_couplings.push((edge.owner, up_id, c_ff));
                }
            }
        }

        // 2d. Diagonal adjacent-layer coupling (`DIAGUNDER`) to nearest lower layer.
        if include_diagonal && li > 0 {
            let lower = li - 1;
            if stack.conductors[lower].extract_parasitics {
                if let Some(pair) = pair_table.get(&(li, lower)) {
                    if pair.diag_k_af > 0.0 {
                        let diag_halo = (halo_dbu / 2).max(1);
                        let diag_box = edge_halo_box(edge, diag_halo);
                        let dz = (cond.z_bottom_um - stack.conductors[lower].z_top_um()).max(0.05);
                        grids[lower].query(diag_box, &mut hits);
                        for &lo_id in &hits {
                            let lo = layout.shapes[lo_id as usize];
                            if lo.net == s.net || (s.excluded && lo.excluded) {
                                continue;
                            }
                            if let Some((dx, ov_lo, ov_hi)) = facing_span(edge, lo.rect, diag_halo)
                            {
                                let dx_um = dx as f64 * inv_dbu;
                                let run_um = (ov_hi - ov_lo) as f64 * inv_dbu * fringe_scale;
                                let r3d = dx_um.hypot(dz);
                                // Decay smoothly beyond 3*dz.
                                let decay = (-dx_um / (2.5 * dz)).exp();
                                let c_ff = (pair.diag_k_af / r3d) * decay * run_um * 1e-3;
                                if c_ff > 1e-6 {
                                    acc.diagonal_ff += c_ff;
                                    acc.shape_couplings.push((edge.owner, lo_id, c_ff));
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    acc
}

fn edge_halo_box(edge: BoundaryEdge, halo: i64) -> Rect {
    match edge.dir {
        EdgeDir::Left => Rect::new(edge.coord - halo, edge.lo, edge.coord, edge.hi),
        EdgeDir::Right => Rect::new(edge.coord, edge.lo, edge.coord + halo, edge.hi),
        EdgeDir::Down => Rect::new(edge.lo, edge.coord - halo, edge.hi, edge.coord),
        EdgeDir::Up => Rect::new(edge.lo, edge.coord, edge.hi, edge.coord + halo),
    }
}

fn edge_footprint_rect(edge: BoundaryEdge, pad: i64) -> Rect {
    match edge.dir {
        EdgeDir::Left | EdgeDir::Right => {
            Rect::new(edge.coord - pad, edge.lo, edge.coord + pad, edge.hi)
        }
        EdgeDir::Down | EdgeDir::Up => {
            Rect::new(edge.lo, edge.coord - pad, edge.hi, edge.coord + pad)
        }
    }
}

fn facing_span(edge: BoundaryEdge, nb: Rect, halo: i64) -> Option<(i64, i64, i64)> {
    match edge.dir {
        EdgeDir::Left => {
            let d = edge.coord - nb.ux;
            let lo = edge.lo.max(nb.ly);
            let hi = edge.hi.min(nb.uy);
            (d > 0 && d <= halo && lo < hi).then_some((d, lo, hi))
        }
        EdgeDir::Right => {
            let d = nb.lx - edge.coord;
            let lo = edge.lo.max(nb.ly);
            let hi = edge.hi.min(nb.uy);
            (d > 0 && d <= halo && lo < hi).then_some((d, lo, hi))
        }
        EdgeDir::Down => {
            let d = edge.coord - nb.uy;
            let lo = edge.lo.max(nb.lx);
            let hi = edge.hi.min(nb.ux);
            (d > 0 && d <= halo && lo < hi).then_some((d, lo, hi))
        }
        EdgeDir::Up => {
            let d = nb.ly - edge.coord;
            let lo = edge.lo.max(nb.lx);
            let hi = edge.hi.min(nb.ux);
            (d > 0 && d <= halo && lo < hi).then_some((d, lo, hi))
        }
    }
}

fn edge_midpoint_pair(edge: BoundaryEdge, dist: i64) -> ([i64; 2], [i64; 2]) {
    let mid = (edge.lo + edge.hi) / 2;
    match edge.dir {
        EdgeDir::Left => ([edge.coord, mid], [edge.coord - dist, mid]),
        EdgeDir::Right => ([edge.coord, mid], [edge.coord + dist, mid]),
        EdgeDir::Down => ([mid, edge.coord], [mid, edge.coord - dist]),
        EdgeDir::Up => ([mid, edge.coord], [mid, edge.coord + dist]),
    }
}
