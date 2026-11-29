//! Spatial-sweep connectivity extraction, GDS label/pin attachment, and
//! exclusion marker / net-exclusion handling.

use crate::gds_reader::{FlattenedLayout, GdsLabel, glob_match};
use crate::poly::{intersect_rects, subtract_rect_sets, union_rects};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use rustrcx_core::geom::Rect;
use rustrcx_profile::{GdsLayerPair, ProcessStack};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// Policy for PDK / custom exclusion markers (matches and extends KPEX).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum ExclusionMode {
    /// Ignore markers and extract everything inside them.
    #[default]
    Ignore,
    /// Suppress intra-marker capacitance and resistance while keeping metal as EM shield.
    Tie,
    /// Same as `Tie`, plus promote marker boundary crossings & internal device pins to ports.
    Ports,
}

impl ExclusionMode {
    /// Parse `"ignore"`, `"tie"`, or `"ports"`.
    #[must_use]
    pub fn parse(s: &str) -> Option<Self> {
        match s.to_ascii_lowercase().as_str() {
            "ignore" => Some(Self::Ignore),
            "tie" => Some(Self::Tie),
            "ports" => Some(Self::Ports),
            _ => None,
        }
    }
}

/// Label promotion mode for top-level subcircuit ports.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum PortLabelMode {
    /// Promote top-cell labels first; fall back to hierarchical labels when top has none.
    #[default]
    Auto,
    /// Promote only labels located directly in the top cell.
    Top,
}

/// One custom exclusion marker rule (`L/D` on all layers or specific named layers).
#[derive(Clone, Debug)]
pub struct ExclusionLayerRule {
    pub gds: GdsLayerPair,
    /// Empty means all layers of the stack.
    pub layers: Vec<String>,
}

/// One canonical merged conductor rectangle assigned to a net and single-layer island.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ConductorShape {
    pub id: u32,
    pub layer: usize,
    pub rect: Rect,
    pub net: u32,
    /// Single-layer connected island index (used by the 2D FVM sheet-resistance solver).
    pub island: u32,
    /// True if this shape lies inside an active exclusion marker (`tie`/`ports`).
    pub excluded: bool,
}

/// One resolved via/contact cut cluster joining `lower_shape` and `upper_shape`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ViaConnection {
    pub via_layer: usize,
    pub rect: Rect,
    pub lower_shape: u32,
    pub upper_shape: u32,
    pub net: u32,
    /// Equivalent number of unit cuts represented by `rect` (`>= 1`).
    pub cut_count: u32,
}

/// Extracted net metadata.
#[derive(Clone, Debug)]
pub struct ExtractedNet {
    pub id: u32,
    pub name: String,
    pub is_port: bool,
    pub is_excluded: bool,
    pub bbox: Option<Rect>,
    pub label_pins: Vec<(usize, [i64; 2], String)>,
}

/// Complete connected physical database built from a [`FlattenedLayout`] and [`ProcessStack`].
#[derive(Clone, Debug)]
pub struct ConnectedLayout {
    pub top_cell: String,
    pub dbu_per_um: f64,
    /// All canonical disjoint merged shapes across all layers.
    pub shapes: Vec<ConductorShape>,
    /// Indices into `shapes` per conductor layer.
    pub shapes_by_layer: Vec<Vec<u32>>,
    /// All resolved via connections.
    pub vias: Vec<ViaConnection>,
    /// All extracted electrical nets.
    pub nets: Vec<ExtractedNet>,
    /// Raw gate intersections (`poly & diff \ poly_res`) for MOSFET recognition.
    pub gate_rects: Vec<Rect>,
    /// Raw `nwell` merged rectangles for PMOS/NMOS classification.
    pub nwell_rects: Vec<Rect>,
    /// Raw `p_implant`, `n_implant`, `hv_marker`, `poly_res_marker` merged rectangles.
    pub p_implant_rects: Vec<Rect>,
    pub n_implant_rects: Vec<Rect>,
    pub hv_marker_rects: Vec<Rect>,
    pub poly_res_rects: Vec<Rect>,
    /// Merged exclusion marker polygons per conductor layer.
    pub exclusions_by_layer: Vec<Vec<Rect>>,
}

/// Disjoint-Set Union (path compression + union by rank).
struct Dsu {
    parent: Vec<u32>,
    rank: Vec<u8>,
}

impl Dsu {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n as u32).collect(),
            rank: vec![0; n],
        }
    }

    fn find(&mut self, mut x: u32) -> u32 {
        let mut root = x;
        while self.parent[root as usize] != root {
            root = self.parent[root as usize];
        }
        while self.parent[x as usize] != root {
            let next = self.parent[x as usize];
            self.parent[x as usize] = root;
            x = next;
        }
        root
    }

    fn union(&mut self, a: u32, b: u32) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra == rb {
            return;
        }
        if self.rank[ra as usize] < self.rank[rb as usize] {
            self.parent[ra as usize] = rb;
        } else if self.rank[ra as usize] > self.rank[rb as usize] {
            self.parent[rb as usize] = ra;
        } else {
            self.parent[rb as usize] = ra;
            self.rank[ra as usize] = self.rank[ra as usize].saturating_add(1);
        }
    }
}

/// Simple uniform spatial hash grid for fast closed/strict rectangle queries.
pub(crate) struct RectGrid {
    cell: i64,
    bins: FxHashMap<(i64, i64), Vec<u32>>,
}

impl RectGrid {
    pub(crate) fn build(rects: &[(u32, Rect)], cell: i64) -> Self {
        let cell = cell.max(1);
        let mut bins: FxHashMap<(i64, i64), Vec<u32>> = FxHashMap::default();
        for &(id, r) in rects {
            let x0 = r.lx.div_euclid(cell);
            let x1 = r.ux.div_euclid(cell);
            let y0 = r.ly.div_euclid(cell);
            let y1 = r.uy.div_euclid(cell);
            // Cap pathological giant shapes (e.g., global well) to avoid bin blowup.
            if (x1 - x0 + 1).saturating_mul(y1 - y0 + 1) > 4096 {
                bins.entry((i64::MIN, i64::MIN)).or_default().push(id);
                continue;
            }
            for x in x0..=x1 {
                for y in y0..=y1 {
                    bins.entry((x, y)).or_default().push(id);
                }
            }
        }
        Self { cell, bins }
    }

    pub(crate) fn query(&self, r: Rect, out: &mut Vec<u32>) {
        out.clear();
        if let Some(oversized) = self.bins.get(&(i64::MIN, i64::MIN)) {
            out.extend_from_slice(oversized);
        }
        let x0 = r.lx.div_euclid(self.cell);
        let x1 = r.ux.div_euclid(self.cell);
        let y0 = r.ly.div_euclid(self.cell);
        let y1 = r.uy.div_euclid(self.cell);
        for x in x0..=x1 {
            for y in y0..=y1 {
                if let Some(list) = self.bins.get(&(x, y)) {
                    out.extend_from_slice(list);
                }
            }
        }
        out.sort_unstable();
        out.dedup();
    }
}

fn gather_gds_layers(flat: &FlattenedLayout, pairs: &[GdsLayerPair]) -> Vec<Rect> {
    let mut raw = Vec::new();
    for lp in pairs {
        if let Some(rects) = flat.layers.get(lp) {
            raw.extend_from_slice(rects);
        }
    }
    union_rects(&raw)
}

/// Extract canonical disjoint shapes, electrical nets, vias, labels, and exclusions
/// from a [`FlattenedLayout`] under [`ProcessStack`].
#[must_use]
pub fn extract_connectivity(
    flat: &FlattenedLayout,
    stack: &ProcessStack,
    port_labels: PortLabelMode,
    exclusion_mode: ExclusionMode,
    custom_exclusions: &[ExclusionLayerRule],
    exclude_net_patterns: &[String],
) -> ConnectedLayout {
    let n_layers = stack.conductors.len();

    // 1. Gather raw drawing shapes per conductor layer and canonical-union in parallel.
    let mut raw_by_layer: Vec<Vec<Rect>> = (0..n_layers)
        .into_par_iter()
        .map(|li| {
            let c = &stack.conductors[li];
            let mut raw = Vec::new();
            for lp in &c.gds_drawing {
                if let Some(rs) = flat.layers.get(lp) {
                    raw.extend_from_slice(rs);
                }
            }
            // Include pin shapes as conductor metal when drawn separately.
            for lp in &c.gds_pin {
                if let Some(rs) = flat.layers.get(lp) {
                    raw.extend_from_slice(rs);
                }
            }
            union_rects(&raw)
        })
        .collect();

    // 2. Device mask derivation: split diffusion by poly gate so MOSFET S and D stay separate nets!
    let nwell_rects = gather_gds_layers(flat, &stack.devices.nwell);
    let p_implant_rects = gather_gds_layers(flat, &stack.devices.p_implant);
    let n_implant_rects = gather_gds_layers(flat, &stack.devices.n_implant);
    let hv_marker_rects = gather_gds_layers(flat, &stack.devices.hv_marker);
    let poly_res_rects = gather_gds_layers(flat, &stack.devices.poly_res_marker);

    let gate_rects = match (stack.devices.diff_layer, stack.devices.poly_layer) {
        (Some(di), Some(pi)) if di < n_layers && pi < n_layers => {
            let active_poly = subtract_rect_sets(&raw_by_layer[pi], &poly_res_rects);
            let gates = intersect_rects(&raw_by_layer[di], &active_poly);
            if !gates.is_empty() {
                raw_by_layer[di] = subtract_rect_sets(&raw_by_layer[di], &gates);
            }
            // Also split poly resistor body out of conducting poly so terminals stay distinct.
            if !poly_res_rects.is_empty() {
                raw_by_layer[pi] = subtract_rect_sets(&raw_by_layer[pi], &poly_res_rects);
            }
            gates
        }
        _ => Vec::new(),
    };

    // 3. Gather exclusion markers per layer.
    let mut exclusions_by_layer: Vec<Vec<Rect>> = vec![Vec::new(); n_layers];
    if exclusion_mode != ExclusionMode::Ignore {
        if custom_exclusions.is_empty() {
            let global = gather_gds_layers(flat, &stack.devices.global_norcx);
            for (li, c) in stack.conductors.iter().enumerate() {
                let mut combined = global.clone();
                if !c.gds_noqrc.is_empty() {
                    combined.extend(gather_gds_layers(flat, &c.gds_noqrc));
                }
                exclusions_by_layer[li] = union_rects(&combined);
            }
        } else {
            for rule in custom_exclusions {
                let rects = gather_gds_layers(flat, &[rule.gds]);
                for (li, c) in stack.conductors.iter().enumerate() {
                    if rule.layers.is_empty()
                        || rule
                            .layers
                            .iter()
                            .any(|name| name.eq_ignore_ascii_case(&c.name))
                    {
                        exclusions_by_layer[li].extend_from_slice(&rects);
                    }
                }
            }
            for list in &mut exclusions_by_layer {
                *list = union_rects(list);
            }
        }
    }

    // 4. Assign flat shape IDs and build per-layer spatial grids.
    let mut shapes: Vec<ConductorShape> = Vec::new();
    let mut shapes_by_layer: Vec<Vec<u32>> = vec![Vec::new(); n_layers];
    for (li, rects) in raw_by_layer.iter().enumerate() {
        let excl = &exclusions_by_layer[li];
        for &r in rects {
            let id = shapes.len() as u32;
            let excluded = !excl.is_empty() && excl.iter().any(|e| e.overlaps(r));
            shapes.push(ConductorShape {
                id,
                layer: li,
                rect: r,
                net: id,
                island: id,
                excluded,
            });
            shapes_by_layer[li].push(id);
        }
    }

    let grid_cell = (flat.dbu_per_um * 4.0).round().max(100.0) as i64;
    let grids: Vec<RectGrid> = (0..n_layers)
        .into_par_iter()
        .map(|li| {
            let pairs: Vec<(u32, Rect)> = shapes_by_layer[li]
                .iter()
                .map(|&id| (id, shapes[id as usize].rect))
                .collect();
            RectGrid::build(&pairs, grid_cell)
        })
        .collect();

    // 5. Same-layer touching connectivity (builds both single-layer islands and net DSU).
    let mut island_dsu = Dsu::new(shapes.len());
    let mut net_dsu = Dsu::new(shapes.len());
    let mut buf = Vec::new();
    for li in 0..n_layers {
        let grid = &grids[li];
        for &id in &shapes_by_layer[li] {
            let r = shapes[id as usize].rect;
            grid.query(r, &mut buf);
            for &other in &buf {
                if other <= id {
                    continue;
                }
                if r.touches(shapes[other as usize].rect) {
                    island_dsu.union(id, other);
                    net_dsu.union(id, other);
                }
            }
        }
    }

    // 6. Vertical connectivity across all via/contact cut layers.
    let mut raw_vias: Vec<ViaConnection> = Vec::new();
    let mut low_hits = Vec::new();
    let mut high_hits = Vec::new();
    let inv_dbu2 = 1.0 / (flat.dbu_per_um * flat.dbu_per_um);

    for (vi, via_def) in stack.vias.iter().enumerate() {
        if via_def.upper_layer >= n_layers {
            continue;
        }
        let cuts = gather_gds_layers(flat, &via_def.gds_cut);
        for cut in cuts {
            grids[via_def.upper_layer].query(cut, &mut high_hits);
            high_hits.retain(|&id| shapes[id as usize].rect.overlaps(cut));
            if high_hits.is_empty() {
                continue;
            }
            let upper_id = high_hits[0];
            for &extra in &high_hits[1..] {
                net_dsu.union(upper_id, extra);
            }

            let mut found_lower: Option<u32> = None;
            for &lo_layer in &via_def.lower_layers {
                if lo_layer >= n_layers {
                    continue;
                }
                grids[lo_layer].query(cut, &mut low_hits);
                for &lo_id in &low_hits {
                    if shapes[lo_id as usize].rect.overlaps(cut) {
                        net_dsu.union(lo_id, upper_id);
                        if found_lower.is_none() {
                            found_lower = Some(lo_id);
                        }
                    }
                }
            }
            if let Some(lower_id) = found_lower {
                let area_um2 = cut.area_u128() as f64 * inv_dbu2;
                let count = if via_def.cut_area_um2 > 0.0 {
                    (area_um2 / via_def.cut_area_um2).round().max(1.0) as u32
                } else {
                    1
                };
                raw_vias.push(ViaConnection {
                    via_layer: vi,
                    rect: cut,
                    lower_shape: lower_id,
                    upper_shape: upper_id,
                    net: 0,
                    cut_count: count,
                });
            }
        }
    }

    // 7. Compact net IDs and island IDs deterministically.
    let mut island_map: FxHashMap<u32, u32> = FxHashMap::default();
    let mut net_map: FxHashMap<u32, u32> = FxHashMap::default();
    let mut next_island = 0u32;
    let mut next_net = 0u32;

    for s in &mut shapes {
        let ir = island_dsu.find(s.id);
        let iid = *island_map.entry(ir).or_insert_with(|| {
            let v = next_island;
            next_island += 1;
            v
        });
        s.island = iid;

        let nr = net_dsu.find(s.id);
        let nid = *net_map.entry(nr).or_insert_with(|| {
            let v = next_net;
            next_net += 1;
            v
        });
        s.net = nid;
    }

    for v in &mut raw_vias {
        v.net = shapes[v.upper_shape as usize].net;
    }

    // 8. Build net table and attach GDS TEXT labels.
    let mut nets: Vec<ExtractedNet> = (0..next_net)
        .map(|id| ExtractedNet {
            id,
            name: format!("n{id}"),
            is_port: false,
            is_excluded: false,
            bbox: None,
            label_pins: Vec::new(),
        })
        .collect();

    for s in &shapes {
        let net = &mut nets[s.net as usize];
        net.bbox = Some(net.bbox.map_or(s.rect, |b| b.union(s.rect)));
    }

    // Map labels to nets using spatial lookup on matching conductor layer.
    let has_top_labels = flat.labels.iter().any(|l| l.is_top);
    let mut label_hits: BTreeMap<u32, Vec<&GdsLabel>> = BTreeMap::new();
    for lbl in &flat.labels {
        let Some(li) = stack.conductor_for_label(lbl.layer) else {
            continue;
        };
        let pt_rect = Rect::new(lbl.at[0], lbl.at[1], lbl.at[0], lbl.at[1]);
        grids[li].query(pt_rect, &mut buf);
        for &sid in &buf {
            if shapes[sid as usize].rect.contains_point(lbl.at) {
                let nid = shapes[sid as usize].net;
                label_hits.entry(nid).or_default().push(lbl);
                nets[nid as usize]
                    .label_pins
                    .push((li, lbl.at, lbl.text.clone()));
                break;
            }
        }
    }

    // Assign deterministic unique names to nets from labels (top labels win).
    let mut used_names: BTreeSet<String> = BTreeSet::new();
    for (nid, mut lbls) in label_hits {
        lbls.sort_by(|a, b| b.is_top.cmp(&a.is_top).then_with(|| a.text.cmp(&b.text)));
        let chosen = lbls[0];
        let promote_port = match port_labels {
            PortLabelMode::Top => chosen.is_top,
            PortLabelMode::Auto => chosen.is_top || !has_top_labels,
        };
        let base = sanitize_net_name(&chosen.text);
        let final_name = if used_names.insert(base.clone()) {
            base
        } else {
            let unique = format!("{base}__{nid}");
            used_names.insert(unique.clone());
            unique
        };
        nets[nid as usize].name = final_name;
        nets[nid as usize].is_port = promote_port;
    }

    // Promote marker boundary cuts to ports in `ExclusionMode::Ports`.
    if exclusion_mode == ExclusionMode::Ports {
        let mut excl_nets: BTreeSet<u32> = BTreeSet::new();
        let mut non_excl_nets: BTreeSet<u32> = BTreeSet::new();
        for s in &shapes {
            if s.excluded {
                excl_nets.insert(s.net);
            } else {
                non_excl_nets.insert(s.net);
            }
        }
        for nid in excl_nets.intersection(&non_excl_nets) {
            nets[*nid as usize].is_port = true;
        }
    }

    // Apply `--exclude-net` patterns.
    for net in &mut nets {
        if exclude_net_patterns
            .iter()
            .any(|pat| glob_match(pat, &net.name))
        {
            net.is_excluded = true;
        }
    }

    ConnectedLayout {
        top_cell: flat.top_cell.clone(),
        dbu_per_um: flat.dbu_per_um,
        shapes,
        shapes_by_layer,
        vias: raw_vias,
        nets,
        gate_rects,
        nwell_rects,
        p_implant_rects,
        n_implant_rects,
        hv_marker_rects,
        poly_res_rects,
        exclusions_by_layer,
    }
}

/// Sanitize a GDS label string into a SPICE/SPEF-safe identifier.
#[must_use]
pub fn sanitize_net_name(raw: &str) -> String {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return "unnamed".into();
    }
    trimmed
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || matches!(c, '_' | '[' | ']' | '<' | '>' | '/' | '$') {
                c
            } else {
                '_'
            }
        })
        .collect()
}
