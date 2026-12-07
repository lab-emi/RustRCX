//! Spatial-sweep connectivity extraction, GDS label/pin attachment, and
//! exclusion marker / net-exclusion handling.

use crate::bulk::{BulkCheckIssue, BulkCheckKind, WellTopology, center, rail};
use crate::gds_reader::{FlattenedLayout, GdsLabel, glob_match};
use crate::poly::{intersect_rects, subtract_rect_sets, union_rects};
use crate::spatial::RectIndex;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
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
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExtractedNet {
    pub id: u32,
    pub name: String,
    pub is_port: bool,
    pub is_excluded: bool,
    pub bbox: Option<Rect>,
    pub label_pins: Vec<(usize, [i64; 2], String)>,
}

impl ExtractedNet {
    /// Representative GDS coordinate for cross-probing, preferring a pin label.
    #[must_use]
    pub fn at_dbu(&self) -> Option<[i64; 2]> {
        self.label_pins.first().map(|p| p.1).or_else(|| {
            self.bbox
                .map(|b| [b.lx.midpoint(b.ux), b.ly.midpoint(b.uy)])
        })
    }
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
    pub(crate) wells: WellTopology,
    pub(crate) extended_masks: BTreeMap<GdsLayerPair, Vec<Rect>>,
    pub(crate) cap_domains: Vec<(Rect, String)>,
    pub(crate) cap_guards: Vec<Rect>,
    pub(crate) contacted: Vec<bool>,
    pub(crate) bipolar_contacts: Vec<Rect>,
    pub(crate) hvt_rects: Vec<Rect>,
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
pub(crate) struct Dsu {
    parent: Vec<u32>,
    rank: Vec<u8>,
}

impl Dsu {
    pub(crate) fn new(n: usize) -> Self {
        Self {
            parent: (0..n as u32).collect(),
            rank: vec![0; n],
        }
    }

    pub(crate) fn find(&mut self, mut x: u32) -> u32 {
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

    pub(crate) fn union(&mut self, a: u32, b: u32) {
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

    // 2. Device mask derivation: gather all device/implant/marker layers in parallel!
    let dev_layers: [&[GdsLayerPair]; 6] = [
        &stack.devices.nwell,
        &stack.devices.p_implant,
        &stack.devices.n_implant,
        &stack.devices.hv_marker,
        &stack.devices.poly_res_marker,
        &stack.devices.hvt_marker,
    ];
    let ext_keys: Vec<GdsLayerPair> = stack
        .devices
        .extended
        .masks()
        .filter(|m| flat.layers.contains_key(m))
        .collect();
    let (dev_unioned, ext_unioned) = rayon::join(
        || {
            dev_layers
                .par_iter()
                .map(|pairs| gather_gds_layers(flat, pairs))
                .collect::<Vec<_>>()
        },
        || {
            ext_keys
                .par_iter()
                .filter_map(|&m| flat.layers.get(&m).map(|rects| (m, union_rects(rects))))
                .collect::<Vec<_>>()
        },
    );
    let mut dev_it = dev_unioned.into_iter();
    let nwell_rects = dev_it.next().unwrap_or_default();
    let p_implant_rects = dev_it.next().unwrap_or_default();
    let n_implant_rects = dev_it.next().unwrap_or_default();
    let hv_marker_rects = dev_it.next().unwrap_or_default();
    let poly_res_rects = dev_it.next().unwrap_or_default();
    let hvt_rects = dev_it.next().unwrap_or_default();
    let extended_masks: BTreeMap<_, _> = ext_unioned.into_iter().collect();
    let mut cap_domains = Vec::new();
    let mut cap_guards = Vec::new();
    if let Some(active) = stack.devices.diff_layer.filter(|&active| active < n_layers) {
        let recognition_labels: Vec<_> = flat
            .labels
            .iter()
            .filter(|l| {
                stack.devices.extended.mos_caps.iter().any(|c| {
                    c.label
                        .as_ref()
                        .is_some_and(|s| s.eq_ignore_ascii_case(l.text.trim()))
                })
            })
            .collect();
        if !recognition_labels.is_empty() {
            let conductor = &stack.conductors[active];
            let regions: Vec<_> = conductor
                .gds_drawing
                .iter()
                .chain(&conductor.gds_pin)
                .filter_map(|m| flat.layers.get(m))
                .flatten()
                .copied()
                .collect();
            let index = crate::bulk::index_rects(&regions);
            let implant_index = crate::bulk::index_rects(&p_implant_rects);
            let mut near = Vec::new();
            for label in recognition_labels {
                let [x, y] = label.at;
                index.query(Rect::new(x, y, x, y), &mut near);
                if let Some(&id) = near
                    .iter()
                    .max_by_key(|&&id| regions[id as usize].area_u128())
                {
                    let body = regions[id as usize];
                    cap_domains.push((body, label.text.clone()));
                    if stack.devices.extended.mos_caps.iter().any(|rule| {
                        rule.varactor
                            && rule
                                .label
                                .as_ref()
                                .is_some_and(|s| s.eq_ignore_ascii_case(label.text.trim()))
                    }) {
                        // The P+ active fingers adjoining the labeled N-active
                        // plate are guard taps. Poly bus overlap there is not
                        // a transistor channel.
                        index.visit(body, |guard| {
                            let shape = regions[guard as usize];
                            let shared_edge = shape.lx.max(body.lx) < shape.ux.min(body.ux)
                                || shape.ly.max(body.ly) < shape.uy.min(body.uy);
                            if guard != id
                                && shared_edge
                                && crate::bulk::indexed_overlap(
                                    &implant_index,
                                    &p_implant_rects,
                                    shape,
                                )
                            {
                                cap_guards.push(shape);
                            }
                            true
                        });
                    }
                }
            }
        }
    }

    let gate_rects = match (stack.devices.diff_layer, stack.devices.poly_layer) {
        (Some(di), Some(pi)) if di < n_layers && pi < n_layers => {
            let active_poly = subtract_rect_sets(&raw_by_layer[pi], &poly_res_rects);
            let gates = intersect_rects(&raw_by_layer[di], &active_poly);
            if !gates.is_empty() {
                let accum: Vec<_> = cap_domains
                    .iter()
                    .filter_map(|(r, label)| {
                        stack
                            .devices
                            .extended
                            .mos_caps
                            .iter()
                            .any(|rule| {
                                rule.varactor
                                    && rule
                                        .label
                                        .as_ref()
                                        .is_some_and(|s| s.eq_ignore_ascii_case(label.trim()))
                            })
                            .then_some(*r)
                    })
                    .collect();
                let base_gates = if accum.is_empty() {
                    None
                } else {
                    Some(subtract_rect_sets(&gates, &accum))
                };
                raw_by_layer[di] =
                    subtract_rect_sets(&raw_by_layer[di], base_gates.as_deref().unwrap_or(&gates));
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

    let grids: Vec<RectIndex> = (0..n_layers)
        .into_par_iter()
        .map(|li| {
            RectIndex::new(
                shapes_by_layer[li]
                    .iter()
                    .map(|&id| (id, shapes[id as usize].rect)),
            )
        })
        .collect();

    // 5. Same-layer touching connectivity (collect pairs in parallel across layers & chunks).
    let mut island_dsu = Dsu::new(shapes.len());
    let mut net_dsu = Dsu::new(shapes.len());
    let same_layer_pairs: Vec<Vec<(u32, u32)>> = (0..n_layers)
        .into_par_iter()
        .map(|li| {
            let grid = &grids[li];
            let ids = &shapes_by_layer[li];
            if ids.len() >= 2048 {
                ids.par_chunks(512)
                    .flat_map_iter(|chunk| {
                        let mut local = Vec::new();
                        for &id in chunk {
                            let r = shapes[id as usize].rect;
                            grid.visit(r, |other| {
                                if other > id {
                                    local.push((id, other));
                                }
                                true
                            });
                        }
                        local
                    })
                    .collect()
            } else {
                let mut local = Vec::new();
                for &id in ids {
                    let r = shapes[id as usize].rect;
                    grid.visit(r, |other| {
                        if other > id {
                            local.push((id, other));
                        }
                        true
                    });
                }
                local
            }
        })
        .collect();
    for pairs in same_layer_pairs {
        for (a, b) in pairs {
            island_dsu.union(a, b);
            net_dsu.union(a, b);
        }
    }

    // 6. Vertical connectivity across all via/contact cut layers (parallel across via layers & cuts).
    let collect_bipolar = stack
        .devices
        .extended
        .bipolar
        .iter()
        .any(|r| r.emitter.is_some() && extended_masks.contains_key(&r.marker));
    let mut bipolar_contacts = Vec::new();
    let mut raw_vias: Vec<ViaConnection> = Vec::new();
    let mut contacted = vec![false; shapes.len()];
    let inv_dbu2 = 1.0 / (flat.dbu_per_um * flat.dbu_per_um);

    let per_via_layer: Vec<(Vec<(u32, u32)>, Vec<u32>, Vec<ViaConnection>, Vec<Rect>)> = stack
        .vias
        .par_iter()
        .enumerate()
        .map(|(vi, via_def)| {
            if via_def.upper_layer >= n_layers {
                return (Vec::new(), Vec::new(), Vec::new(), Vec::new());
            }
            let cuts = gather_gds_layers(flat, &via_def.gds_cut);
            let local_bipolar = if collect_bipolar
                && stack
                    .devices
                    .diff_layer
                    .is_some_and(|diff| via_def.lower_layers.contains(&diff))
            {
                cuts.clone()
            } else {
                Vec::new()
            };
            let process_chunk = |chunk: &[Rect]| {
                let mut unions = Vec::new();
                let mut hit_low = Vec::new();
                let mut vias_out = Vec::new();
                let mut low_hits = Vec::new();
                let mut high_hits = Vec::new();
                for &cut in chunk {
                    grids[via_def.upper_layer].query(cut, &mut high_hits);
                    high_hits.retain(|&id| shapes[id as usize].rect.overlaps(cut));
                    if high_hits.is_empty() {
                        continue;
                    }
                    let upper_id = high_hits[0];
                    for &extra in &high_hits[1..] {
                        unions.push((upper_id, extra));
                    }
                    let mut found_lower: Option<u32> = None;
                    for &lo_layer in &via_def.lower_layers {
                        if lo_layer >= n_layers {
                            continue;
                        }
                        grids[lo_layer].query(cut, &mut low_hits);
                        for &lo_id in &low_hits {
                            if shapes[lo_id as usize].rect.overlaps(cut) {
                                unions.push((lo_id, upper_id));
                                hit_low.push(lo_id);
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
                        vias_out.push(ViaConnection {
                            via_layer: vi,
                            rect: cut,
                            lower_shape: lower_id,
                            upper_shape: upper_id,
                            net: 0,
                            cut_count: count,
                        });
                    }
                }
                (unions, hit_low, vias_out)
            };
            let (unions, hit_low, vias_out) = if cuts.len() >= 1024 {
                let batches: Vec<_> = cuts.par_chunks(512).map(process_chunk).collect();
                let mut u_all = Vec::new();
                let mut h_all = Vec::new();
                let mut v_all = Vec::new();
                for (mut u, mut h, mut v) in batches {
                    u_all.append(&mut u);
                    h_all.append(&mut h);
                    v_all.append(&mut v);
                }
                (u_all, h_all, v_all)
            } else {
                process_chunk(&cuts)
            };
            (unions, hit_low, vias_out, local_bipolar)
        })
        .collect();
    for (unions, hit_low, mut vias_out, mut bip) in per_via_layer {
        for (a, b) in unions {
            net_dsu.union(a, b);
        }
        for lo_id in hit_low {
            contacted[lo_id as usize] = true;
        }
        raw_vias.append(&mut vias_out);
        bipolar_contacts.append(&mut bip);
    }

    // Resolve physical label sites before wells merge contacted islands.
    let mut label_sites = Vec::new();
    let mut root_labels = FxHashMap::<u32, Vec<&GdsLabel>>::default();
    let mut buf = Vec::new();
    for lbl in &flat.labels {
        if let Some(li) = stack.conductor_for_label(lbl.layer) {
            let pt = Rect::new(lbl.at[0], lbl.at[1], lbl.at[0], lbl.at[1]);
            grids[li].query(pt, &mut buf);
            if let Some(&sid) = buf.first() {
                label_sites.push((li, sid, lbl));
                if lbl.is_top || rail(&lbl.text).is_some() {
                    root_labels.entry(net_dsu.find(sid)).or_default().push(lbl);
                }
            }
        }
    }
    drop(grids);
    let mut wells = WellTopology::new(&nwell_rects, &extended_masks, &stack.devices, flat.bbox);
    wells.locate_orphan_bodies(&gate_rects, &p_implant_rects);
    wells.collect_taps(
        &shapes,
        &contacted,
        &gate_rects,
        &p_implant_rects,
        &n_implant_rects,
        &extended_masks,
        &stack.devices,
    );
    for (id, w) in wells.regions.iter().enumerate() {
        let mut bias: BTreeMap<&str, u32> = BTreeMap::new();
        let mut seen_roots: FxHashSet<u32> = FxHashSet::default();
        for &tap in &w.taps {
            let root = net_dsu.find(tap);
            if !seen_roots.insert(root) {
                continue;
            }
            for label in root_labels.get(&root).into_iter().flatten() {
                bias.insert(label.text.as_str(), root);
            }
        }
        let mut roots = bias.values();
        let different_roots = roots
            .next()
            .is_some_and(|first| roots.any(|root| root != first));
        let opposite_rails = bias
            .keys()
            .any(|s| rail(s) == Some(crate::bulk::Rail::Power))
            && bias
                .keys()
                .any(|s| rail(s) == Some(crate::bulk::Rail::Ground));
        if bias.len() > 1 && (different_roots || opposite_rails) {
            wells.issues.push(BulkCheckIssue {
                kind: BulkCheckKind::WellShort,
                region: id,
                nwell: w.nwell,
                at_dbu: center(shapes[w.taps[0] as usize].rect),
                device: None,
                nets: bias.keys().map(|&s| s.to_owned()).collect(),
            });
        }
    }
    for w in &wells.regions {
        if let Some((&first, rest)) = w.taps.split_first() {
            for &tap in rest {
                net_dsu.union(first, tap);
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
    for (li, sid, lbl) in label_sites {
        let nid = shapes[sid as usize].net;
        label_hits.entry(nid).or_default().push(lbl);
        nets[nid as usize]
            .label_pins
            .push((li, lbl.at, lbl.text.clone()));
    }

    // Assign deterministic unique names to nets from labels.
    // Top-level port nets are named first so an internal child-cell pin label
    // (such as a flip-flop's "CLK" behind a CTS buffer tree) can never steal
    // a top-level port name (such as "clk") and force a suffixed port mismatch.
    let mut chosen_labels: Vec<(u32, bool, bool, String)> = label_hits
        .into_iter()
        .map(|(nid, mut lbls)| {
            lbls.sort_by(|a, b| b.is_top.cmp(&a.is_top).then_with(|| a.text.cmp(&b.text)));
            let chosen = lbls[0];
            let promote_port = match port_labels {
                PortLabelMode::Top => chosen.is_top,
                PortLabelMode::Auto => chosen.is_top || !has_top_labels,
            };
            (
                nid,
                promote_port,
                chosen.is_top,
                sanitize_net_name(&chosen.text),
            )
        })
        .collect();
    chosen_labels.sort_by(|a, b| {
        b.1.cmp(&a.1)
            .then_with(|| b.2.cmp(&a.2))
            .then_with(|| a.0.cmp(&b.0))
    });
    let mut used_names: BTreeSet<String> = BTreeSet::new();
    for (nid, promote_port, _is_top, base) in chosen_labels {
        let final_name = unique_net_name(base, nid, &mut used_names);
        nets[nid as usize].name = final_name;
        nets[nid as usize].is_port = promote_port;
    }

    for net in nets.iter_mut().filter(|n| n.label_pins.is_empty()) {
        net.name = unique_net_name(std::mem::take(&mut net.name), net.id, &mut used_names);
    }

    // Preserve isolated body nodes for LVS, including a physically floating well.
    for (id, well) in wells.regions.iter_mut().enumerate() {
        well.net = if let Some(&tap) = well.taps.first() {
            shapes[tap as usize].net
        } else if well.bbox.is_some() {
            let nid = nets.len() as u32;
            let name = unique_net_name(format!("__bulk_{id}"), nid, &mut used_names);
            nets.push(ExtractedNet {
                id: nid,
                name,
                is_port: false,
                is_excluded: false,
                bbox: well.bbox,
                label_pins: Vec::new(),
            });
            nid
        } else {
            u32::MAX
        };
    }

    let mut polarities: FxHashMap<u32, bool> = FxHashMap::default();
    let mut shorted = BTreeSet::new();
    for (id, well) in wells
        .regions
        .iter()
        .enumerate()
        .filter(|(_, w)| !w.taps.is_empty())
    {
        let polarity = *polarities.entry(well.net).or_insert(well.nwell);
        if polarity != well.nwell && shorted.insert(well.net) {
            wells.issues.push(BulkCheckIssue {
                kind: BulkCheckKind::WellShort,
                region: id,
                nwell: well.nwell,
                at_dbu: center(shapes[well.taps[0] as usize].rect),
                device: None,
                nets: vec![nets[well.net as usize].name.clone()],
            });
        }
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
        wells,
        extended_masks,
        cap_domains,
        cap_guards,
        contacted,
        bipolar_contacts,
        hvt_rects,
        nwell_rects,
        p_implant_rects,
        n_implant_rects,
        hv_marker_rects,
        poly_res_rects,
        exclusions_by_layer,
    }
}

fn unique_net_name(mut name: String, id: u32, used: &mut BTreeSet<String>) -> String {
    while !used.insert(name.to_ascii_uppercase()) {
        use std::fmt::Write;
        let _ = write!(name, "__{id}");
    }
    name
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
