//! Bottom-up cell extraction and electrical stitching across GDS placements.
//!
//! Conductor masks are overlaid in design coordinates before net assignment.
//! This resolves unlabeled overlaps, vias and shared diffusion even deep inside
//! a child. A cached channel is usable only when the stitched geometry still
//! has the same gate and diffusion edges. Changed and newly crossed channels
//! are extracted at the common scope of the interacting geometry.

use crate::connectivity::{extract_connectivity, sanitize_net_name};
use crate::devices::{MosSeed, extract_devices, extract_with_mos_cache};
use crate::gds_reader::{
    FlattenedLayout, GdsCell, GdsLibrary, GdsRef, Transform, read_gds_file_bounded,
};
use crate::pipeline::{GdsExtractConfig, GdsExtractionResult, finish_extraction};
use crate::spatial::RectIndex;
use crate::{GdsError, Result};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use rustrcx_core::geom::Rect;
use rustrcx_formats::spice::{ExtractionMode, SpiceDevice, SpiceSubckt, write_spice_subckt};
use rustrcx_profile::{GdsLayerPair, ProcessStack};
use serde::Serialize;
use std::collections::BTreeMap;
use std::io::{self, Write};
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Admission limits for a reachable GDS hierarchy. Shape and label counts
/// include array repetitions. Memory admission uses a conservative estimate
/// of raw geometry, connectivity and netlist storage.
#[derive(Clone, Debug)]
pub struct ResourceLimits {
    pub max_cells: usize,
    pub max_input_bytes: usize,
    pub max_depth: usize,
    pub max_instances: usize,
    pub max_shapes: usize,
    pub max_labels: usize,
    pub max_geometry_work: usize,
    pub memory_mib: u64,
}

impl Default for ResourceLimits {
    fn default() -> Self {
        Self {
            max_cells: 8192,
            max_input_bytes: 256 << 20,
            max_depth: 128,
            max_instances: 4_000_000,
            max_shapes: 16_000_000,
            max_labels: 2_000_000,
            max_geometry_work: 64_000_000,
            memory_mib: 4096,
        }
    }
}

/// Hierarchical extraction options. Device-only extraction is the default.
/// Selecting a parasitic mode solves the assembled layout, including capacitance
/// and electrical interaction between different instances.
#[derive(Clone, Debug)]
pub struct HierarchicalConfig {
    pub extraction: GdsExtractConfig,
    pub limits: ResourceLimits,
    /// Additional margin around each placement's physical extent when finding
    /// the scope of changed device geometry, in GDS DBU.
    pub interaction_halo_dbu: i64,
}

impl Default for HierarchicalConfig {
    fn default() -> Self {
        Self {
            extraction: GdsExtractConfig {
                mode: ExtractionMode::Devices,
                ..GdsExtractConfig::default()
            },
            limits: ResourceLimits::default(),
            interaction_halo_dbu: 1,
        }
    }
}

/// One canonical electrical implementation of a master. Each distinct
/// boundary topology gets its own subcircuit when required by stitching.
#[derive(Clone, Debug)]
pub struct CellTemplate {
    pub master: String,
    pub bounds: Option<Rect>,
    pub interaction_bounds: Option<Rect>,
    pub subckt: SpiceSubckt,
}

/// Counts describing how much of the source hierarchy could be reused.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize)]
pub struct HierarchyStats {
    pub masters: usize,
    pub placements: usize,
    pub templates: usize,
    pub cached_channels: usize,
    pub promoted_channels: usize,
}

/// Hierarchical SPICE and the same stitched, coordinate-bearing physical
/// devices and nets used by the flat entry point.
#[derive(Clone, Debug)]
pub struct HierarchicalExtractionResult {
    /// Templates in dependency order, ending with the top-level subcircuit.
    pub templates: Vec<CellTemplate>,
    pub flattened: GdsExtractionResult,
    pub stats: HierarchyStats,
}

impl HierarchicalExtractionResult {
    #[must_use]
    pub fn flattened_device_count(&self) -> usize {
        self.flattened.devices.devices.len()
    }

    #[must_use]
    pub fn flattened_net_count(&self) -> usize {
        self.flattened.layout.nets.len()
    }

    /// Give the top-level subcircuit strict external ports, by the rules of
    /// [`GdsExtractionResult::to_spice_subckt_strict`].
    ///
    /// # Errors
    /// Returns [`GdsError::Invalid`] if the layout has no labeled port, lacks an expected one, or
    /// the expected list is empty or repeats a name.
    pub fn require_ports(&mut self, expected_ports: Option<&[String]>) -> Result<()> {
        let ports = self.flattened.strict_ports(expected_ports)?;
        if let Some(top) = self.templates.last_mut() {
            ports.apply(&mut top.subckt);
        }
        Ok(())
    }

    /// Write master subcircuits and their port bindings in dependency order.
    pub fn write_spice(&self, mut out: impl Write) -> io::Result<()> {
        for template in &self.templates {
            write_spice_subckt(&template.subckt, &mut out)?;
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Default)]
struct Size {
    instances: usize,
    shapes: usize,
    labels: usize,
}

impl Size {
    fn add(&mut self, other: Self, repeats: usize, limits: &ResourceLimits) -> Result<()> {
        self.instances = self
            .instances
            .saturating_add(other.instances.saturating_mul(repeats));
        self.shapes = self
            .shapes
            .saturating_add(other.shapes.saturating_mul(repeats));
        self.labels = self
            .labels
            .saturating_add(other.labels.saturating_mul(repeats));
        if self.instances > limits.max_instances
            || self.shapes > limits.max_shapes
            || self.labels > limits.max_labels
        {
            return Err(GdsError::Budget(
                "expanded GDS hierarchy exceeds its placement, shape or label limit".into(),
            ));
        }
        let bytes = (self.shapes as u64)
            .saturating_mul(384)
            .saturating_add((self.instances as u64).saturating_mul(192))
            .saturating_add((self.labels as u64).saturating_mul(384));
        if bytes > limits.memory_mib.saturating_mul(1 << 20) {
            return Err(GdsError::Budget(
                "estimated hierarchical extraction memory".into(),
            ));
        }
        Ok(())
    }
}

struct Master<'a> {
    cell: &'a GdsCell,
    bounds: Option<Rect>,
    size: Size,
    depth: usize,
    children: Vec<usize>,
    channels: Vec<(Rect, MosSeed)>,
}

#[derive(Clone, Copy)]
struct Placement {
    master: usize,
    transform: Transform,
    parent: usize,
    end: usize,
}

struct Hierarchy<'a> {
    masters: Vec<Master<'a>>,
    placements: Vec<Placement>,
    dbu: f64,
}

impl<'a> Hierarchy<'a> {
    fn new(library: &'a GdsLibrary, config: &HierarchicalConfig) -> Result<Self> {
        let limits = &config.limits;
        if !library.dbu_per_um.is_finite()
            || !(1.0..=1.0e9).contains(&library.dbu_per_um)
            || !(1..=128).contains(&limits.max_depth)
            || !(0..=MAX_COORD).contains(&config.interaction_halo_dbu)
            || limits.max_instances > 8_000_000
            || limits.max_shapes > 32_000_000
            || limits.max_cells > 65_536
            || limits.max_labels > 8_000_000
        {
            return Err(GdsError::Invalid(
                "invalid hierarchical DBU scale or resource limit".into(),
            ));
        }
        if !config.extraction.cut_rules.is_empty() {
            return Err(GdsError::Invalid(
                "hierarchical extraction requires the geometry of every referenced cell".into(),
            ));
        }
        let detected;
        let top = if let Some(top) = &config.extraction.cell {
            top
        } else {
            detected = library.top_cells();
            detected
                .first()
                .or_else(|| library.cells.keys().next())
                .ok_or_else(|| GdsError::Invalid("GDS library contains no cells".into()))?
        };
        let mut masters = Vec::new();
        let root = visit_master(
            library,
            top,
            limits,
            &mut FxHashMap::default(),
            &mut masters,
            1,
        )?;
        let mut out = Self {
            placements: Vec::with_capacity(masters[root].size.instances),
            masters,
            dbu: library.dbu_per_um,
        };
        out.place(root, 0, Transform::IDENTITY)?;
        Ok(out)
    }

    fn place(&mut self, master: usize, parent: usize, transform: Transform) -> Result<()> {
        let i = self.placements.len();
        self.placements.push(Placement {
            master,
            transform,
            parent,
            end: 0,
        });
        for r in 0..self.masters[master].children.len() {
            let m = &self.masters[master];
            let child = m.children[r];
            let reference = &m.cell.refs[r];
            let (cols, rows, _, _) = array(reference);
            for row in 0..rows {
                for col in 0..cols {
                    let t = transform.compose(placement_transform(reference, col, row)?);
                    check_point([t.tx, t.ty])?;
                    self.place(child, i, t)?;
                }
            }
        }
        self.placements[i].end = self.placements.len();
        Ok(())
    }

    fn overlay_masks(&self) -> FlattenedLayout {
        let root = &self.masters[self.placements[0].master];
        let mut counts = BTreeMap::<GdsLayerPair, usize>::new();
        for p in &self.placements {
            for (&layer, rects) in &self.masters[p.master].cell.shapes {
                *counts.entry(layer).or_default() += rects.len();
            }
        }
        let mut flat = FlattenedLayout {
            top_cell: root.cell.name.clone(),
            dbu_per_um: self.dbu,
            layers: counts
                .into_iter()
                .map(|(layer, n)| (layer, Vec::with_capacity(n)))
                .collect(),
            labels: Vec::with_capacity(root.size.labels),
            cut_instances: Vec::new(),
            bbox: root.bounds,
            raw_shape_count: root.size.shapes,
        };
        for (i, p) in self.placements.iter().enumerate() {
            let cell = self.masters[p.master].cell;
            for (layer, rects) in &cell.shapes {
                flat.layers
                    .get_mut(layer)
                    .unwrap()
                    .extend(rects.iter().map(|&r| p.transform.apply_rect(r)));
            }
            flat.labels.extend(cell.labels.iter().map(|label| {
                let mut label = label.clone();
                label.at = p.transform.apply_point(label.at);
                label.is_top = i == 0;
                label
            }));
        }
        flat
    }

    fn recognize_masters(&mut self, stack: &ProcessStack) {
        use rayon::prelude::*;
        self.masters.par_iter_mut().for_each(|master| {
            let cell = master.cell;
            let flat = FlattenedLayout {
                top_cell: cell.name.clone(),
                dbu_per_um: self.dbu,
                layers: cell.shapes.clone(),
                labels: cell.labels.clone(),
                cut_instances: Vec::new(),
                bbox: master.bounds,
                raw_shape_count: cell.shapes.values().map(Vec::len).sum(),
            };
            let layout = extract_connectivity(
                &flat,
                stack,
                Default::default(),
                Default::default(),
                &[],
                &[],
            );
            let devices = extract_devices(&layout, stack);
            for terms in devices.terminals.windows(3).filter(|t| {
                t[0].pin_idx == 0
                    && t[1].pin_idx == 1
                    && t[2].pin_idx == 2
                    && t[0].device_idx == t[2].device_idx
            }) {
                let Some(SpiceDevice::Mosfet { w_um, l_um, .. }) =
                    devices.devices.get(terms[0].device_idx)
                else {
                    continue;
                };
                let sides = [
                    layout.shapes[terms[0].shape_id as usize].rect,
                    layout.shapes[terms[2].shape_id as usize].rect,
                ];
                master.channels.push((
                    terms[1].rect,
                    MosSeed {
                        sides,
                        w_um: *w_um,
                        l_um: *l_um,
                    },
                ));
            }
        });
    }

    fn lca(&self, mut a: usize, mut b: usize) -> usize {
        while a != b {
            if a > b {
                a = self.placements[a].parent;
            } else {
                b = self.placements[b].parent;
            }
        }
        a
    }
}

// Keep ample headroom for checked placement arithmetic, edge strips and halo
// growth. All coordinates representable in an ordinary GDS stream fit here.
const MAX_COORD: i64 = 1 << 50;

fn check_point(p: [i64; 2]) -> Result<()> {
    if p.iter().all(|v| (-MAX_COORD..=MAX_COORD).contains(v)) {
        Ok(())
    } else {
        Err(GdsError::Invalid(
            "hierarchical coordinate outside supported DBU range".into(),
        ))
    }
}

fn check_rect(r: Rect) -> Result<()> {
    check_point([r.lx, r.ly])?;
    check_point([r.ux, r.uy])?;
    if !r.valid() {
        return Err(GdsError::Invalid("invalid hierarchical rectangle".into()));
    }
    Ok(())
}

fn array(r: &GdsRef) -> (u32, u32, [i64; 2], [i64; 2]) {
    r.array.unwrap_or((1, 1, [0; 2], [0; 2]))
}

fn placement_transform(r: &GdsRef, col: u32, row: u32) -> Result<Transform> {
    let (_, _, dx, dy) = array(r);
    let coord = |axis| {
        let value = i128::from(r.origin[axis])
            + i128::from(col) * i128::from(dx[axis])
            + i128::from(row) * i128::from(dy[axis]);
        i64::try_from(value).map_err(|_| GdsError::Invalid("GDS array coordinate overflow".into()))
    };
    let origin = [coord(0)?, coord(1)?];
    check_point(origin)?;
    Ok(Transform::from_gds(r.reflect_x, r.angle_deg, origin))
}

fn extend_bounds(bounds: &mut Option<Rect>, rect: Rect) {
    *bounds = Some(bounds.map_or(rect, |b| b.union(rect)));
}

fn visit_master<'a>(
    lib: &'a GdsLibrary,
    name: &str,
    limits: &ResourceLimits,
    state: &mut FxHashMap<&'a str, Option<usize>>,
    masters: &mut Vec<Master<'a>>,
    depth: usize,
) -> Result<usize> {
    if depth > limits.max_depth {
        return Err(GdsError::Budget("GDS hierarchy depth".into()));
    }
    let (key, cell) = lib
        .cells
        .get_key_value(name)
        .ok_or_else(|| GdsError::CellNotFound(name.into()))?;
    if let Some(value) = state.get(key.as_str()) {
        return value.ok_or_else(|| GdsError::HierarchyCycle(name.into()));
    }
    if state.len() >= limits.max_cells {
        return Err(GdsError::Budget("GDS master count".into()));
    }
    state.insert(key, None);
    let own = Size {
        instances: 1,
        shapes: cell.shapes.values().map(Vec::len).sum(),
        labels: cell.labels.len(),
    };
    let mut m = Master {
        cell,
        size: Size::default(),
        depth: 1,
        bounds: None,
        children: Vec::new(),
        channels: Vec::new(),
    };
    m.size.add(own, 1, limits)?;
    for &rect in cell.shapes.values().flatten() {
        check_rect(rect)?;
        extend_bounds(&mut m.bounds, rect);
    }
    for label in &cell.labels {
        check_point(label.at)?;
        if label.text.len() > u16::MAX as usize {
            return Err(GdsError::Budget("GDS label size".into()));
        }
    }
    for r in &cell.refs {
        let (cols, rows, _, _) = array(r);
        if !(r.angle_deg.is_finite() && (r.angle_deg.rem_euclid(90.0) == 0.0))
            || cols == 0
            || rows == 0
        {
            return Err(GdsError::Invalid(
                "unsupported GDS reference transform".into(),
            ));
        }
        let child = visit_master(lib, &r.cell_name, limits, state, masters, depth + 1)?;
        let c = &masters[child];
        m.depth = m.depth.max(c.depth + 1);
        if m.depth > limits.max_depth {
            return Err(GdsError::Budget("GDS hierarchy depth".into()));
        }
        m.size.add(
            c.size,
            (cols as usize).saturating_mul(rows as usize),
            limits,
        )?;
        for (col, row) in [(0, 0), (cols - 1, 0), (0, rows - 1), (cols - 1, rows - 1)] {
            let t = placement_transform(r, col, row)?;
            if let Some(bounds) = c.bounds {
                let world = t.apply_rect(bounds);
                check_rect(world)?;
                extend_bounds(&mut m.bounds, world);
            }
        }
        m.children.push(child);
    }
    let idx = masters.len();
    masters.push(m);
    state.insert(key, Some(idx));
    Ok(idx)
}

#[derive(Clone, Copy)]
struct Origin {
    placement: usize,
    slot: usize,
}

fn grow(rect: Rect, halo: i64) -> Rect {
    Rect::new(
        rect.lx - halo,
        rect.ly - halo,
        rect.ux + halo,
        rect.uy + halo,
    )
}

fn channel_cache(h: &Hierarchy<'_>) -> (FxHashMap<Rect, MosSeed>, FxHashMap<Rect, Origin>) {
    let mut seeds = FxHashMap::default();
    let mut origins = FxHashMap::default();
    let mut ambiguous = FxHashSet::default();
    for (i, p) in h.placements.iter().enumerate() {
        let transform = p.transform;
        for (slot, &(gate, mut seed)) in h.masters[p.master].channels.iter().enumerate() {
            let world = transform.apply_rect(gate);
            seed.sides = seed.sides.map(|r| transform.apply_rect(r));
            if seeds.insert(world, seed).is_some() {
                ambiguous.insert(world);
            }
            origins.insert(world, Origin { placement: i, slot });
        }
    }
    for key in ambiguous {
        seeds.remove(&key);
        origins.remove(&key);
    }
    (seeds, origins)
}

/// Index only the masks that can define a device at another placement. The
/// broad phase uses master extents and the halo; the narrow phase requires
/// actual mask contact with the device body.
fn promoted_scope(
    h: &Hierarchy<'_>,
    masks: &FxHashSet<GdsLayerPair>,
    body: Rect,
    bbox: &RectIndex,
) -> usize {
    let mut owner = None;
    bbox.visit(body, |i| {
        let i = i as usize;
        let place = h.placements[i];
        let cell = h.masters[place.master].cell;
        let hit = cell.shapes.iter().any(|(layer, rects)| {
            masks.contains(layer)
                && rects
                    .iter()
                    .any(|&r| place.transform.apply_rect(r).overlaps(body))
        });
        if hit {
            owner = Some(owner.map_or(i, |o| h.lca(o, i)));
        }
        owner != Some(0)
    });
    owner.unwrap_or(0)
}

fn admit_geometry(flat: &FlattenedLayout, stack: &ProcessStack, limit: usize) -> Result<()> {
    // Bound dense overlaps before the boolean engine allocates intersection
    // rectangles, evaluating mask self-checks and diff/poly cross-checks in parallel.
    let work = AtomicUsize::new(0);
    let exceeded = || GdsError::Budget("hierarchical mask interaction work".into());
    let count = |rects: &[Rect], queries: &[Rect], same: bool| -> Result<()> {
        if work.load(Ordering::Relaxed) > limit || rects.is_empty() || queries.is_empty() {
            return if work.load(Ordering::Relaxed) > limit {
                Err(exceeded())
            } else {
                Ok(())
            };
        }
        let index = crate::bulk::index_rects(rects);
        if queries.len() >= 1024 {
            queries
                .par_chunks(512)
                .enumerate()
                .try_for_each(|(ci, chunk)| {
                    if work.load(Ordering::Relaxed) > limit {
                        return Err(exceeded());
                    }
                    let base = ci * 512;
                    let mut local = 0usize;
                    let mut aborted = false;
                    for (offset, &rect) in chunk.iter().enumerate() {
                        let i = base + offset;
                        index.visit(rect, |j| {
                            if !same || j as usize >= i {
                                local += 1;
                                if local > limit {
                                    aborted = true;
                                    return false;
                                }
                            }
                            true
                        });
                        if aborted {
                            return Err(exceeded());
                        }
                    }
                    if work.fetch_add(local, Ordering::Relaxed) + local > limit {
                        return Err(exceeded());
                    }
                    Ok(())
                })?;
        } else {
            let mut local = 0usize;
            for (i, &rect) in queries.iter().enumerate() {
                index.visit(rect, |j| {
                    if !same || j as usize >= i {
                        local += 1;
                    }
                    local <= limit
                });
                if local > limit {
                    return Err(exceeded());
                }
            }
            if work.fetch_add(local, Ordering::Relaxed) + local > limit {
                return Err(exceeded());
            }
        }
        Ok(())
    };
    let masks: Vec<&Vec<Rect>> = flat.layers.values().collect();
    masks
        .par_iter()
        .try_for_each(|mask| count(mask, mask, true))?;
    let conductors = |i: usize| {
        let conductor = &stack.conductors[i];
        conductor
            .gds_drawing
            .iter()
            .chain(&conductor.gds_pin)
            .filter_map(|m| flat.layers.get(m))
    };
    if let (Some(a), Some(p)) = (stack.devices.diff_layer, stack.devices.poly_layer) {
        let pairs: Vec<(&Vec<Rect>, &Vec<Rect>)> = conductors(a)
            .flat_map(|active| conductors(p).map(move |poly| (active, poly)))
            .collect();
        pairs
            .par_iter()
            .try_for_each(|&(active, poly)| count(active, poly, false))?;
    }
    Ok(())
}

fn validate_stack(stack: &ProcessStack, cfg: &GdsExtractConfig) -> Result<()> {
    let n = stack.conductors.len();
    let rules = &stack.devices;
    if n > 128
        || [rules.diff_layer, rules.poly_layer, rules.tap_layer]
            .into_iter()
            .flatten()
            .any(|i| i >= n)
        || rules
            .mim_cap
            .as_ref()
            .is_some_and(|(t, b, _, _)| *t >= n || *b >= n)
        || stack
            .vias
            .iter()
            .any(|v| v.upper_layer >= n || v.lower_layers.iter().any(|&i| i >= n))
        || stack.pairs.iter().any(|p| p.lower >= n || p.upper >= n)
        || !cfg.min_coupling_ff.is_finite()
        || cfg.min_coupling_ff < 0.0
    {
        return Err(GdsError::Invalid(
            "invalid hierarchical extraction process stack or configuration".into(),
        ));
    }
    Ok(())
}

/// Extract each reachable GDS master, stitch the placed geometry and build
/// canonical hierarchical SPICE from the resulting electrical graph.
///
/// # Errors
/// Returns a coded error for malformed placement geometry, missing cells,
/// cycles, resource limits or invalid extraction options.
pub fn extract_gds_hierarchical(
    library: &GdsLibrary,
    stack: &ProcessStack,
    config: &HierarchicalConfig,
) -> Result<HierarchicalExtractionResult> {
    let cfg = &config.extraction;
    validate_stack(stack, cfg)?;
    let mut h = Hierarchy::new(library, config)?;
    let flat = h.overlay_masks();
    admit_geometry(&flat, stack, config.limits.max_geometry_work)?;
    let layout = extract_connectivity(
        &flat,
        stack,
        cfg.port_labels,
        cfg.exclusion_mode,
        &cfg.custom_exclusions,
        &cfg.exclude_nets,
    );
    drop(flat);
    h.recognize_masters(stack);
    let (seeds, mut origins) = channel_cache(&h);
    let mut stats = HierarchyStats {
        masters: h.masters.len(),
        placements: h.placements.len(),
        ..HierarchyStats::default()
    };
    let devices = extract_with_mos_cache(&layout, stack, &seeds, &mut |gate, reused| {
        if reused {
            stats.cached_channels += 1;
        } else {
            origins.remove(&gate);
        }
    });
    drop(seeds);
    let halo = config.interaction_halo_dbu;
    let bbox = RectIndex::new(h.placements.iter().enumerate().filter_map(|(i, p)| {
        h.masters[p.master]
            .bounds
            .map(|r| (i as u32, grow(p.transform.apply_rect(r), halo)))
    }));
    let rules = &stack.devices;
    let active_masks: FxHashSet<_> = [rules.diff_layer, rules.poly_layer]
        .into_iter()
        .flatten()
        .flat_map(|i| {
            stack.conductors[i]
                .gds_drawing
                .iter()
                .chain(&stack.conductors[i].gds_pin)
                .copied()
        })
        .collect();
    let mut other_masks = active_masks.clone();
    other_masks.extend(rules.extended.masks());
    if let Some((top, bottom, _, _)) = &rules.mim_cap {
        for &layer in [top, bottom] {
            other_masks.extend(
                stack.conductors[layer]
                    .gds_drawing
                    .iter()
                    .chain(&stack.conductors[layer].gds_pin)
                    .copied(),
            );
        }
    }
    let mut device_owners = vec![Vec::new(); h.placements.len()];
    for (i, &body) in devices.bounds.iter().enumerate() {
        let origin = origins
            .get(&body)
            .copied()
            .filter(|_| i < devices.mosfet_count)
            .unwrap_or_else(|| {
                stats.promoted_channels += usize::from(i < devices.mosfet_count);
                Origin {
                    placement: promoted_scope(
                        &h,
                        if i < devices.mosfet_count {
                            &active_masks
                        } else {
                            &other_masks
                        },
                        body,
                        &bbox,
                    ),
                    slot: usize::MAX,
                }
            });
        device_owners[origin.placement].push((origin.slot, i));
    }
    drop(bbox);
    let mut flattened = finish_extraction(layout, devices, stack, cfg);
    flattened.engine = "rustrcx-hierarchical".into();
    let templates = assemble_templates(&h, &flattened, stack, cfg.mode, halo, device_owners);
    stats.templates = templates.len();
    Ok(HierarchicalExtractionResult {
        templates,
        flattened,
        stats,
    })
}

/// Read a GDS file and run [`extract_gds_hierarchical`].
pub fn extract_gds_file_hierarchical(
    path: &Path,
    stack: &ProcessStack,
    config: &HierarchicalConfig,
) -> Result<HierarchicalExtractionResult> {
    let max_bytes = config
        .limits
        .max_input_bytes
        .min((config.limits.memory_mib.saturating_mul(1 << 20) / 2) as usize);
    let library = read_gds_file_bounded(path, max_bytes, config.limits.max_shapes)?;
    extract_gds_hierarchical(&library, stack, config)
}

struct Binding {
    template: usize,
    ports: Vec<u32>,
}

fn normalize_device_name(device: &mut SpiceDevice, index: usize) {
    let (prefix, name) = match device {
        SpiceDevice::Mosfet { name, .. } => ("M", name),
        SpiceDevice::Capacitor { name, .. } => ("C", name),
        SpiceDevice::Resistor { name, .. } => ("R", name),
        SpiceDevice::Bipolar { name, .. } => ("B", name),
        SpiceDevice::MosCap { name, .. } => ("V", name),
        SpiceDevice::Diode { name, .. } => ("D", name),
        SpiceDevice::Subckt { name, .. } => ("I", name),
    };
    *name = format!("{prefix}{index}");
}

fn assemble_templates(
    h: &Hierarchy<'_>,
    result: &GdsExtractionResult,
    stack: &ProcessStack,
    mode: ExtractionMode,
    halo: i64,
    mut owned: Vec<Vec<(usize, usize)>>,
) -> Vec<CellTemplate> {
    let pex = (mode != ExtractionMode::Devices)
        .then(|| result.to_spice_subckt(&stack.default_substrate_net));
    let devices = pex
        .as_ref()
        .map_or(result.devices.devices.as_slice(), |p| p.devices.as_slice());
    let mut by_name = FxHashMap::default();
    let mut names = Vec::new();
    let mut scopes = Vec::new();
    let mut intern = |name| {
        *by_name.entry(name).or_insert_with(|| {
            let id = names.len() as u32;
            names.push(name);
            scopes.push(None);
            id
        })
    };
    let mut top_ports = Vec::new();
    let mut label_nets = FxHashMap::default();
    for n in &result.layout.nets {
        let id = intern(n.name.as_str());
        if n.is_port {
            top_ports.push(id);
        }
        for &(layer, point, _) in &n.label_pins {
            label_nets.insert((layer, point), id);
        }
    }
    for name in devices.iter().flat_map(SpiceDevice::nodes) {
        intern(name);
    }
    let mut pex_nets = Vec::new();
    if let Some(p) = &pex {
        for (a, b) in p
            .resistors
            .iter()
            .map(|r| (&r.node_a, &r.node_b))
            .chain(p.capacitors.iter().map(|c| (&c.node_a, &c.node_b)))
        {
            pex_nets.extend([intern(a.as_str()), intern(b.as_str())]);
        }
    }
    let mut record = |id: u32, scope| {
        let item = &mut scopes[id as usize];
        *item = Some(item.map_or(scope, |other| h.lca(other, scope)));
    };
    for &id in top_ports.iter().chain(&pex_nets) {
        record(id, 0);
    }
    let local_labels = |i: usize| {
        let p = h.placements[i];
        h.masters[p.master]
            .cell
            .labels
            .iter()
            .filter_map(move |label| {
                stack
                    .conductor_for_label(label.layer)
                    .map(|li| (li, p.transform.apply_point(label.at)))
            })
    };
    for (i, local) in owned.iter_mut().enumerate() {
        local.sort_unstable();
        for &(_, idx) in local.iter() {
            for node in devices[idx].nodes() {
                record(by_name[node], i);
            }
        }
        for site in local_labels(i) {
            if let Some(&id) = label_nets.get(&site) {
                record(id, i);
            }
        }
    }

    let mut bindings: Vec<Option<Binding>> = (0..h.placements.len()).map(|_| None).collect();
    let mut templates: Vec<CellTemplate> = Vec::new();
    let mut by_master = vec![Vec::<usize>::new(); h.masters.len()];
    let mut used_names = FxHashSet::default();
    let top_name = sanitize_net_name(&result.layout.top_cell);
    used_names.insert(top_name.to_ascii_uppercase());
    for (i, local) in owned.iter().enumerate().rev() {
        let p = h.placements[i];
        let master = &h.masters[p.master];
        let mut local_nodes = FxHashMap::default();
        let mut local_port_ids = Vec::new();
        let mut port_ids = Vec::new();
        let mut pin = |global: u32, force_port: bool| {
            let new = local_nodes.len();
            let (id, exported) = local_nodes.entry(global).or_insert((new, false));
            if !*exported
                && (force_port || (i != 0 && scopes[global as usize].is_some_and(|s| s < i)))
            {
                *exported = true;
                local_port_ids.push(*id);
                port_ids.push(global);
            }
            if i == 0 {
                names[global as usize].to_owned()
            } else {
                format!("n{id}")
            }
        };
        for &global in top_ports.iter().filter(|_| i == 0) {
            pin(global, true);
        }
        if i != 0 {
            for site in local_labels(i) {
                if let Some(&id) = label_nets.get(&site) {
                    pin(id, true);
                }
            }
        }
        let mut body = Vec::with_capacity(local.len());
        for &(_, idx) in local {
            let mut dev = devices[idx].clone();
            normalize_device_name(&mut dev, body.len());
            for node in dev.nodes_mut() {
                *node = pin(by_name[node.as_str()], false);
            }
            body.push(dev);
        }
        let mut child = i + 1;
        while child < p.end {
            if let Some(binding) = bindings[child].take() {
                let keys = binding.ports.into_iter().map(|id| pin(id, false)).collect();
                body.push(SpiceDevice::Subckt {
                    name: format!("I{}", body.len()),
                    pins: keys,
                    cell: templates[binding.template].subckt.name.clone(),
                });
            }
            child = h.placements[child].end;
        }
        if i != 0 && body.is_empty() && port_ids.is_empty() {
            continue;
        }
        let ports: Vec<_> = if i == 0 {
            port_ids
                .iter()
                .map(|&id| names[id as usize].to_owned())
                .collect()
        } else {
            local_port_ids.iter().map(|id| format!("n{id}")).collect()
        };
        let variants = &mut by_master[p.master];
        let existing = variants
            .iter()
            .find(|&&id| {
                let cached = &templates[id].subckt;
                cached.ports == ports && cached.devices == body
            })
            .copied();
        let id = match existing {
            Some(id) => id,
            None => {
                let mut name = if i == 0 {
                    top_name.clone()
                } else {
                    format!("{}__{}", sanitize_net_name(&master.cell.name), p.master)
                };
                if i != 0 {
                    if !variants.is_empty() {
                        name.push_str(&format!("_{}", variants.len()));
                    }
                    while !used_names.insert(name.to_ascii_uppercase()) {
                        name.push('_');
                    }
                }
                let (resistors, capacitors) = pex
                    .as_ref()
                    .filter(|_| i == 0)
                    .map_or_else(Default::default, |p| {
                        (p.resistors.clone(), p.capacitors.clone())
                    });
                let id = templates.len();
                templates.push(CellTemplate {
                    master: master.cell.name.clone(),
                    bounds: master.bounds,
                    interaction_bounds: master.bounds.map(|b| grow(b, halo)),
                    subckt: SpiceSubckt {
                        name,
                        ports,
                        devices: body,
                        resistors,
                        capacitors,
                        substrate_net: stack.default_substrate_net.clone(),
                        pdk: result.pdk.clone(),
                        corner: result.corner.clone(),
                        engine: result.engine.clone(),
                    },
                });
                variants.push(id);
                id
            }
        };
        bindings[i] = Some(Binding {
            template: id,
            ports: port_ids,
        });
    }
    templates
}
