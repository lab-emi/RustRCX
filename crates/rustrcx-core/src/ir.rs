//! Neutral physical-routing and virtual-instance IR shared across `RustRCX`,
//! `RustROAD`, and `RustLayout`.

use crate::geom::{Orientation, Rect, overlap, transform_rect};
use crate::{Error, Result};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::hash::{BuildHasher, Hasher};
use std::mem::size_of;
use std::sync::Arc;

/// Maximum admitted physical instances (cells, fillers, taps, macros).
pub const MAX_PHYSICAL_INSTANCES: usize = 32_000_000;
const MAX_PINS: usize = 256_000_000;
const NO_NET: u32 = u32::MAX;
const NIL: u32 = u32::MAX;
const BIN_PAGE_SIDE: i64 = 32;
const BIN_PAGE_CELLS: usize = (BIN_PAGE_SIDE * BIN_PAGE_SIDE) as usize;

/// Rectangle tagged with a layer index.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct LayerRect {
    pub layer: u32,
    pub rect: Rect,
}

/// Physical layer metadata required by the strip extractor.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct RouteLayer {
    pub name: String,
    pub width: i64,
    pub spacing: i64,
    /// `None` for cut layers; `Some(true)` for vertical preferred, `Some(false)` for horizontal.
    pub vertical: Option<bool>,
}

/// Fixed via definition joining `lower` and `upper` routing layers.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct RouteVia {
    pub name: String,
    pub lower: u32,
    pub upper: u32,
    pub shapes: Vec<LayerRect>,
}

/// Passive obstacle or pin rectangle on one layer.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Blockage {
    pub layer: u32,
    pub rect: Rect,
    pub net: Option<u32>,
}

/// Manhattan wire segment centerline record.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Wire {
    pub net: u32,
    pub layer: u32,
    pub start: [i64; 2],
    pub end: [i64; 2],
}

/// Placed via record at integer DBU coordinate `at`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Via {
    pub net: u32,
    pub kind: u32,
    pub at: [i64; 2],
}

/// Pin access landing point connecting a pin to a wire/via node.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Access {
    pub net: u32,
    pub pin: u32,
    pub layer: u32,
    pub at: [i64; 2],
}

/// Same-net metal patch rectangle (DEF `RECT`, adds capacitance only).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Patch {
    pub net: u32,
    pub layer: u32,
    pub rect: Rect,
}

/// Complete routed geometry for a design or block.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Routes {
    pub wires: Vec<Wire>,
    pub vias: Vec<Via>,
    pub access: Vec<Access>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub patches: Vec<Patch>,
    pub nets: Vec<u32>,
}

/// Logical terminal (instance pin or top-level port) of a net.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Terminal {
    pub pin: u32,
    pub net: u32,
    pub driver: bool,
}

/// Compute the full half-width-extended rectangle of a Manhattan wire.
///
/// # Errors
/// Returns `Error::Invalid` for non-Manhattan/zero wires, odd widths, or overflow.
pub fn wire_rect(w: &Wire, width: i64) -> Result<Rect> {
    if width <= 0
        || width % 2 != 0
        || w.start == w.end
        || (w.start[0] != w.end[0] && w.start[1] != w.end[1])
    {
        return Err(Error::Invalid(
            "non-Manhattan/zero wire or odd width".into(),
        ));
    }
    let h = i128::from(width / 2);
    let convert =
        |v: i128| i64::try_from(v).map_err(|_| Error::Invalid("wire coordinate overflow".into()));
    Ok(Rect {
        lx: convert(i128::from(w.start[0].min(w.end[0])) - h)?,
        ux: convert(i128::from(w.start[0].max(w.end[0])) + h)?,
        ly: convert(i128::from(w.start[1].min(w.end[1])) - h)?,
        uy: convert(i128::from(w.start[1].max(w.end[1])) + h)?,
    })
}

/// Deterministic multiplicative hasher for spatial lookups.
#[derive(Clone, Copy, Debug, Default)]
pub struct BuildFx;

/// Fast non-cryptographic multiplicative hasher (`FxHash`).
#[derive(Clone, Copy, Debug, Default)]
pub struct FxHasher {
    state: u64,
}

impl FxHasher {
    const K: u64 = 0x517c_c1b7_2722_0a95;

    #[inline]
    fn add_word(&mut self, word: u64) {
        self.state = (self.state.rotate_left(5) ^ word).wrapping_mul(Self::K);
    }
}

impl Hasher for FxHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.state
    }

    #[inline]
    fn write(&mut self, mut bytes: &[u8]) {
        while bytes.len() >= 8 {
            let mut chunk = [0u8; 8];
            chunk.copy_from_slice(&bytes[..8]);
            self.add_word(u64::from_ne_bytes(chunk));
            bytes = &bytes[8..];
        }
        if bytes.len() >= 4 {
            let mut chunk = [0u8; 4];
            chunk.copy_from_slice(&bytes[..4]);
            self.add_word(u64::from(u32::from_ne_bytes(chunk)));
            bytes = &bytes[4..];
        }
        for &b in bytes {
            self.add_word(u64::from(b));
        }
    }

    #[inline]
    fn write_u32(&mut self, i: u32) {
        self.add_word(u64::from(i));
    }

    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.add_word(i);
    }

    #[inline]
    fn write_i64(&mut self, i: i64) {
        self.add_word(i as u64);
    }

    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.add_word(i as u64);
    }
}

impl BuildHasher for BuildFx {
    type Hasher = FxHasher;

    #[inline]
    fn build_hasher(&self) -> Self::Hasher {
        FxHasher::default()
    }
}

/// Object-safe zero-copy virtual cell geometry source for extraction.
///
/// Implemented directly by [`InstanceObstacles`] in `rustrcx-core`, and can be
/// implemented by downstream physical databases (e.g., `RustROAD`, `RustLayout`)
/// without duplicating cell templates or instance arrays.
pub trait PassiveInstanceSource: Sync {
    /// Number of placed instances.
    fn len(&self) -> usize;

    /// Returns `true` when there are no instances.
    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Total count of virtual shapes across all placed instances.
    fn virtual_shapes(&self) -> u64;

    /// Returns `true` if logical pin IDs are attached to pin shapes.
    fn has_pin_ids(&self) -> bool;

    /// Number of shapes belonging to `instance`.
    fn shape_count(&self, instance: usize) -> Option<usize>;

    /// Decode one virtual shape `(blockage, logical_pin_id)` by `(instance, ordinal)`.
    ///
    /// # Errors
    /// Returns `Error::Invalid` if indices are out of range or transforms overflow.
    fn shape(&self, instance: usize, ordinal: usize) -> Result<(Blockage, Option<u32>)>;

    /// World bounding box of `instance`, or `None` if its template has no shapes.
    ///
    /// # Errors
    /// Returns `Error::Invalid` on transform overflow.
    fn bounds(&self, instance: usize) -> Result<Option<Rect>>;

    /// Returns `true` if any template has shapes on `layer`.
    fn has_layer(&self, layer: u32) -> bool;

    /// Bitmask of layers present on `instance` (bit `l` set for `l < 64`, `u64::MAX` if `l >= 64`).
    fn instance_layer_mask(&self, instance: usize) -> u64;

    /// Validate template layer bounds and obstacle counts.
    ///
    /// # Errors
    /// Returns `Error::Budget` if template counts or layer indices exceed limits.
    fn validate(&self, layer_count: usize, max_obstacles: usize) -> Result<()>;

    /// Visit shapes of `instance` on `layer` whose local rectangle overlaps `query`.
    ///
    /// # Errors
    /// Propagates errors from `probe`, `visitor`, or invalid coordinates.
    fn visit_near(
        &self,
        instance: usize,
        layer: u32,
        query: Rect,
        probe: &mut dyn FnMut() -> Result<()>,
        visitor: &mut dyn FnMut(usize, Blockage, Option<u32>) -> Result<bool>,
    ) -> Result<bool>;
}

/// One shape inside a shared master cell template.
#[derive(Clone, Debug, Serialize)]
pub struct TemplateObstacle {
    pub layer: u32,
    pub rect: Rect,
    /// Pin ordinal within the master template, or `None` for OBS/supply.
    pub pin: Option<u32>,
}

/// Shared master template holding pin and obstruction rectangles.
#[derive(Clone, Debug, Serialize)]
pub struct ObstacleTemplate {
    height: i64,
    pin_count: u32,
    bounds: Option<Rect>,
    layers: BTreeMap<u32, Vec<(usize, TemplateObstacle)>>,
    order: Vec<(u32, usize)>,
    shape_count: usize,
    layer_mask: u64,
}

impl ObstacleTemplate {
    /// Create a validated master obstacle template.
    ///
    /// # Errors
    /// Returns `Error::Budget` or `Error::Invalid` on out-of-bounds height, count, or geometry.
    pub fn new(height: i64, pin_count: u32, shapes: Vec<TemplateObstacle>) -> Result<Self> {
        if height <= 0 || shapes.len() > 4_000_000 {
            return Err(Error::Budget("cell obstacle template size".into()));
        }
        let shape_count = shapes.len();
        let mut bounds: Option<Rect> = None;
        let mut layers: BTreeMap<u32, Vec<(usize, TemplateObstacle)>> = BTreeMap::new();
        let mut order = Vec::with_capacity(shape_count);
        let mut layer_mask = 0u64;
        for (ordinal, shape) in shapes.into_iter().enumerate() {
            if !shape.rect.valid() || shape.pin.is_some_and(|p| p >= pin_count) {
                return Err(Error::Invalid("cell obstacle template geometry/pin".into()));
            }
            layer_mask |= layer_bit(shape.layer);
            bounds = Some(match bounds {
                None => shape.rect,
                Some(b) => b.union(shape.rect),
            });
            let layer = layers.entry(shape.layer).or_default();
            order.push((shape.layer, layer.len()));
            layer.push((ordinal, shape));
        }
        Ok(Self {
            height,
            pin_count,
            bounds,
            layers,
            order,
            shape_count,
            layer_mask,
        })
    }
}

/// One placed instance referencing an [`ObstacleTemplate`].
#[derive(Clone, Copy, Debug, Serialize)]
pub struct ObstacleInstance {
    pub template: u32,
    pub pin_start: u32,
    pub at: [i64; 2],
    pub orientation: Orientation,
}

/// Shared immutable cell geometry table for large layouts.
#[derive(Clone, Debug, Serialize)]
pub struct InstanceObstacles {
    templates: Arc<[ObstacleTemplate]>,
    instances: Arc<[ObstacleInstance]>,
    pin_nets: Arc<[u32]>,
    pin_ids: Option<Arc<[u32]>>,
    virtual_shapes: u64,
    layers: BTreeSet<u32>,
}

impl InstanceObstacles {
    /// Create a validated virtual-instance geometry table.
    ///
    /// # Errors
    /// Returns `Error::Budget` or `Error::Invalid` when counts or indices are invalid.
    pub fn new(
        templates: Vec<ObstacleTemplate>,
        instances: Vec<ObstacleInstance>,
        pin_nets: Vec<u32>,
    ) -> Result<Self> {
        if templates.len() > 65_536
            || instances.len() > MAX_PHYSICAL_INSTANCES
            || pin_nets.len() > MAX_PINS
        {
            return Err(Error::Budget("instanced obstacle table counts".into()));
        }
        let mut virtual_shapes = 0u64;
        for cell in &instances {
            let master = templates
                .get(cell.template as usize)
                .ok_or_else(|| Error::Invalid("obstacle template index".into()))?;
            if cell.pin_start as usize + master.pin_count as usize > pin_nets.len() {
                return Err(Error::Invalid("obstacle pin range".into()));
            }
            virtual_shapes = virtual_shapes
                .checked_add(master.shape_count as u64)
                .ok_or_else(|| Error::Budget("virtual obstacle count".into()))?;
        }
        let layers = templates
            .iter()
            .flat_map(|t| t.layers.keys().copied())
            .collect();
        Ok(Self {
            templates: templates.into(),
            instances: instances.into(),
            pin_nets: pin_nets.into(),
            pin_ids: None,
            virtual_shapes,
            layers,
        })
    }

    /// Attach logical pin identities required for pin-coupled extraction.
    ///
    /// # Errors
    /// Returns `Error::Invalid` if `pins.len()` mismatches `pin_nets`.
    pub fn with_pin_ids(mut self, pins: Vec<u32>) -> Result<Self> {
        if pins.len() != self.pin_nets.len() || pins.iter().any(|&p| p as usize >= MAX_PINS) {
            return Err(Error::Invalid(
                "instance logical-pin identity column".into(),
            ));
        }
        self.pin_ids = Some(pins.into());
        Ok(self)
    }

    fn placed_shape(
        &self,
        cell: &ObstacleInstance,
        height: i64,
        shape: &TemplateObstacle,
    ) -> Result<(Blockage, Option<u32>)> {
        let pin = shape.pin.map(|p| (cell.pin_start + p) as usize);
        let net = pin.map(|p| self.pin_nets[p]).filter(|&n| n != NO_NET);
        let owner = pin.and_then(|p| self.pin_ids.as_ref().map(|ids| ids[p]));
        Ok((
            Blockage {
                layer: shape.layer,
                rect: transform_rect(shape.rect, cell.at[0], cell.at[1], height, cell.orientation)?,
                net,
            },
            owner,
        ))
    }
}

impl PassiveInstanceSource for InstanceObstacles {
    fn len(&self) -> usize {
        self.instances.len()
    }

    fn virtual_shapes(&self) -> u64 {
        self.virtual_shapes
    }

    fn has_pin_ids(&self) -> bool {
        self.pin_ids.is_some()
    }

    fn shape_count(&self, instance: usize) -> Option<usize> {
        self.instances
            .get(instance)
            .map(|i| self.templates[i.template as usize].shape_count)
    }

    fn shape(&self, instance: usize, ordinal: usize) -> Result<(Blockage, Option<u32>)> {
        let cell = self
            .instances
            .get(instance)
            .ok_or_else(|| Error::Invalid("instance shape owner".into()))?;
        let master = &self.templates[cell.template as usize];
        let &(layer, local) = master
            .order
            .get(ordinal)
            .ok_or_else(|| Error::Invalid("instance shape ordinal".into()))?;
        let shape = &master.layers[&layer][local].1;
        self.placed_shape(cell, master.height, shape)
    }

    fn bounds(&self, instance: usize) -> Result<Option<Rect>> {
        let cell = self.instances[instance];
        let t = &self.templates[cell.template as usize];
        t.bounds
            .map(|b| transform_rect(b, cell.at[0], cell.at[1], t.height, cell.orientation))
            .transpose()
    }

    fn has_layer(&self, layer: u32) -> bool {
        self.layers.contains(&layer)
    }

    fn instance_layer_mask(&self, instance: usize) -> u64 {
        self.templates[self.instances[instance].template as usize].layer_mask
    }

    fn validate(&self, layer_count: usize, max_obstacles: usize) -> Result<()> {
        let count: usize = self
            .templates
            .iter()
            .flat_map(|t| t.layers.values())
            .map(Vec::len)
            .sum();
        if count > max_obstacles
            || self
                .templates
                .iter()
                .any(|t| t.layers.keys().any(|&l| l as usize >= layer_count))
        {
            return Err(Error::Budget(
                "instanced obstacle geometry budget/layer".into(),
            ));
        }
        Ok(())
    }

    fn visit_near(
        &self,
        instance: usize,
        layer: u32,
        query: Rect,
        probe: &mut dyn FnMut() -> Result<()>,
        visitor: &mut dyn FnMut(usize, Blockage, Option<u32>) -> Result<bool>,
    ) -> Result<bool> {
        if !query.valid() {
            return Err(Error::Invalid("invalid instance query rectangle".into()));
        }
        let cell = self
            .instances
            .get(instance)
            .ok_or_else(|| Error::Invalid("instance query owner".into()))?;
        let master = &self.templates[cell.template as usize];
        let (lx, ux) = (
            i128::from(query.lx) - i128::from(cell.at[0]),
            i128::from(query.ux) - i128::from(cell.at[0]),
        );
        let (ly, uy) = match cell.orientation {
            Orientation::N => (
                i128::from(query.ly) - i128::from(cell.at[1]),
                i128::from(query.uy) - i128::from(cell.at[1]),
            ),
            Orientation::FS => (
                i128::from(master.height) + i128::from(cell.at[1]) - i128::from(query.uy),
                i128::from(master.height) + i128::from(cell.at[1]) - i128::from(query.ly),
            ),
        };
        if let Some(shapes) = master.layers.get(&layer) {
            for &(ordinal, ref shape) in shapes {
                probe()?;
                let r = shape.rect;
                if i128::from(r.lx) < ux
                    && lx < i128::from(r.ux)
                    && i128::from(r.ly) < uy
                    && ly < i128::from(r.uy)
                {
                    let (shape, pin) = self.placed_shape(cell, master.height, shape)?;
                    if !visitor(ordinal, shape, pin)? {
                        return Ok(false);
                    }
                }
            }
        }
        Ok(true)
    }
}

/// Limits controlling the virtual-instance spatial index.
#[derive(Clone, Copy, Debug)]
pub(crate) struct InstanceIndexLimits {
    pub max_obstacles: usize,
    pub max_bin_entries: usize,
    pub max_comparisons: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum BinMode {
    Dense,
    Paged,
    Sparse,
}

struct BinGrid {
    mode: BinMode,
    bx0: i64,
    by0: i64,
    nx: i64,
    ny: i64,
    cells: Vec<Vec<[u32; 2]>>,
    entries: Vec<[u32; 2]>,
    pages: HashMap<(u32, i64, i64), Box<[[u32; 2]; BIN_PAGE_CELLS]>, BuildFx>,
    overflow: HashMap<(u32, i64, i64), Vec<usize>, BuildFx>,
}

enum BinIter<'a> {
    Chain { entries: &'a [[u32; 2]], at: u32 },
    List(std::slice::Iter<'a, usize>),
}

impl Iterator for BinIter<'_> {
    type Item = usize;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Chain { entries, at } => {
                if *at == NIL {
                    return None;
                }
                let [id, next] = entries[*at as usize];
                *at = next;
                Some(id as usize)
            }
            Self::List(iter) => iter.next().copied(),
        }
    }
}

impl BinGrid {
    #[inline]
    fn slot(&self, x: i64, y: i64) -> Option<usize> {
        let (dx, dy) = (x - self.bx0, y - self.by0);
        (dx >= 0 && dy >= 0 && dx < self.nx && dy < self.ny).then(|| (dy * self.nx + dx) as usize)
    }

    fn push(&mut self, layer: u32, x: i64, y: i64, id: usize) -> Result<()> {
        if self.mode == BinMode::Sparse
            || (self.mode == BinMode::Dense && self.slot(x, y).is_none())
        {
            self.overflow
                .try_reserve(1)
                .map_err(|_| Error::Budget("sparse instance bin allocation".into()))?;
            let bin = self.overflow.entry((layer, x, y)).or_default();
            bin.try_reserve(1)
                .map_err(|_| Error::Budget("sparse instance bin entries".into()))?;
            bin.push(id);
            return Ok(());
        }
        let e = u32::try_from(self.entries.len())
            .ok()
            .filter(|&e| e != NIL)
            .ok_or_else(|| Error::Budget("instance spatial-bin count".into()))?;
        let id = u32::try_from(id).map_err(|_| Error::Budget("instance obstacle count".into()))?;
        let cell = if self.mode == BinMode::Paged {
            let key = (
                layer,
                x.div_euclid(BIN_PAGE_SIDE),
                y.div_euclid(BIN_PAGE_SIDE),
            );
            self.pages
                .try_reserve(1)
                .map_err(|_| Error::Budget("instance bin-page allocation".into()))?;
            let page = self
                .pages
                .entry(key)
                .or_insert_with(|| Box::new([[NIL, NIL]; BIN_PAGE_CELLS]));
            let slot = (y.rem_euclid(BIN_PAGE_SIDE) * BIN_PAGE_SIDE + x.rem_euclid(BIN_PAGE_SIDE))
                as usize;
            &mut page[slot]
        } else {
            let k = self.slot(x, y).expect("dense bin is inside grid");
            let grid = &mut self.cells[layer as usize];
            if grid.is_empty() {
                grid.resize((self.nx * self.ny) as usize, [NIL, NIL]);
            }
            &mut grid[k]
        };
        if cell[1] == NIL {
            cell[0] = e;
        } else {
            self.entries[cell[1] as usize][1] = e;
        }
        cell[1] = e;
        self.entries.push([id, NIL]);
        Ok(())
    }

    fn iter(&self, layer: u32, x: i64, y: i64) -> BinIter<'_> {
        if self.mode == BinMode::Paged {
            let key = (
                layer,
                x.div_euclid(BIN_PAGE_SIDE),
                y.div_euclid(BIN_PAGE_SIDE),
            );
            let slot = (y.rem_euclid(BIN_PAGE_SIDE) * BIN_PAGE_SIDE + x.rem_euclid(BIN_PAGE_SIDE))
                as usize;
            return BinIter::Chain {
                entries: &self.entries,
                at: self.pages.get(&key).map_or(NIL, |p| p[slot][0]),
            };
        }
        match self.slot(x, y).filter(|_| self.mode == BinMode::Dense) {
            Some(k) => BinIter::Chain {
                entries: &self.entries,
                at: self.cells[layer as usize].get(k).map_or(NIL, |c| c[0]),
            },
            None => BinIter::List(
                self.overflow
                    .get(&(layer, x, y))
                    .map_or([].iter(), |v| v.iter()),
            ),
        }
    }
}

/// Convert a layer index to its 64-bit mask bit.
#[inline]
#[must_use]
pub const fn layer_bit(layer: u32) -> u64 {
    if layer < 64 { 1 << layer } else { u64::MAX }
}

struct InstanceCache {
    bounds: Vec<Option<Rect>>,
    layers: Vec<u64>,
}

impl InstanceCache {
    fn new(source: &dyn PassiveInstanceSource) -> Result<Self> {
        let len = source.len();
        let mut bounds = Vec::new();
        let mut layers = Vec::new();
        bounds
            .try_reserve_exact(len)
            .map_err(|_| Error::Budget("instance bounds cache allocation".into()))?;
        layers
            .try_reserve_exact(len)
            .map_err(|_| Error::Budget("instance layer-mask allocation".into()))?;
        for i in 0..len {
            bounds.push(source.bounds(i)?);
            layers.push(source.instance_layer_mask(i));
        }
        Ok(Self { bounds, layers })
    }
}

/// Bytes of the per-instance bounds and layer-mask cache.
#[must_use]
pub(crate) fn instance_cache_bytes(instances: usize) -> u64 {
    (instances as u64).saturating_mul((size_of::<Option<Rect>>() + size_of::<u64>()) as u64)
}

/// Bounded worker-private deduplication state for concurrent instance queries.
#[derive(Debug)]
pub(crate) struct InstanceQueryScratch {
    marks: Vec<u64>,
    generation: u64,
}

impl InstanceQueryScratch {
    pub(crate) fn new(instances: usize) -> Result<Self> {
        let mut marks = Vec::new();
        marks
            .try_reserve_exact(instances)
            .map_err(|_| Error::Budget("instance query scratch allocation".into()))?;
        marks.resize(instances, 0);
        Ok(Self {
            marks,
            generation: 0,
        })
    }
}

fn instance_extent(
    die: Rect,
    bin: i64,
    source: &dyn PassiveInstanceSource,
) -> Result<(i64, Rect, usize)> {
    if bin <= 0 {
        return Err(Error::Invalid("instance bin size".into()));
    }
    let mut bounds = die;
    let mut entries = 0usize;
    for i in 0..source.len() {
        if let Some(r) = source.bounds(i)? {
            bounds = bounds.union(r);
            let nx = i128::from(r.ux.div_euclid(bin)) - i128::from(r.lx.div_euclid(bin)) + 1;
            let ny = i128::from(r.uy.div_euclid(bin)) - i128::from(r.ly.div_euclid(bin)) + 1;
            let n =
                usize::try_from(nx * ny).map_err(|_| Error::Budget("instance bin count".into()))?;
            entries = entries
                .checked_add(n)
                .ok_or_else(|| Error::Budget("instance bin count".into()))?;
        }
    }
    Ok((bin, bounds, entries))
}

pub(crate) fn instance_geometry_bytes(
    source: &dyn PassiveInstanceSource,
    die: Rect,
    bin: i64,
    layer_count: usize,
    limits: &InstanceIndexLimits,
) -> Result<u64> {
    source.validate(layer_count, limits.max_obstacles)?;
    let (bin, b, entries) = instance_extent(die, bin, source)?;
    if entries > limits.max_bin_entries {
        return Err(Error::Budget("instance bin-entry limit".into()));
    }
    let (x0, x1, y0, y1) = (
        b.lx.div_euclid(bin),
        b.ux.div_euclid(bin),
        b.ly.div_euclid(bin),
        b.uy.div_euclid(bin),
    );
    let slots = (i128::from(x1) - i128::from(x0) + 1) * (i128::from(y1) - i128::from(y0) + 1);
    let pages = (i128::from(x1.div_euclid(BIN_PAGE_SIDE))
        - i128::from(x0.div_euclid(BIN_PAGE_SIDE))
        + 1)
        * (i128::from(y1.div_euclid(BIN_PAGE_SIDE)) - i128::from(y0.div_euclid(BIN_PAGE_SIDE)) + 1);
    let grid = if slots <= 1_000_000 {
        (slots as u64).saturating_mul(8)
    } else if source.len() >= 1024 {
        u64::try_from(pages)
            .unwrap_or(u64::MAX)
            .min(entries as u64)
            .saturating_mul(8320)
    } else {
        u64::try_from(slots)
            .unwrap_or(u64::MAX)
            .min(entries as u64)
            .saturating_mul(96)
    };
    Ok(grid
        .saturating_add(entries as u64 * 16)
        .saturating_add(source.len() as u64 * 8))
}

/// Immutable spatial bin index over virtual cell instances.
pub(crate) struct InstanceIndex<'a> {
    source: &'a dyn PassiveInstanceSource,
    bin: i64,
    bins: BinGrid,
    cache: InstanceCache,
}

impl<'a> InstanceIndex<'a> {
    pub(crate) fn for_geometry(
        source: &'a dyn PassiveInstanceSource,
        die: Rect,
        bin: i64,
        layer_count: usize,
        limits: &InstanceIndexLimits,
    ) -> Result<Self> {
        source.validate(layer_count, limits.max_obstacles)?;
        let (bin, b, entries) = instance_extent(die, bin, source)?;
        if entries > limits.max_bin_entries {
            return Err(Error::Budget("instance bin-entry limit".into()));
        }
        let (x0, x1, y0, y1) = (
            b.lx.div_euclid(bin),
            b.ux.div_euclid(bin),
            b.ly.div_euclid(bin),
            b.uy.div_euclid(bin),
        );
        let cells = (i128::from(x1) - i128::from(x0) + 1) * (i128::from(y1) - i128::from(y0) + 1);
        let bin_mode = if cells <= 1_000_000 {
            BinMode::Dense
        } else if source.len() >= 1024 {
            BinMode::Paged
        } else {
            BinMode::Sparse
        };
        let mut bins = BinGrid {
            mode: bin_mode,
            bx0: x0,
            by0: y0,
            nx: x1 - x0 + 1,
            ny: y1 - y0 + 1,
            cells: vec![Vec::new(); 1],
            entries: Vec::new(),
            pages: HashMap::with_hasher(BuildFx),
            overflow: HashMap::with_hasher(BuildFx),
        };
        for i in 0..source.len() {
            if let Some(r) = source.bounds(i)? {
                for x in r.lx.div_euclid(bin)..=r.ux.div_euclid(bin) {
                    for y in r.ly.div_euclid(bin)..=r.uy.div_euclid(bin) {
                        bins.push(0, x, y, i)?;
                    }
                }
            }
        }
        let cache = InstanceCache::new(source)?;
        Ok(Self {
            source,
            bin,
            bins,
            cache,
        })
    }

    pub(crate) fn visit_cells_with_scratch(
        &self,
        scratch: &mut InstanceQueryScratch,
        layer: u32,
        query: Rect,
        work: &mut usize,
        limits: &InstanceIndexLimits,
        mut visitor: impl FnMut(usize, &mut usize) -> Result<bool>,
    ) -> Result<bool> {
        if scratch.marks.len() != self.source.len() {
            return Err(Error::Budget("instance query scratch extent".into()));
        }
        if !self.source.has_layer(layer) {
            return Ok(true);
        }
        scratch.generation = scratch
            .generation
            .checked_add(1)
            .ok_or_else(|| Error::Budget("instance query generation".into()))?;
        let generation = scratch.generation;
        let (x0, x1, y0, y1) = (
            query.lx.div_euclid(self.bin),
            query.ux.div_euclid(self.bin),
            query.ly.div_euclid(self.bin),
            query.uy.div_euclid(self.bin),
        );
        let extent = (i128::from(x1) - i128::from(x0) + 1) * (i128::from(y1) - i128::from(y0) + 1);
        if extent > limits.max_bin_entries as i128 {
            return Err(Error::Budget("instance query extent".into()));
        }
        let bit = layer_bit(layer);
        for x in x0..=x1 {
            for y in y0..=y1 {
                *work = work
                    .checked_add(1)
                    .filter(|&n| n <= limits.max_comparisons)
                    .ok_or_else(|| Error::Budget("instance query work".into()))?;
                for i in self.bins.iter(0, x, y) {
                    if scratch.marks[i] == generation {
                        continue;
                    }
                    scratch.marks[i] = generation;
                    *work = work
                        .checked_add(1)
                        .filter(|&n| n <= limits.max_comparisons)
                        .ok_or_else(|| Error::Budget("instance query work".into()))?;
                    if self.cache.layers[i] & bit == 0
                        || !self.cache.bounds[i].is_some_and(|b| overlap(query, b))
                    {
                        continue;
                    }
                    if !visitor(i, work)? {
                        return Ok(false);
                    }
                }
            }
        }
        Ok(true)
    }
}
