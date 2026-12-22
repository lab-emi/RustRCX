//! Clean-room pure-Rust GDSII (and `.gds.gz`) reader and hierarchical flattener
//! with cell blackboxing (`--cut`), strict DAG cycle checks, and bounded budgets.

use crate::poly::{path_to_rects, polygon_to_rects};
use crate::{GdsError, Result};
use flate2::read::GzDecoder;
use rustrcx_core::geom::Rect;
use rustrcx_profile::GdsLayerPair;
use std::collections::hash_map::Entry;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

const MAX_GDS_BYTES: usize = 2 * 1024 * 1024 * 1024;
const MAX_FLATTENED_SHAPES: usize = 32_000_000;
const MAX_HIERARCHY_DEPTH: usize = 128;

// GDSII record types (upper byte) + data types (lower byte).
const REC_UNITS: u16 = 0x0305;
const REC_ENDLIB: u16 = 0x0400;
const REC_BGNSTR: u16 = 0x0502;
const REC_STRNAME: u16 = 0x0606;
const REC_ENDSTR: u16 = 0x0700;
const REC_BOUNDARY: u16 = 0x0800;
const REC_PATH: u16 = 0x0900;
const REC_SREF: u16 = 0x0A00;
const REC_AREF: u16 = 0x0B00;
const REC_TEXT: u16 = 0x0C00;
const REC_LAYER: u16 = 0x0D02;
const REC_DATATYPE: u16 = 0x0E02;
const REC_WIDTH: u16 = 0x0F03;
const REC_XY: u16 = 0x1003;
const REC_ENDEL: u16 = 0x1100;
const REC_SNAME: u16 = 0x1206;
const REC_COLROW: u16 = 0x1302;
const REC_TEXTTYPE: u16 = 0x1602;
const REC_STRING: u16 = 0x1906;
const REC_STRANS: u16 = 0x1A01;
const REC_MAG: u16 = 0x1B05;
const REC_ANGLE: u16 = 0x1C05;
const REC_PATHTYPE: u16 = 0x2102;
const REC_BOX: u16 = 0x2D00;
const REC_BOXTYPE: u16 = 0x2E02;
const REC_BGNEXTN: u16 = 0x3003;
const REC_ENDEXTN: u16 = 0x3103;

/// Integer D4 / 2D affine transform (`x' = m00*x + m01*y + tx`, `y' = m10*x + m11*y + ty`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Transform {
    pub m00: i64,
    pub m01: i64,
    pub m10: i64,
    pub m11: i64,
    pub tx: i64,
    pub ty: i64,
}

impl Default for Transform {
    fn default() -> Self {
        Self::IDENTITY
    }
}

impl Transform {
    pub const IDENTITY: Self = Self {
        m00: 1,
        m01: 0,
        m10: 0,
        m11: 1,
        tx: 0,
        ty: 0,
    };

    /// Build an orthogonal D4 transform from GDS `STRANS`, `ANGLE`, and translation `at`.
    #[must_use]
    pub fn from_gds(reflect_x: bool, angle_deg: f64, at: [i64; 2]) -> Self {
        let q = ((angle_deg / 90.0).round() as i64).rem_euclid(4);
        let (c, s) = match q {
            0 => (1, 0),
            1 => (0, 1),
            2 => (-1, 0),
            _ => (0, -1),
        };
        let sy = if reflect_x { -1 } else { 1 };
        // Reflect across X axis first (`y -> -y`), then rotate CCW by `angle`, then translate.
        Self {
            m00: c,
            m01: -s * sy,
            m10: s,
            m11: c * sy,
            tx: at[0],
            ty: at[1],
        }
    }

    /// Compose `self * child`.
    #[inline]
    #[must_use]
    pub const fn compose(self, child: Self) -> Self {
        Self {
            m00: self.m00 * child.m00 + self.m01 * child.m10,
            m01: self.m00 * child.m01 + self.m01 * child.m11,
            m10: self.m10 * child.m00 + self.m11 * child.m10,
            m11: self.m10 * child.m01 + self.m11 * child.m11,
            tx: self.m00 * child.tx + self.m01 * child.ty + self.tx,
            ty: self.m10 * child.tx + self.m11 * child.ty + self.ty,
        }
    }

    /// Apply transform to a 2D point.
    #[inline]
    #[must_use]
    pub const fn apply_point(self, p: [i64; 2]) -> [i64; 2] {
        [
            self.m00 * p[0] + self.m01 * p[1] + self.tx,
            self.m10 * p[0] + self.m11 * p[1] + self.ty,
        ]
    }

    /// Apply transform to an axis-aligned rectangle (exact for all D4 transforms).
    #[inline]
    #[must_use]
    pub fn apply_rect(self, r: Rect) -> Rect {
        let p0 = self.apply_point([r.lx, r.ly]);
        let p1 = self.apply_point([r.ux, r.uy]);
        Rect::new(
            p0[0].min(p1[0]),
            p0[1].min(p1[1]),
            p0[0].max(p1[0]),
            p0[1].max(p1[1]),
        )
    }
}

/// GDS `TEXT` label record.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GdsLabel {
    pub layer: GdsLayerPair,
    pub at: [i64; 2],
    pub text: String,
    /// True if label originates directly in the top cell.
    pub is_top: bool,
}

/// Child cell placement (`SREF` or `AREF`).
#[derive(Clone, Debug)]
pub struct GdsRef {
    pub cell_name: String,
    pub reflect_x: bool,
    pub angle_deg: f64,
    pub origin: [i64; 2],
    /// Array repetition `(cols, rows, col_step, row_step)` for `AREF`, or `None` for `SREF`.
    pub array: Option<(u32, u32, [i64; 2], [i64; 2])>,
}

/// One GDS cell (structure) before flattening.
#[derive(Clone, Debug, Default)]
pub struct GdsCell {
    pub name: String,
    /// Pre-decomposed axis-aligned rectangles grouped by `(layer, datatype)`.
    pub shapes: BTreeMap<GdsLayerPair, Vec<Rect>>,
    pub labels: Vec<GdsLabel>,
    pub refs: Vec<GdsRef>,
}

/// Parsed GDSII library.
#[derive(Clone, Debug)]
pub struct GdsLibrary {
    /// Database units per micron (typically `1000.0` for 1 nm DBU).
    pub dbu_per_um: f64,
    /// Cells indexed by structure name (preserves deterministic order).
    pub cells: BTreeMap<String, GdsCell>,
}

/// Blackboxed child instance recorded when `--cut` matches a cell.
#[derive(Clone, Debug)]
pub struct CutInstance {
    pub cell_name: String,
    pub prefix: String,
    pub bbox: Rect,
    pub pin_labels: Vec<GdsLabel>,
    /// Total shapes inside this blackboxed subtree that were excluded from flattening.
    pub excluded_shapes: usize,
    /// Bounds of those shapes on each GDS layer.
    pub layer_bounds: BTreeMap<GdsLayerPair, Rect>,
    /// The cell's own shapes that contain one of its pin labels, on any layer.
    pub pin_shapes: Vec<(GdsLayerPair, Rect)>,
}

/// Shapes of a cell and all its children, in the cell's own coordinates.
#[derive(Clone, Default)]
struct CellExtent {
    bounds: BTreeMap<GdsLayerPair, Rect>,
    shapes: usize,
}

impl CellExtent {
    fn cover(&mut self, layer: GdsLayerPair, rect: Rect) {
        self.bounds
            .entry(layer)
            .and_modify(|b| *b = b.union(rect))
            .or_insert(rect);
    }
}

/// One `--cut` cell and the number of its instances met so far.
struct CutMaster {
    instances: usize,
    extent: CellExtent,
    pin_shapes: Vec<(GdsLayerPair, Rect)>,
}

/// Flattened physical layout of one top cell ready for connectivity & PEX.
#[derive(Clone, Debug)]
pub struct FlattenedLayout {
    pub top_cell: String,
    pub dbu_per_um: f64,
    /// Disjoint or raw rectangles per `(layer, datatype)`.
    pub layers: BTreeMap<GdsLayerPair, Vec<Rect>>,
    pub labels: Vec<GdsLabel>,
    pub cut_instances: Vec<CutInstance>,
    pub bbox: Option<Rect>,
    pub raw_shape_count: usize,
}

/// Cell blackboxing pattern (`--cut CELL[=PREFIX]`).
#[derive(Clone, Debug)]
pub struct CutRule {
    pub pattern: String,
    pub prefix: Option<String>,
}

impl CutRule {
    /// Match cell name against glob pattern supporting `*` wildcards.
    #[must_use]
    pub fn matches(&self, cell: &str) -> bool {
        glob_match(&self.pattern, cell)
    }
}

/// Simple wildcard glob matcher (`*` and `?`).
#[must_use]
pub fn glob_match(pattern: &str, text: &str) -> bool {
    let p: Vec<char> = pattern.chars().collect();
    let t: Vec<char> = text.chars().collect();
    let (mut pi, mut ti) = (0usize, 0usize);
    let (mut star_p, mut star_t) = (None, 0usize);
    while ti < t.len() {
        if pi < p.len() && (p[pi] == '?' || p[pi] == t[ti]) {
            pi += 1;
            ti += 1;
        } else if pi < p.len() && p[pi] == '*' {
            star_p = Some(pi);
            pi += 1;
            star_t = ti;
        } else if let Some(sp) = star_p {
            pi = sp + 1;
            star_t += 1;
            ti = star_t;
        } else {
            return false;
        }
    }
    while pi < p.len() && p[pi] == '*' {
        pi += 1;
    }
    pi == p.len()
}

/// Decode an 8-byte IBM System/360 Excess-64 real number (GDSII `REAL8`).
fn decode_gds_real8(bytes: &[u8]) -> f64 {
    if bytes.len() < 8 || bytes.iter().all(|&b| b == 0) {
        return 0.0;
    }
    let sign = if (bytes[0] & 0x80) != 0 { -1.0 } else { 1.0 };
    let exp = i32::from(bytes[0] & 0x7F) - 64;
    let mut mantissa = 0u64;
    for &b in &bytes[1..8] {
        mantissa = (mantissa << 8) | u64::from(b);
    }
    let frac = (mantissa as f64) / ((1u64 << 56) as f64);
    sign * frac * 16.0f64.powi(exp)
}

fn read_i16(b: &[u8]) -> i16 {
    i16::from_be_bytes([b[0], b[1]])
}

fn read_i32(b: &[u8]) -> i32 {
    i32::from_be_bytes([b[0], b[1], b[2], b[3]])
}

fn decode_gds_str(b: &[u8]) -> String {
    let trimmed = b
        .iter()
        .rposition(|&c| c != 0)
        .map_or(&b[..0], |p| &b[..=p]);
    String::from_utf8_lossy(trimmed).into_owned()
}

/// Read a `.gds` or `.gds.gz` file from disk into a [`GdsLibrary`].
///
/// # Errors
/// Returns [`GdsError`] on I/O failure, size overflow, or malformed GDSII records.
pub fn read_gds_file(path: &Path) -> Result<GdsLibrary> {
    read_gds_file_bounded(path, MAX_GDS_BYTES, MAX_FLATTENED_SHAPES)
}

pub(crate) fn read_gds_file_bounded(
    path: &Path,
    max_bytes: usize,
    max_shapes: usize,
) -> Result<GdsLibrary> {
    let max_bytes = max_bytes.min(MAX_GDS_BYTES);
    let mut raw = BufReader::new(fs::File::open(path)?);
    let gzipped = raw.fill_buf()?.starts_with(&[0x1f, 0x8b]);
    let mut data = Vec::new();
    let take = max_bytes as u64 + 1;
    if gzipped {
        GzDecoder::new(raw).take(take).read_to_end(&mut data)?;
    } else {
        raw.take(take).read_to_end(&mut data)?;
    }
    if data.len() > max_bytes {
        return Err(GdsError::Budget("GDS input byte limit".into()));
    }
    parse_gds_bytes_bounded(&data, max_shapes)
}

/// Parse an in-memory GDSII byte stream into a [`GdsLibrary`].
///
/// # Errors
/// Returns a coded error for malformed GDS, unsupported transforms or oversized input.
pub fn parse_gds_bytes(data: &[u8]) -> Result<GdsLibrary> {
    if data.len() > MAX_GDS_BYTES {
        return Err(GdsError::Budget("GDS input byte limit".into()));
    }
    parse_gds_bytes_bounded(data, MAX_FLATTENED_SHAPES)
}

fn parse_gds_bytes_bounded(data: &[u8], max_shapes: usize) -> Result<GdsLibrary> {
    let mut pos = 0usize;
    let mut dbu_per_um = 1000.0f64;
    let mut cells: BTreeMap<String, GdsCell> = BTreeMap::new();
    let mut cur_cell: Option<GdsCell> = None;
    let mut ended = false;
    let mut shapes = 0usize;
    let mut polygon_work = 0usize;

    #[derive(Clone, Copy, PartialEq, Eq)]
    enum ElemKind {
        None,
        Boundary,
        Box,
        Path,
        Text,
        Sref,
        Aref,
    }
    let mut elem = ElemKind::None;
    let mut layer = 0i16;
    let mut datatype = 0i16;
    let mut width = 0i64;
    let mut pathtype = 0i16;
    let mut bgnextn = 0i64;
    let mut endextn = 0i64;
    let mut strans = 0u16;
    let mut angle = 0.0f64;
    let mut magnification = 1.0;
    let mut cols = 1u32;
    let mut rows = 1u32;
    let mut sname = String::new();
    let mut text_str = String::new();
    let mut xy: Vec<[i64; 2]> = Vec::new();

    while pos + 4 <= data.len() {
        let rec_len = u16::from_be_bytes([data[pos], data[pos + 1]]) as usize;
        let rec_type = u16::from_be_bytes([data[pos + 2], data[pos + 3]]);
        if rec_len < 4 || !rec_len.is_multiple_of(2) || pos + rec_len > data.len() {
            return Err(GdsError::Invalid(format!(
                "invalid GDSII record length {rec_len} at offset {pos}"
            )));
        }
        let payload = &data[pos + 4..pos + rec_len];
        pos += rec_len;

        match rec_type {
            REC_UNITS if payload.len() >= 16 => {
                let dbu_meters = decode_gds_real8(&payload[8..16]);
                let dbu = 1e-6 / dbu_meters;
                if !(1.0..=1.0e9).contains(&dbu) {
                    return Err(GdsError::Invalid("invalid GDS database unit".into()));
                }
                // Canonical integer DBU scales can carry GDS REAL8 roundoff.
                dbu_per_um = if (dbu - dbu.round()).abs() <= dbu * 1.0e-12 {
                    dbu.round()
                } else {
                    dbu
                };
            }
            REC_ENDLIB => {
                ended = true;
                break;
            }
            REC_BGNSTR => {
                cur_cell = Some(GdsCell::default());
            }
            REC_STRNAME => {
                if let Some(cell) = cur_cell.as_mut() {
                    cell.name = decode_gds_str(payload);
                }
            }
            REC_ENDSTR => {
                let cell = cur_cell
                    .take()
                    .ok_or_else(|| GdsError::Invalid("unmatched ENDSTR".into()))?;
                if cell.name.is_empty() || cells.contains_key(&cell.name) {
                    return Err(GdsError::Invalid(
                        "empty or duplicate GDS structure name".into(),
                    ));
                }
                cells.insert(cell.name.clone(), cell);
            }
            REC_BOUNDARY | REC_BOX | REC_PATH | REC_TEXT | REC_SREF | REC_AREF => {
                elem = match rec_type {
                    REC_BOUNDARY => ElemKind::Boundary,
                    REC_BOX => ElemKind::Box,
                    REC_PATH => ElemKind::Path,
                    REC_TEXT => ElemKind::Text,
                    REC_SREF => ElemKind::Sref,
                    REC_AREF => ElemKind::Aref,
                    _ => ElemKind::None,
                };
                layer = 0;
                datatype = 0;
                width = 0;
                pathtype = 0;
                bgnextn = 0;
                endextn = 0;
                strans = 0;
                angle = 0.0;
                magnification = 1.0;
                cols = 1;
                rows = 1;
                sname.clear();
                text_str.clear();
                xy.clear();
            }
            REC_LAYER if payload.len() >= 2 => layer = read_i16(payload),
            REC_DATATYPE | REC_TEXTTYPE | REC_BOXTYPE if payload.len() >= 2 => {
                datatype = read_i16(payload);
            }
            REC_WIDTH if payload.len() >= 4 => width = i64::from(read_i32(payload)).abs(),
            REC_PATHTYPE if payload.len() >= 2 => pathtype = read_i16(payload),
            REC_BGNEXTN if payload.len() >= 4 => bgnextn = i64::from(read_i32(payload)),
            REC_ENDEXTN if payload.len() >= 4 => endextn = i64::from(read_i32(payload)),
            REC_STRANS if payload.len() >= 2 => {
                strans = u16::from_be_bytes([payload[0], payload[1]]);
            }
            REC_MAG if payload.len() == 8 => magnification = decode_gds_real8(payload),
            REC_ANGLE if payload.len() >= 8 => angle = decode_gds_real8(payload),
            REC_COLROW if payload.len() >= 4 => {
                let dims = (read_i16(&payload[0..2]), read_i16(&payload[2..4]));
                if dims.0 <= 0 || dims.1 <= 0 {
                    return Err(GdsError::Invalid("invalid GDS array dimensions".into()));
                }
                (cols, rows) = (dims.0 as u32, dims.1 as u32);
            }
            REC_SNAME => sname = decode_gds_str(payload),
            REC_STRING => text_str = decode_gds_str(payload),
            REC_XY => {
                let (xy_records, trailing) = payload.as_chunks::<8>();
                if !trailing.is_empty() {
                    return Err(GdsError::Invalid("truncated GDS coordinate".into()));
                }
                for chunk in xy_records {
                    let x = i64::from(read_i32(&chunk[0..4]));
                    let y = i64::from(read_i32(&chunk[4..8]));
                    xy.push([x, y]);
                }
            }
            REC_ENDEL => {
                if matches!(elem, ElemKind::Sref | ElemKind::Aref)
                    && (strans & 0x0006 != 0
                        || magnification != 1.0
                        || angle.rem_euclid(90.0) != 0.0
                        || sname.is_empty()
                        || xy.len() != if elem == ElemKind::Sref { 1 } else { 3 })
                {
                    return Err(GdsError::Invalid(
                        "unsupported or incomplete GDS reference transform".into(),
                    ));
                }
                if let Some(cell) = cur_cell.as_mut() {
                    let lp = GdsLayerPair::new(layer, datatype);
                    match elem {
                        ElemKind::Boundary | ElemKind::Box => {
                            polygon_work =
                                polygon_work.saturating_add(xy.len().saturating_mul(xy.len()));
                            if polygon_work > 200_000_000 {
                                return Err(GdsError::Budget(
                                    "GDS polygon decomposition work".into(),
                                ));
                            }
                            let rects = polygon_to_rects(&xy);
                            shapes = admit_parsed_shapes(shapes, rects.len(), max_shapes)?;
                            if !rects.is_empty() {
                                cell.shapes.entry(lp).or_default().extend(rects);
                            }
                        }
                        ElemKind::Path => {
                            let rects = path_to_rects(&xy, width, pathtype, bgnextn, endextn);
                            shapes = admit_parsed_shapes(shapes, rects.len(), max_shapes)?;
                            if !rects.is_empty() {
                                cell.shapes.entry(lp).or_default().extend(rects);
                            }
                        }
                        ElemKind::Text => {
                            if let Some(&at) = xy.first() {
                                if !text_str.is_empty() {
                                    cell.labels.push(GdsLabel {
                                        layer: lp,
                                        at,
                                        text: text_str.clone(),
                                        is_top: false,
                                    });
                                }
                            }
                        }
                        ElemKind::Sref => {
                            if let Some(&origin) = xy.first() {
                                cell.refs.push(GdsRef {
                                    cell_name: sname.clone(),
                                    reflect_x: (strans & 0x8000) != 0,
                                    angle_deg: angle,
                                    origin,
                                    array: None,
                                });
                            }
                        }
                        ElemKind::Aref => {
                            if xy.len() >= 3 {
                                let origin = xy[0];
                                let col_end = xy[1];
                                let row_end = xy[2];
                                for axis in 0..2 {
                                    if (col_end[axis] - origin[axis]) % i64::from(cols) != 0
                                        || (row_end[axis] - origin[axis]) % i64::from(rows) != 0
                                    {
                                        return Err(GdsError::Invalid(
                                            "nonintegral GDS array pitch in DBU".into(),
                                        ));
                                    }
                                }
                                let cstep = [
                                    (col_end[0] - origin[0]) / i64::from(cols),
                                    (col_end[1] - origin[1]) / i64::from(cols),
                                ];
                                let rstep = [
                                    (row_end[0] - origin[0]) / i64::from(rows),
                                    (row_end[1] - origin[1]) / i64::from(rows),
                                ];
                                cell.refs.push(GdsRef {
                                    cell_name: sname.clone(),
                                    reflect_x: (strans & 0x8000) != 0,
                                    angle_deg: angle,
                                    origin,
                                    array: Some((cols, rows, cstep, rstep)),
                                });
                            }
                        }
                        ElemKind::None => {}
                    }
                }
                elem = ElemKind::None;
            }
            _ => {}
        }
    }

    if !ended || cur_cell.is_some() {
        return Err(GdsError::Invalid("truncated GDS library".into()));
    }
    Ok(GdsLibrary { dbu_per_um, cells })
}

fn admit_parsed_shapes(count: usize, added: usize, limit: usize) -> Result<usize> {
    count
        .checked_add(added)
        .filter(|&n| n <= limit)
        .ok_or_else(|| GdsError::Budget("GDS input shape count".into()))
}

impl GdsLibrary {
    /// Identify unreferenced top-level cell names in deterministic order.
    #[must_use]
    pub fn top_cells(&self) -> Vec<String> {
        let mut referenced: HashSet<&str> = HashSet::new();
        for cell in self.cells.values() {
            for r in &cell.refs {
                referenced.insert(r.cell_name.as_str());
            }
        }
        self.cells
            .keys()
            .filter(|name| {
                !referenced.contains(name.as_str()) && name.as_str() != "$$$CONTEXT_INFO$$$"
            })
            .cloned()
            .collect()
    }

    /// Flatten `top_cell` (or the sole top cell if `None`) with cycle checks and `--cut` rules.
    ///
    /// # Errors
    /// Returns [`GdsError`] if cell is missing, cyclic, or exceeds shape budget.
    pub fn flatten(
        &self,
        top_cell: Option<&str>,
        cut_rules: &[CutRule],
    ) -> Result<FlattenedLayout> {
        let top_name = match top_cell {
            Some(name) => {
                if !self.cells.contains_key(name) {
                    return Err(GdsError::CellNotFound(name.to_owned()));
                }
                name.to_owned()
            }
            None => {
                let tops = self.top_cells();
                if let Some(first) = tops.first() {
                    first.clone()
                } else if let Some(first) = self.cells.keys().next() {
                    first.clone()
                } else {
                    return Err(GdsError::Invalid("GDS library contains no cells".into()));
                }
            }
        };

        let mut layers: BTreeMap<GdsLayerPair, Vec<Rect>> = BTreeMap::new();
        let mut labels: Vec<GdsLabel> = Vec::new();
        let mut cut_instances: Vec<CutInstance> = Vec::new();
        let mut cut_masters: HashMap<String, CutMaster> = HashMap::new();
        let mut stack: Vec<String> = Vec::new();
        let mut raw_shape_count = 0usize;

        self.flatten_rec(
            &top_name,
            Transform::IDENTITY,
            0,
            cut_rules,
            &mut stack,
            &mut layers,
            &mut labels,
            &mut cut_instances,
            &mut cut_masters,
            &mut raw_shape_count,
        )?;

        let mut bbox: Option<Rect> = None;
        for rects in layers.values() {
            for &r in rects {
                bbox = Some(bbox.map_or(r, |b| b.union(r)));
            }
        }

        Ok(FlattenedLayout {
            top_cell: top_name,
            dbu_per_um: self.dbu_per_um,
            layers,
            labels,
            cut_instances,
            bbox,
            raw_shape_count,
        })
    }

    /// Add the extent of a cell and all its children to `known`.
    fn measure_cell<'a>(
        &'a self,
        name: &'a str,
        stack: &mut Vec<&'a str>,
        known: &mut HashMap<&'a str, CellExtent>,
    ) -> Result<()> {
        if known.contains_key(name) {
            return Ok(());
        }
        if stack.len() > MAX_HIERARCHY_DEPTH {
            return Err(GdsError::Budget("GDS hierarchy depth exceeded".into()));
        }
        if stack.contains(&name) {
            return Err(GdsError::HierarchyCycle(name.to_owned()));
        }
        let mut extent = CellExtent::default();
        // An unresolved external cell reference is treated as an empty box.
        if let Some(cell) = self.cells.get(name) {
            stack.push(name);
            for (&layer, rects) in &cell.shapes {
                extent.shapes = extent.shapes.saturating_add(rects.len());
                for &rect in rects {
                    extent.cover(layer, rect);
                }
            }
            for r in &cell.refs {
                self.measure_cell(&r.cell_name, stack, known)?;
                let child = &known[r.cell_name.as_str()];
                let (cols, rows, cstep, rstep) = r.array.unwrap_or((1, 1, [0; 2], [0; 2]));
                if cols == 0 || rows == 0 {
                    continue;
                }
                let placed = (cols as usize).saturating_mul(rows as usize);
                extent.shapes = extent
                    .shapes
                    .saturating_add(child.shapes.saturating_mul(placed));
                // The corner elements bound the whole array.
                let corners = [(0, 0), (cols - 1, 0), (0, rows - 1), (cols - 1, rows - 1)];
                let corners = if placed > 1 {
                    &corners[..]
                } else {
                    &corners[..1]
                };
                for &(col, row) in corners {
                    let at = array_origin(r.origin, col, row, cstep, rstep);
                    let tr = Transform::from_gds(r.reflect_x, r.angle_deg, at);
                    for (&layer, &rect) in &child.bounds {
                        extent.cover(layer, tr.apply_rect(rect));
                    }
                }
            }
            stack.pop();
        }
        known.insert(name, extent);
        Ok(())
    }

    fn flatten_rec(
        &self,
        name: &str,
        tr: Transform,
        depth: usize,
        cut_rules: &[CutRule],
        stack: &mut Vec<String>,
        layers: &mut BTreeMap<GdsLayerPair, Vec<Rect>>,
        labels: &mut Vec<GdsLabel>,
        cut_instances: &mut Vec<CutInstance>,
        cut_masters: &mut HashMap<String, CutMaster>,
        raw_shape_count: &mut usize,
    ) -> Result<()> {
        if depth > MAX_HIERARCHY_DEPTH {
            return Err(GdsError::Budget("GDS hierarchy depth exceeded".into()));
        }
        if stack.iter().any(|s| s == name) {
            return Err(GdsError::HierarchyCycle(name.to_owned()));
        }
        let Some(cell) = self.cells.get(name) else {
            return Ok(()); // Unresolved external cell reference treated as empty box.
        };
        stack.push(name.to_owned());

        let is_top = depth == 0;
        for (&lp, rects) in &cell.shapes {
            *raw_shape_count = raw_shape_count.saturating_add(rects.len());
            if *raw_shape_count > MAX_FLATTENED_SHAPES {
                return Err(GdsError::Budget(
                    "flattened GDS shape count exceeded budget".into(),
                ));
            }
            let dst = layers.entry(lp).or_default();
            dst.reserve(rects.len());
            for &r in rects {
                dst.push(tr.apply_rect(r));
            }
        }
        for lbl in &cell.labels {
            labels.push(GdsLabel {
                layer: lbl.layer,
                at: tr.apply_point(lbl.at),
                text: lbl.text.clone(),
                is_top,
            });
        }

        for r in &cell.refs {
            let cut_match = cut_rules.iter().find(|rule| rule.matches(&r.cell_name));
            if let Some((cols, rows, cstep, rstep)) = r.array {
                let total = (cols as usize).saturating_mul(rows as usize);
                if total > 1_000_000 {
                    return Err(GdsError::Budget("AREF instance count exceeds cap".into()));
                }
                for row in 0..rows {
                    for col in 0..cols {
                        let at = array_origin(r.origin, col, row, cstep, rstep);
                        let child_tr =
                            tr.compose(Transform::from_gds(r.reflect_x, r.angle_deg, at));
                        if let Some(rule) = cut_match {
                            self.record_cut(
                                &r.cell_name,
                                rule,
                                child_tr,
                                cut_instances,
                                cut_masters,
                            )?;
                        } else {
                            self.flatten_rec(
                                &r.cell_name,
                                child_tr,
                                depth + 1,
                                cut_rules,
                                stack,
                                layers,
                                labels,
                                cut_instances,
                                cut_masters,
                                raw_shape_count,
                            )?;
                        }
                    }
                }
            } else {
                let child_tr = tr.compose(Transform::from_gds(r.reflect_x, r.angle_deg, r.origin));
                if let Some(rule) = cut_match {
                    self.record_cut(&r.cell_name, rule, child_tr, cut_instances, cut_masters)?;
                } else {
                    self.flatten_rec(
                        &r.cell_name,
                        child_tr,
                        depth + 1,
                        cut_rules,
                        stack,
                        layers,
                        labels,
                        cut_instances,
                        cut_masters,
                        raw_shape_count,
                    )?;
                }
            }
        }

        stack.pop();
        Ok(())
    }

    fn cut_master(&self, cell_name: &str) -> Result<CutMaster> {
        let mut known = HashMap::new();
        self.measure_cell(cell_name, &mut Vec::new(), &mut known)?;
        let extent = known.remove(cell_name).unwrap_or_default();
        let mut pin_shapes = Vec::new();
        if let Some(cell) = self.cells.get(cell_name) {
            let mut pins: Vec<[i64; 2]> = cell
                .labels
                .iter()
                .filter(|l| !l.text.trim().is_empty())
                .map(|l| l.at)
                .collect();
            pins.sort_unstable();
            for (&layer, rects) in &cell.shapes {
                pin_shapes.extend(rects.iter().filter_map(|&rect| {
                    let first = pins.partition_point(|at| at[0] < rect.lx);
                    pins[first..]
                        .iter()
                        .take_while(|at| at[0] <= rect.ux)
                        .any(|&at| rect.contains_point(at))
                        .then_some((layer, rect))
                }));
            }
        }
        Ok(CutMaster {
            instances: 0,
            extent,
            pin_shapes,
        })
    }

    fn record_cut(
        &self,
        cell_name: &str,
        rule: &CutRule,
        tr: Transform,
        cut_instances: &mut Vec<CutInstance>,
        cut_masters: &mut HashMap<String, CutMaster>,
    ) -> Result<()> {
        let master = match cut_masters.entry(cell_name.to_owned()) {
            Entry::Occupied(known) => known.into_mut(),
            Entry::Vacant(first) => first.insert(self.cut_master(cell_name)?),
        };
        master.instances += 1;
        let prefix = match (&rule.prefix, master.instances) {
            (Some(p), 1) => p.clone(),
            (Some(p), count) => format!("{p}_{count}"),
            (None, count) => format!("{cell_name}_{count}"),
        };
        let layer_bounds: BTreeMap<_, _> = master
            .extent
            .bounds
            .iter()
            .map(|(&layer, &rect)| (layer, tr.apply_rect(rect)))
            .collect();
        let bbox = layer_bounds
            .values()
            .copied()
            .reduce(Rect::union)
            .unwrap_or(Rect::new(tr.tx, tr.ty, tr.tx, tr.ty));
        let pin_labels = self
            .cells
            .get(cell_name)
            .map(|c| {
                c.labels
                    .iter()
                    .map(|l| GdsLabel {
                        layer: l.layer,
                        at: tr.apply_point(l.at),
                        text: l.text.clone(),
                        is_top: false,
                    })
                    .collect()
            })
            .unwrap_or_default();
        cut_instances.push(CutInstance {
            cell_name: cell_name.to_owned(),
            prefix,
            bbox,
            pin_labels,
            excluded_shapes: master.extent.shapes,
            layer_bounds,
            pin_shapes: master
                .pin_shapes
                .iter()
                .map(|&(layer, rect)| (layer, tr.apply_rect(rect)))
                .collect(),
        });
        Ok(())
    }
}

/// Origin of one element of an `AREF`.
fn array_origin(
    origin: [i64; 2],
    col: u32,
    row: u32,
    col_step: [i64; 2],
    row_step: [i64; 2],
) -> [i64; 2] {
    [0, 1].map(|axis| {
        origin[axis] + i64::from(col) * col_step[axis] + i64::from(row) * row_step[axis]
    })
}

/// Write a simple GDSII binary stream from a list of cells (useful for canonical tests
/// and exporting test structures for external Magic/KPEX oracle verification).
#[must_use]
pub fn encode_gds_bytes(dbu_per_um: f64, cells: &[GdsCell]) -> Vec<u8> {
    let mut out = Vec::new();
    let push_rec = |buf: &mut Vec<u8>, rec: u16, payload: &[u8]| {
        let len = (4 + payload.len()) as u16;
        buf.extend_from_slice(&len.to_be_bytes());
        buf.extend_from_slice(&rec.to_be_bytes());
        buf.extend_from_slice(payload);
    };
    let encode_real8 = |val: f64| -> [u8; 8] {
        if val == 0.0 {
            return [0u8; 8];
        }
        let sign = if val < 0.0 { 0x80u8 } else { 0u8 };
        let mut v = val.abs();
        let mut exp = 64i32;
        while v >= 1.0 {
            v /= 16.0;
            exp += 1;
        }
        while v < 1.0 / 16.0 {
            v *= 16.0;
            exp -= 1;
        }
        let mant = (v * ((1u64 << 56) as f64)).round() as u64;
        let mut b = [0u8; 8];
        b[0] = sign | ((exp as u8) & 0x7F);
        for i in 0..7 {
            b[7 - i] = ((mant >> (i * 8)) & 0xFF) as u8;
        }
        b
    };

    // HEADER (v600)
    push_rec(&mut out, 0x0002, &600i16.to_be_bytes());
    // BGNLIB
    push_rec(&mut out, 0x0102, &[0u8; 24]);
    // LIBNAME
    push_rec(&mut out, 0x0206, b"RUSTRCX\0");
    // UNITS: user unit (1/dbu_per_um), dbu in meters (1e-6/dbu_per_um)
    let mut units = [0u8; 16];
    units[0..8].copy_from_slice(&encode_real8(1.0 / dbu_per_um));
    units[8..16].copy_from_slice(&encode_real8(1e-6 / dbu_per_um));
    push_rec(&mut out, REC_UNITS, &units);

    for cell in cells {
        push_rec(&mut out, REC_BGNSTR, &[0u8; 24]);
        let mut name = cell.name.as_bytes().to_vec();
        if name.len() % 2 == 1 {
            name.push(0);
        }
        push_rec(&mut out, REC_STRNAME, &name);

        for (&lp, rects) in &cell.shapes {
            for &r in rects {
                push_rec(&mut out, REC_BOUNDARY, &[]);
                push_rec(&mut out, REC_LAYER, &lp.layer.to_be_bytes());
                push_rec(&mut out, REC_DATATYPE, &lp.datatype.to_be_bytes());
                let pts = [
                    [r.lx, r.ly],
                    [r.ux, r.ly],
                    [r.ux, r.uy],
                    [r.lx, r.uy],
                    [r.lx, r.ly],
                ];
                let mut xy = Vec::with_capacity(40);
                for p in pts {
                    xy.extend_from_slice(&(p[0] as i32).to_be_bytes());
                    xy.extend_from_slice(&(p[1] as i32).to_be_bytes());
                }
                push_rec(&mut out, REC_XY, &xy);
                push_rec(&mut out, REC_ENDEL, &[]);
            }
        }
        for lbl in &cell.labels {
            push_rec(&mut out, REC_TEXT, &[]);
            push_rec(&mut out, REC_LAYER, &lbl.layer.layer.to_be_bytes());
            push_rec(&mut out, REC_TEXTTYPE, &lbl.layer.datatype.to_be_bytes());
            let mut xy = Vec::with_capacity(8);
            xy.extend_from_slice(&(lbl.at[0] as i32).to_be_bytes());
            xy.extend_from_slice(&(lbl.at[1] as i32).to_be_bytes());
            push_rec(&mut out, REC_XY, &xy);
            let mut s = lbl.text.as_bytes().to_vec();
            if s.len() % 2 == 1 {
                s.push(0);
            }
            push_rec(&mut out, REC_STRING, &s);
            push_rec(&mut out, REC_ENDEL, &[]);
        }
        for r in &cell.refs {
            if r.array.is_some() {
                continue;
            }
            push_rec(&mut out, REC_SREF, &[]);
            let mut sn = r.cell_name.as_bytes().to_vec();
            if sn.len() % 2 == 1 {
                sn.push(0);
            }
            push_rec(&mut out, REC_SNAME, &sn);
            if r.reflect_x || r.angle_deg != 0.0 {
                let flags: u16 = if r.reflect_x { 0x8000 } else { 0 };
                push_rec(&mut out, REC_STRANS, &flags.to_be_bytes());
                if r.angle_deg != 0.0 {
                    push_rec(&mut out, REC_ANGLE, &encode_real8(r.angle_deg));
                }
            }
            let mut xy = Vec::with_capacity(8);
            xy.extend_from_slice(&(r.origin[0] as i32).to_be_bytes());
            xy.extend_from_slice(&(r.origin[1] as i32).to_be_bytes());
            push_rec(&mut out, REC_XY, &xy);
            push_rec(&mut out, REC_ENDEL, &[]);
        }
        push_rec(&mut out, REC_ENDSTR, &[]);
    }
    push_rec(&mut out, REC_ENDLIB, &[]);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trips_gds_encode_decode_and_flattens() {
        let mut cell = GdsCell {
            name: "top_test".into(),
            ..GdsCell::default()
        };
        cell.shapes
            .entry(GdsLayerPair::new(8, 0))
            .or_default()
            .push(Rect::new(0, 0, 10_000, 200));
        cell.labels.push(GdsLabel {
            layer: GdsLayerPair::new(8, 1),
            at: [500, 100],
            text: "SIG_A".into(),
            is_top: true,
        });
        let bytes = encode_gds_bytes(1000.0, &[cell]);
        let lib = parse_gds_bytes(&bytes).expect("parse gds");
        assert!((lib.dbu_per_um - 1000.0).abs() < 1e-6);
        let flat = lib.flatten(None, &[]).expect("flatten");
        assert_eq!(flat.top_cell, "top_test");
        assert_eq!(
            flat.layers[&GdsLayerPair::new(8, 0)],
            vec![Rect::new(0, 0, 10_000, 200)]
        );
        assert_eq!(flat.labels.len(), 1);
        assert_eq!(flat.labels[0].text, "SIG_A");
    }
}
