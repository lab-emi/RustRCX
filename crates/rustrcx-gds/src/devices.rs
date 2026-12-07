//! Clean-room device recognition directly from GDSII derived layers and
//! extracted nets: MOSFETs (W/L/AS/AD/PS/PD/NF/bulk), MIM caps, and poly resistors.

mod extended;

use crate::bulk::{BulkCheckIssue, BulkCheckKind, Rail, center, rail};
use crate::connectivity::ConnectedLayout;
use crate::poly::intersect_rects;
use crate::spatial::RectIndex;
use rustc_hash::FxHashMap;
use rustrcx_core::geom::Rect;
use rustrcx_formats::spice::SpiceDevice;
use rustrcx_profile::ProcessStack;

/// Recognized device terminal attachment point for distributed RC extraction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DeviceTerminal {
    /// Index into [`ExtractedDevices::devices`].
    pub device_idx: usize,
    /// Pin slot on the device (`0` = drain/pos, `1` = gate/neg, `2` = source).
    pub pin_idx: u8,
    pub layer: usize,
    pub shape_id: u32,
    pub net: u32,
    pub rect: Rect,
}

/// Narrow boundary strip on `diff` immediately adjacent to `gate`, representing
/// the physical MOSFET source/drain channel edge without eclipsing contact landing pads.
fn channel_edge_strip(diff: Rect, gate: Rect) -> Rect {
    let min_strip = 10i64;
    if diff.ux == gate.lx {
        let thick = (diff.width() / 5).clamp(min_strip, 40).min(diff.width());
        let ly = diff.ly.max(gate.ly);
        let uy = diff.uy.min(gate.uy);
        Rect::new(diff.ux - thick, ly.min(uy), diff.ux, uy.max(ly + 1))
    } else if diff.lx == gate.ux {
        let thick = (diff.width() / 5).clamp(min_strip, 40).min(diff.width());
        let ly = diff.ly.max(gate.ly);
        let uy = diff.uy.min(gate.uy);
        Rect::new(diff.lx, ly.min(uy), diff.lx + thick, uy.max(ly + 1))
    } else if diff.uy == gate.ly {
        let thick = (diff.height() / 5).clamp(min_strip, 40).min(diff.height());
        let lx = diff.lx.max(gate.lx);
        let ux = diff.ux.min(gate.ux);
        Rect::new(lx.min(ux), diff.uy - thick, ux.max(lx + 1), diff.uy)
    } else if diff.ly == gate.uy {
        let thick = (diff.height() / 5).clamp(min_strip, 40).min(diff.height());
        let lx = diff.lx.max(gate.lx);
        let ux = diff.ux.min(gate.ux);
        Rect::new(lx.min(ux), diff.ly, ux.max(lx + 1), diff.ly + thick)
    } else {
        diff
    }
}

/// Extracted devices and their exact physical contact patches.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ExtractedDevices {
    pub devices: Vec<SpiceDevice>,
    pub terminals: Vec<DeviceTerminal>,
    /// Device body geometry in GDS DBU, indexed like `devices`.
    pub bounds: Vec<Rect>,
    pub mosfet_count: usize,
    pub nmos_count: usize,
    pub pmos_count: usize,
    pub bipolar_count: usize,
    pub moscap_count: usize,
    pub varactor_count: usize,
    pub diode_count: usize,
    pub bulk_issues: Vec<BulkCheckIssue>,
    pub mim_cap_count: usize,
    pub resistor_count: usize,
}

/// Cached channel geometry in design DBU. Global stitching verifies the
/// terminal footprints before using master parameters.
#[derive(Clone, Copy)]
pub(crate) struct MosSeed {
    pub sides: [Rect; 2],
    pub w_um: f64,
    pub l_um: f64,
}

impl ExtractedDevices {
    /// A device's representative coordinate in the original GDS DBU.
    #[must_use]
    pub fn at_dbu(&self, index: usize) -> Option<[i64; 2]> {
        self.bounds.get(index).copied().map(center)
    }
}

/// Recognize drawn devices on the connected layout.
#[must_use]
pub fn extract_devices(layout: &ConnectedLayout, stack: &ProcessStack) -> ExtractedDevices {
    extract_with_mos_cache(layout, stack, &FxHashMap::default(), &mut |_, _| {})
}

pub(crate) fn extract_with_mos_cache(
    layout: &ConnectedLayout,
    stack: &ProcessStack,
    seeds: &FxHashMap<Rect, MosSeed>,
    record_match: &mut impl FnMut(Rect, bool),
) -> ExtractedDevices {
    let mut out = ExtractedDevices {
        bulk_issues: layout.wells.issues.clone(),
        ..ExtractedDevices::default()
    };
    let mut reported_bulk = vec![false; layout.wells.regions.len()];
    let caps = extended::find_caps(layout, stack);
    let dbu = layout.dbu_per_um;
    let inv_dbu = 1.0 / dbu;
    let inv_dbu2 = inv_dbu * inv_dbu;
    let rules = &stack.devices;

    let net_name = |nid: u32| layout.nets[nid as usize].name.clone();

    // 1. MOSFET extraction from `gate_rects = poly & diff \ poly_res`.
    if let (Some(diff_layer), Some(poly_layer)) = (rules.diff_layer, rules.poly_layer) {
        if !layout.gate_rects.is_empty()
            && diff_layer < layout.shapes_by_layer.len()
            && poly_layer < layout.shapes_by_layer.len()
        {
            let diff_pairs = layout.shapes_by_layer[diff_layer]
                .iter()
                .map(|&id| (id, layout.shapes[id as usize].rect));
            let poly_pairs = layout.shapes_by_layer[poly_layer]
                .iter()
                .map(|&id| (id, layout.shapes[id as usize].rect));
            let diff_grid = RectIndex::new(diff_pairs);
            let poly_grid = RectIndex::new(poly_pairs);

            // Track total area/perimeter of each diffusion shape so multi-finger S/D splits cleanly.
            let mut diff_finger_count = vec![0u32; layout.shapes.len()];
            struct RawMos {
                is_pmos: bool,
                is_hv: bool,
                is_hvt: bool,
                gate_shape: u32,
                gate_net: u32,
                sd1_shape: u32,
                sd1_net: u32,
                sd2_shape: u32,
                sd2_net: u32,
                gate_rect: Rect,
                w_um: f64,
                l_um: f64,
            }

            let index = |rects: &[Rect]| {
                RectIndex::new(rects.iter().enumerate().map(|(i, &r)| (i as u32, r)))
            };
            let well_index = index(&layout.nwell_rects);
            let implant_index = index(&layout.p_implant_rects);
            let hv_index = index(&layout.hv_marker_rects);
            let hvt_index = index(&layout.hvt_rects);
            let guard_index = index(&layout.cap_guards);
            let mut raw_mos: Vec<RawMos> = Vec::with_capacity(layout.gate_rects.len());
            let mut hits = Vec::new();
            let mut left = Vec::new();
            let mut right = Vec::new();
            let mut bottom = Vec::new();
            let mut top = Vec::new();
            let merged_span = |spans: &mut Vec<(i64, i64)>| -> i64 {
                if spans.is_empty() {
                    return 0;
                }
                spans.sort_unstable();
                let mut total = 0i64;
                let mut cur = spans[0];
                for &(lo, hi) in &spans[1..] {
                    if lo <= cur.1 {
                        cur.1 = cur.1.max(hi);
                    } else {
                        total += cur.1 - cur.0;
                        cur = (lo, hi);
                    }
                }
                total + (cur.1 - cur.0)
            };
            let mut span_buf = Vec::new();

            for &gate in &layout.gate_rects {
                if !gate.has_area()
                    || caps.contains_key(&gate)
                    || crate::bulk::indexed_overlap(&guard_index, &layout.cap_guards, gate)
                {
                    continue;
                }
                // Find touching poly shape (gives gate net).
                poly_grid.query(gate, &mut hits);
                let gate_shape = hits
                    .iter()
                    .copied()
                    .find(|&id| layout.shapes[id as usize].rect.overlaps(gate));
                let Some(gate_shape) = gate_shape else {
                    continue;
                };
                let gate_net = layout.shapes[gate_shape as usize].net;

                // A cached channel with exactly its two diffusion footprints
                // can be instantiated without resolving candidate edge pairs.
                diff_grid.query(gate, &mut hits);
                hits.retain(|&id| {
                    let r = layout.shapes[id as usize].rect;
                    !r.overlaps(gate)
                        && (r.ux.min(gate.ux) > r.lx.max(gate.lx)
                            || r.uy.min(gate.uy) > r.ly.max(gate.ly))
                });
                let cached = seeds.get(&gate).filter(|seed| {
                    if let &[a, b] = hits.as_slice() {
                        let (a, b) = (
                            layout.shapes[a as usize].rect,
                            layout.shapes[b as usize].rect,
                        );
                        [a, b] == seed.sides || [b, a] == seed.sides
                    } else {
                        false
                    }
                });
                let (sd1_shape, sd2_shape, w_um, l_um) = if let Some(seed) = cached {
                    (hits[0], hits[1], seed.w_um, seed.l_um)
                } else {
                    left.clear();
                    right.clear();
                    bottom.clear();
                    top.clear();
                    for &did in &hits {
                        let dr = layout.shapes[did as usize].rect;
                        let y_lo = dr.ly.max(gate.ly);
                        let y_hi = dr.uy.min(gate.uy);
                        let x_lo = dr.lx.max(gate.lx);
                        let x_hi = dr.ux.min(gate.ux);
                        if y_hi > y_lo && dr.ux == gate.lx {
                            left.push((did, y_lo, y_hi));
                        } else if y_hi > y_lo && dr.lx == gate.ux {
                            right.push((did, y_lo, y_hi));
                        } else if x_hi > x_lo && dr.uy == gate.ly {
                            bottom.push((did, x_lo, x_hi));
                        } else if x_hi > x_lo && dr.ly == gate.uy {
                            top.push((did, x_lo, x_hi));
                        }
                    }
                    let (a, b, w, l) = if !left.is_empty() && !right.is_empty() {
                        let a = left
                            .iter()
                            .copied()
                            .max_by_key(|&(_, lo, hi)| hi - lo)
                            .map_or(0, |(id, _, _)| id);
                        let b = right
                            .iter()
                            .copied()
                            .max_by_key(|&(_, lo, hi)| hi - lo)
                            .map_or(0, |(id, _, _)| id);
                        span_buf.clear();
                        span_buf.extend(left.iter().map(|&(_, lo, hi)| (lo, hi)));
                        let lw = merged_span(&mut span_buf);
                        span_buf.clear();
                        span_buf.extend(right.iter().map(|&(_, lo, hi)| (lo, hi)));
                        let rw = merged_span(&mut span_buf);
                        (a, b, lw.min(rw), gate.width())
                    } else if !bottom.is_empty() && !top.is_empty() {
                        let a = bottom
                            .iter()
                            .copied()
                            .max_by_key(|&(_, lo, hi)| hi - lo)
                            .map_or(0, |(id, _, _)| id);
                        let b = top
                            .iter()
                            .copied()
                            .max_by_key(|&(_, lo, hi)| hi - lo)
                            .map_or(0, |(id, _, _)| id);
                        span_buf.clear();
                        span_buf.extend(bottom.iter().map(|&(_, lo, hi)| (lo, hi)));
                        let bw = merged_span(&mut span_buf);
                        span_buf.clear();
                        span_buf.extend(top.iter().map(|&(_, lo, hi)| (lo, hi)));
                        let tw = merged_span(&mut span_buf);
                        (a, b, bw.min(tw), gate.height())
                    } else {
                        continue;
                    };
                    (a, b, w as f64 * inv_dbu, l as f64 * inv_dbu)
                };

                let overlaps = |index: &RectIndex, shapes: &[Rect]| {
                    crate::bulk::indexed_overlap(index, shapes, gate)
                };
                let is_pmos = overlaps(&well_index, &layout.nwell_rects)
                    || overlaps(&implant_index, &layout.p_implant_rects);
                let is_hv = overlaps(&hv_index, &layout.hv_marker_rects);
                let is_hvt = overlaps(&hvt_index, &layout.hvt_rects);
                record_match(gate, cached.is_some());

                diff_finger_count[sd1_shape as usize] += 1;
                diff_finger_count[sd2_shape as usize] += 1;

                raw_mos.push(RawMos {
                    is_pmos,
                    is_hv,
                    is_hvt,
                    gate_shape,
                    gate_net,
                    sd1_shape,
                    sd1_net: layout.shapes[sd1_shape as usize].net,
                    sd2_shape,
                    sd2_net: layout.shapes[sd2_shape as usize].net,
                    gate_rect: gate,
                    w_um,
                    l_um,
                });
            }

            for (idx, m) in raw_mos.iter().enumerate() {
                let model = match (m.is_pmos, m.is_hv, m.is_hvt) {
                    (false, false, _) => rules.nmos_lv_model.clone(),
                    (true, false, true) => format!("{}_hvt", rules.pmos_lv_model),
                    (true, false, false) => rules.pmos_lv_model.clone(),
                    (false, true, _) => rules.nmos_hv_model.clone(),
                    (true, true, _) => rules.pmos_hv_model.clone(),
                };
                let region_id = layout.wells.region(m.gate_rect, m.is_pmos);
                let well = &layout.wells.regions[region_id];
                let bulk = net_name(well.net);
                let wanted = if m.is_pmos { Rail::Power } else { Rail::Ground };
                if !reported_bulk[region_id] {
                    let issue = if well.taps.is_empty() {
                        Some(BulkCheckKind::FloatingWell)
                    } else if layout.nets[well.net as usize]
                        .label_pins
                        .iter()
                        .any(|(_, _, label)| rail(label).is_some_and(|r| r != wanted))
                    {
                        Some(BulkCheckKind::WrongRail)
                    } else {
                        None
                    };
                    if let Some(kind) = issue {
                        out.bulk_issues.push(BulkCheckIssue {
                            kind,
                            region: region_id,
                            nwell: m.is_pmos,
                            at_dbu: center(m.gate_rect),
                            device: Some(out.devices.len()),
                            nets: vec![bulk.clone()],
                        });
                    }
                    reported_bulk[region_id] = true;
                }
                let r1 = layout.shapes[m.sd1_shape as usize].rect;
                let r2 = layout.shapes[m.sd2_shape as usize].rect;
                let f1 = f64::from(diff_finger_count[m.sd1_shape as usize].max(1));
                let f2 = f64::from(diff_finger_count[m.sd2_shape as usize].max(1));
                let ad_um2 = (r1.area_u128() as f64 * inv_dbu2) / f1;
                let as_um2 = (r2.area_u128() as f64 * inv_dbu2) / f2;
                let pd_um = (2.0 * (r1.width() + r1.height()) as f64 * inv_dbu) / f1;
                let ps_um = (2.0 * (r2.width() + r2.height()) as f64 * inv_dbu) / f2;

                let dev_idx = out.devices.len();
                out.terminals.push(DeviceTerminal {
                    device_idx: dev_idx,
                    pin_idx: 0, // drain
                    layer: diff_layer,
                    shape_id: m.sd1_shape,
                    net: m.sd1_net,
                    rect: channel_edge_strip(r1, m.gate_rect),
                });
                out.terminals.push(DeviceTerminal {
                    device_idx: dev_idx,
                    pin_idx: 1, // gate
                    layer: poly_layer,
                    shape_id: m.gate_shape,
                    net: m.gate_net,
                    rect: m.gate_rect,
                });
                out.terminals.push(DeviceTerminal {
                    device_idx: dev_idx,
                    pin_idx: 2, // source
                    layer: diff_layer,
                    shape_id: m.sd2_shape,
                    net: m.sd2_net,
                    rect: channel_edge_strip(r2, m.gate_rect),
                });

                out.devices.push(SpiceDevice::Mosfet {
                    name: format!("M{idx}"),
                    drain: net_name(m.sd1_net),
                    gate: net_name(m.gate_net),
                    source: net_name(m.sd2_net),
                    bulk,
                    model,
                    w_um: m.w_um,
                    l_um: m.l_um,
                    as_um2,
                    ad_um2,
                    ps_um,
                    pd_um,
                    nf: 1,
                    m: 1,
                });
                out.bounds.push(m.gate_rect);
                out.mosfet_count += 1;
                out.nmos_count += usize::from(!m.is_pmos);
                out.pmos_count += usize::from(m.is_pmos);
            }
        }
    }

    // 2. MIM capacitor recognition (`top_plate & bottom_plate`).
    if let Some((top_layer, bot_layer, ref model_name, cap_af_per_um2)) = rules.mim_cap {
        if top_layer < layout.shapes_by_layer.len() && bot_layer < layout.shapes_by_layer.len() {
            let top_rects: Vec<Rect> = layout.shapes_by_layer[top_layer]
                .iter()
                .map(|&id| layout.shapes[id as usize].rect)
                .collect();
            let bot_rects: Vec<Rect> = layout.shapes_by_layer[bot_layer]
                .iter()
                .map(|&id| layout.shapes[id as usize].rect)
                .collect();
            let overlaps = intersect_rects(&top_rects, &bot_rects);
            for (idx, ov) in overlaps.iter().enumerate() {
                let top_s = layout.shapes_by_layer[top_layer]
                    .iter()
                    .copied()
                    .find(|&id| layout.shapes[id as usize].rect.overlaps(*ov));
                let bot_s = layout.shapes_by_layer[bot_layer]
                    .iter()
                    .copied()
                    .find(|&id| layout.shapes[id as usize].rect.overlaps(*ov));
                if let (Some(ts), Some(bs)) = (top_s, bot_s) {
                    let tn = layout.shapes[ts as usize].net;
                    let bn = layout.shapes[bs as usize].net;
                    if tn != bn {
                        let area_um2 = ov.area_u128() as f64 * inv_dbu2;
                        let cap_f = area_um2 * cap_af_per_um2 * 1e-18;
                        let dev_idx = out.devices.len();
                        let cx = (ov.lx + ov.ux) / 2;
                        let cy = (ov.ly + ov.uy) / 2;
                        let pad = (dbu * 0.25).round().max(20.0) as i64;
                        let center_pad = Rect::new(
                            (cx - pad).max(ov.lx),
                            (cy - pad).max(ov.ly),
                            (cx + pad).min(ov.ux),
                            (cy + pad).min(ov.uy),
                        );
                        out.terminals.push(DeviceTerminal {
                            device_idx: dev_idx,
                            pin_idx: 0,
                            layer: top_layer,
                            shape_id: ts,
                            net: tn,
                            rect: center_pad,
                        });
                        out.terminals.push(DeviceTerminal {
                            device_idx: dev_idx,
                            pin_idx: 1,
                            layer: bot_layer,
                            shape_id: bs,
                            net: bn,
                            rect: center_pad,
                        });
                        out.devices.push(SpiceDevice::Capacitor {
                            name: format!("CMIM{idx}"),
                            pos: net_name(tn),
                            neg: net_name(bn),
                            model: Some(model_name.clone()),
                            cap_f,
                            w_um: ov.width() as f64 * inv_dbu,
                            l_um: ov.height() as f64 * inv_dbu,
                        });
                        out.bounds.push(*ov);
                        out.mim_cap_count += 1;
                    }
                }
            }
        }
    }

    // 3. Poly resistor recognition (`poly_res_rects` touching two poly terminals).
    if let Some(poly_layer) = rules.poly_layer {
        if !layout.poly_res_rects.is_empty() && poly_layer < layout.shapes_by_layer.len() {
            let poly_pairs = layout.shapes_by_layer[poly_layer]
                .iter()
                .map(|&id| (id, layout.shapes[id as usize].rect));
            let poly_grid = RectIndex::new(poly_pairs);
            let mut hits = Vec::new();
            for (idx, &rb) in layout.poly_res_rects.iter().enumerate() {
                poly_grid.query(rb, &mut hits);
                let mut terms: Vec<u32> = hits
                    .iter()
                    .copied()
                    .filter(|&id| layout.shapes[id as usize].rect.touches(rb))
                    .map(|id| layout.shapes[id as usize].net)
                    .collect();
                terms.sort_unstable();
                terms.dedup();
                if terms.len() >= 2 {
                    let w_um = rb.width().min(rb.height()) as f64 * inv_dbu;
                    let l_um = rb.width().max(rb.height()) as f64 * inv_dbu;
                    let res_ohm = rules.poly_res_ohm_per_sq * (l_um / w_um.max(1e-6));
                    out.devices.push(SpiceDevice::Resistor {
                        name: format!("RPOLY{idx}"),
                        pos: net_name(terms[0]),
                        neg: net_name(terms[1]),
                        model: Some(rules.poly_res_model.clone()),
                        res_ohm,
                        w_um,
                        l_um,
                    });
                    out.bounds.push(rb);
                    out.resistor_count += 1;
                }
            }
        }
    }

    extended::emit_caps(&mut out, layout, stack, caps);
    extended::emit_diodes(&mut out, layout, stack);
    extended::emit_bipolar(&mut out, layout, stack);
    out
}
