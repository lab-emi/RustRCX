//! Clean-room device recognition directly from GDSII derived layers and
//! extracted nets: MOSFETs (W/L/AS/AD/PS/PD/NF/bulk), MIM caps, and poly resistors.

use crate::connectivity::{ConnectedLayout, RectGrid};
use crate::poly::intersect_rects;
use rustrcx_core::geom::Rect;
use rustrcx_formats::spice::SpiceDevice;
use rustrcx_profile::ProcessStack;
use std::collections::BTreeMap;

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
#[derive(Clone, Debug, Default)]
pub struct ExtractedDevices {
    pub devices: Vec<SpiceDevice>,
    pub terminals: Vec<DeviceTerminal>,
    pub mosfet_count: usize,
    pub mim_cap_count: usize,
    pub resistor_count: usize,
}

/// Recognize MOSFETs, MIM capacitors, and poly resistors from [`ConnectedLayout`].
#[must_use]
pub fn extract_devices(layout: &ConnectedLayout, stack: &ProcessStack) -> ExtractedDevices {
    let mut out = ExtractedDevices::default();
    let dbu = layout.dbu_per_um;
    let inv_dbu = 1.0 / dbu;
    let inv_dbu2 = inv_dbu * inv_dbu;
    let rules = &stack.devices;

    let grid_cell = (dbu * 4.0).round().max(100.0) as i64;
    let net_name = |nid: u32| layout.nets[nid as usize].name.clone();

    // 1. MOSFET extraction from `gate_rects = poly & diff \ poly_res`.
    if let (Some(diff_layer), Some(poly_layer)) = (rules.diff_layer, rules.poly_layer) {
        if !layout.gate_rects.is_empty()
            && diff_layer < layout.shapes_by_layer.len()
            && poly_layer < layout.shapes_by_layer.len()
        {
            let diff_pairs: Vec<(u32, Rect)> = layout.shapes_by_layer[diff_layer]
                .iter()
                .map(|&id| (id, layout.shapes[id as usize].rect))
                .collect();
            let poly_pairs: Vec<(u32, Rect)> = layout.shapes_by_layer[poly_layer]
                .iter()
                .map(|&id| (id, layout.shapes[id as usize].rect))
                .collect();
            let diff_grid = RectGrid::build(&diff_pairs, grid_cell);
            let poly_grid = RectGrid::build(&poly_pairs, grid_cell);

            // Track total area/perimeter of each diffusion shape so multi-finger S/D splits cleanly.
            let mut diff_finger_count: BTreeMap<u32, usize> = BTreeMap::new();
            struct RawMos {
                is_pmos: bool,
                is_hv: bool,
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

            let mut raw_mos: Vec<RawMos> = Vec::new();
            let mut hits = Vec::new();

            for &gate in &layout.gate_rects {
                if !gate.has_area() {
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

                // Find diffusion shapes touching opposite sides of `gate`.
                diff_grid.query(gate, &mut hits);
                let mut left_right = Vec::new();
                let mut bottom_top = Vec::new();
                for &did in &hits {
                    let dr = layout.shapes[did as usize].rect;
                    if !dr.touches(gate) || dr.overlaps(gate) {
                        continue;
                    }
                    let y_ov = dr.uy.min(gate.uy) - dr.ly.max(gate.ly);
                    let x_ov = dr.ux.min(gate.ux) - dr.lx.max(gate.lx);
                    if y_ov > 0 && (dr.ux == gate.lx || dr.lx == gate.ux) {
                        left_right.push((did, y_ov));
                    } else if x_ov > 0 && (dr.uy == gate.ly || dr.ly == gate.uy) {
                        bottom_top.push((did, x_ov));
                    }
                }

                let (sd1_shape, sd2_shape, w_dbu, l_dbu) = if left_right.len() >= 2 {
                    let w = left_right[0].1.min(left_right[1].1);
                    (left_right[0].0, left_right[1].0, w, gate.width())
                } else if bottom_top.len() >= 2 {
                    let w = bottom_top[0].1.min(bottom_top[1].1);
                    (bottom_top[0].0, bottom_top[1].0, w, gate.height())
                } else {
                    continue;
                };

                let is_pmos = layout.nwell_rects.iter().any(|w| w.overlaps(gate))
                    || layout.p_implant_rects.iter().any(|p| p.overlaps(gate));
                let is_hv = layout.hv_marker_rects.iter().any(|h| h.overlaps(gate));

                *diff_finger_count.entry(sd1_shape).or_insert(0) += 1;
                *diff_finger_count.entry(sd2_shape).or_insert(0) += 1;

                raw_mos.push(RawMos {
                    is_pmos,
                    is_hv,
                    gate_shape,
                    gate_net,
                    sd1_shape,
                    sd1_net: layout.shapes[sd1_shape as usize].net,
                    sd2_shape,
                    sd2_net: layout.shapes[sd2_shape as usize].net,
                    gate_rect: gate,
                    w_um: w_dbu as f64 * inv_dbu,
                    l_um: l_dbu as f64 * inv_dbu,
                });
            }

            // Detect well/bulk nets (VDD for nwell/PMOS, VSS/substrate for NMOS).
            let vdd_net = layout
                .nets
                .iter()
                .find(|n| {
                    let up = n.name.to_ascii_uppercase();
                    up == "VDD" || up == "VPWR" || up == "DVDD" || up == "VCC"
                })
                .map_or_else(|| "VDD".to_owned(), |n| n.name.clone());
            let vss_net = layout
                .nets
                .iter()
                .find(|n| {
                    let up = n.name.to_ascii_uppercase();
                    up == "VSS" || up == "VGND" || up == "GND" || up == "SUB" || up == "DVSS"
                })
                .map_or_else(|| stack.default_substrate_net.clone(), |n| n.name.clone());

            for (idx, m) in raw_mos.iter().enumerate() {
                let model = match (m.is_pmos, m.is_hv) {
                    (false, false) => rules.nmos_lv_model.clone(),
                    (true, false) => rules.pmos_lv_model.clone(),
                    (false, true) => rules.nmos_hv_model.clone(),
                    (true, true) => rules.pmos_hv_model.clone(),
                };
                let bulk = if m.is_pmos {
                    vdd_net.clone()
                } else {
                    vss_net.clone()
                };
                let r1 = layout.shapes[m.sd1_shape as usize].rect;
                let r2 = layout.shapes[m.sd2_shape as usize].rect;
                let f1 = (*diff_finger_count.get(&m.sd1_shape).unwrap_or(&1)).max(1) as f64;
                let f2 = (*diff_finger_count.get(&m.sd2_shape).unwrap_or(&1)).max(1) as f64;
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
                out.mosfet_count += 1;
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
                        out.mim_cap_count += 1;
                    }
                }
            }
        }
    }

    // 3. Poly resistor recognition (`poly_res_rects` touching two poly terminals).
    if let Some(poly_layer) = rules.poly_layer {
        if !layout.poly_res_rects.is_empty() && poly_layer < layout.shapes_by_layer.len() {
            let poly_pairs: Vec<(u32, Rect)> = layout.shapes_by_layer[poly_layer]
                .iter()
                .map(|&id| (id, layout.shapes[id as usize].rect))
                .collect();
            let poly_grid = RectGrid::build(&poly_pairs, grid_cell);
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
                    out.resistor_count += 1;
                }
            }
        }
    }

    out
}
