//! Fit the strip model to 3D finite-difference layout coupons. The fitted
//! tables can be supplied directly to the routed extraction entry point.

use crate::{CapMatrix3d, ConductorBox3d, Fd3dConfig, solve_cap_matrix_3d_fd};
use rustrcx_core::extract::{
    CrossoverFringe, ExtractInput, ExtractLimits, RcContext, RcTech, extract_cpu_ref,
};
use rustrcx_core::ir::{Access, RouteLayer, Routes, Terminal, Wire, wire_rect};
use rustrcx_core::{Error, Result};
use rustrcx_profile::{ConductorLayer, Corner, DielectricLayer, ProcessStack};

#[derive(Clone, Debug)]
pub struct DefCalibrationConfig {
    /// Centerline length of the calibration strips in integer DBU.
    pub length_dbu: i64,
    pub field: Fd3dConfig,
}

impl Default for DefCalibrationConfig {
    fn default() -> Self {
        Self {
            length_dbu: 16_000,
            field: Fd3dConfig {
                h_min_um: 0.075,
                h_max_um: 3.0,
                pad_um: 9.0,
                max_axis_pts: 76,
                growth_ratio: 1.55,
                ..Fd3dConfig::default()
            },
        }
    }
}

/// Field-calibrated strip tables and the associated ground-screening terms.
#[derive(Clone, Debug)]
pub struct DefCalibration {
    pub tech: RcTech,
    pub crossover_fringe: Vec<CrossoverFringe>,
}

/// The built-in process stacks define capacitance corners with an effective
/// dielectric scale. Keep air unchanged and vary the dielectric films.
#[must_use]
pub fn def_corner_dielectrics(stack: &ProcessStack) -> Vec<DielectricLayer> {
    let scale = match stack.corner {
        Corner::Min => 0.85,
        Corner::Nom => 1.0,
        Corner::Max => 1.18,
    };
    stack
        .dielectrics
        .iter()
        .cloned()
        .map(|mut d| {
            if d.eps_r > 1.0 {
                d.eps_r *= scale;
            }
            d
        })
        .collect()
}

/// Calibrate minimum-width lateral, isolated/substrate fringe, and
/// orthogonal crossover capacitance for the routed layers in `template`.
/// The calibration uses one isolated strip, seven lateral gaps, and one
/// orthogonal crossing per metal pair. Sheet/via resistance and drawn
/// widths are inherited. Existing multi-plane contexts retain their values
/// relative to the calibrated isolated/near-neighbor capacitances.
///
/// # Errors
/// Returns a coded error for incompatible layers, invalid or oversized
/// calibration coupons, or a zero/invalid field or strip response.
pub fn calibrate_def_tech(
    template: &RcTech,
    layers: &[RouteLayer],
    stack: &ProcessStack,
    config: &DefCalibrationConfig,
) -> Result<DefCalibration> {
    let field = &config.field;
    if !(1..=64).contains(&layers.len())
        || layers.len() != template.layers.len()
        || !(100..=25_000).contains(&config.length_dbu)
        || !(8..=96).contains(&field.max_axis_pts)
        || field.max_iters == 0
        || field.max_iters > 4000
        || ![
            field.h_min_um,
            field.h_max_um,
            field.pad_um,
            field.tolerance,
        ]
        .iter()
        .all(|v| v.is_finite() && *v > 0.0)
        || !(1.05..=2.0).contains(&field.growth_ratio)
        || !(100.0..=1.0e6).contains(&template.dbu_per_um)
    {
        return Err(invalid("invalid DEF calibration geometry or solver budget"));
    }
    let physical = layers
        .iter()
        .zip(&template.layers)
        .map(|(l, model)| {
            if l.vertical.is_none() && model.is_none() {
                return Ok(None);
            }
            if l.width <= 0
                || l.width % 2 != 0
                || l.spacing <= 0
                || l.width > config.length_dbu / 6
                || l.spacing > config.length_dbu
                || model.as_ref().is_none_or(|m| m.width != l.width)
            {
                return Err(invalid("invalid DEF calibration layer width or spacing"));
            }
            stack
                .conductors
                .iter()
                .find(|c| c.name.eq_ignore_ascii_case(&l.name))
                .map(Some)
                .ok_or_else(|| invalid("calibration layer absent from the process stack"))
        })
        .collect::<Result<Vec<_>>>()?;
    let metals: Vec<_> = (0..layers.len())
        .filter(|&i| physical[i].is_some())
        .collect();
    if metals.is_empty() || metals.len() > 16 {
        return Err(invalid("DEF calibration requires 1 to 16 routing layers"));
    }
    let dies = def_corner_dielectrics(stack);
    if dies.is_empty()
        || dies.iter().any(|d| {
            !(d.eps_r.is_finite()
                && d.eps_r > 0.0
                && d.z_bottom_um.is_finite()
                && d.z_top_um.is_finite()
                && d.z_top_um > d.z_bottom_um)
        })
    {
        return Err(invalid("invalid calibration dielectric stack"));
    }
    let mut tech = template.clone();
    // Calibration coupons have no vias.
    let via_ohm = std::mem::take(&mut tech.via_ohm);
    let coupon = Coupon {
        layers,
        physical: &physical,
        dies: &dies,
        field,
        length: config.length_dbu,
    };
    for &i in &metals {
        fit_lateral(&mut tech, &coupon, i)?;
    }
    let mut crossover_fringe = Vec::new();
    for (a, &low) in metals.iter().enumerate() {
        for &high in &metals[a + 1..] {
            let (lo, hi) = if tech.layers[low].as_ref().unwrap().metal
                < tech.layers[high].as_ref().unwrap().metal
            {
                (low, high)
            } else {
                (high, low)
            };
            crossover_fringe.push(fit_crossing(&mut tech, &coupon, lo, hi)?);
        }
    }
    tech.via_ohm = via_ohm;
    Ok(DefCalibration {
        tech,
        crossover_fringe,
    })
}

fn invalid(message: &str) -> Error {
    Error::Invalid(message.to_owned())
}

struct Coupon<'a> {
    layers: &'a [RouteLayer],
    physical: &'a [Option<&'a ConductorLayer>],
    dies: &'a [DielectricLayer],
    field: &'a Fd3dConfig,
    length: i64,
}

impl Coupon<'_> {
    fn reference(&self, tech: &RcTech, wires: &[Wire]) -> Result<CapMatrix3d> {
        let dbu = tech.dbu_per_um;
        let boxes = wires
            .iter()
            .map(|w| {
                let i = w.layer as usize;
                let z = self.physical[i].ok_or_else(|| invalid("missing physical layer"))?;
                let r = wire_rect(w, self.layers[i].width)?;
                if !(z.z_bottom_um.is_finite()
                    && z.z_bottom_um > 0.0
                    && z.thickness_um.is_finite()
                    && z.thickness_um > 0.0)
                {
                    return Err(invalid("invalid conductor height for DEF calibration"));
                }
                Ok(ConductorBox3d {
                    net_idx: w.net as usize,
                    x0: r.lx as f64 / dbu,
                    x1: r.ux as f64 / dbu,
                    y0: r.ly as f64 / dbu,
                    y1: r.uy as f64 / dbu,
                    z0: z.z_bottom_um,
                    z1: z.z_top_um(),
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let matrix = solve_cap_matrix_3d_fd(wires.len(), &boxes, self.dies, self.field);
        if !matrix.ground_ff.iter().all(|c| c.is_finite() && *c > 0.0) {
            return Err(invalid(
                "3D FD coupon returned an invalid ground capacitance",
            ));
        }
        Ok(matrix)
    }

    fn strip(&self, tech: &RcTech, wires: &[Wire]) -> Result<([f64; 2], f64)> {
        let routes = Routes {
            wires: wires.to_vec(),
            nets: wires.iter().map(|w| w.net).collect(),
            access: wires
                .iter()
                .map(|w| Access {
                    net: w.net,
                    pin: w.net,
                    layer: w.layer,
                    at: w.start,
                })
                .collect(),
            ..Routes::default()
        };
        let terminals: Vec<_> = wires
            .iter()
            .map(|w| Terminal {
                net: w.net,
                pin: w.net,
                driver: true,
            })
            .collect();
        let result = extract_cpu_ref(
            &ExtractInput {
                layers: self.layers,
                vias: &[],
                routes: &routes,
                nets: None,
                terminals: &terminals,
                passive: &[],
                instances: None,
                held_bytes: 0,
                tech,
            },
            &ExtractLimits::default(),
        )?;
        let ground =
            std::array::from_fn(|i| result.nets.get(i).map_or(0.0, |n| n.ground.iter().sum()));
        Ok((ground, result.stats.coupling_pf))
    }

    fn parallel(&self, layer: usize, net: u32, center: i64) -> Wire {
        Wire {
            net,
            layer: layer as u32,
            start: [0, center],
            end: [self.length, center],
        }
    }
}

fn substrate(tech: &RcTech, layer: usize) -> Result<usize> {
    tech.layers[layer]
        .as_ref()
        .and_then(|l| {
            l.contexts
                .iter()
                .position(|c| c.over == 0 && c.under.is_none())
        })
        .ok_or_else(|| invalid("DEF calibration requires a substrate context per layer"))
}

fn fit_lateral(tech: &mut RcTech, coupon: &Coupon<'_>, layer: usize) -> Result<()> {
    let sub = substrate(tech, layer)?;
    let dbu = tech.dbu_per_um;
    let model = tech.layers[layer].as_ref().unwrap();
    let old = model.contexts[sub].rows.clone();
    let old_far = old
        .last()
        .ok_or_else(|| invalid("empty DEF substrate capacitance table"))?[2];
    let isolated = [coupon.parallel(layer, 0, 0)];
    let target = coupon.reference(tech, &isolated)?.ground_ff[0] * 1e-3;
    let model = tech.layers[layer].as_mut().unwrap();
    let min_gap = coupon.layers[layer].spacing;
    let mut gaps_dbu: Vec<_> = [10, 12, 15, 20, 25, 35, 50]
        .into_iter()
        .map(|n| n * min_gap / 10)
        .collect();
    gaps_dbu.dedup();
    let gaps: Vec<_> = gaps_dbu.iter().map(|&d| d as f64 / dbu).collect();
    let far = (8 * min_gap) as f64 / dbu;
    model.contexts[sub].rows = gaps
        .iter()
        .copied()
        .chain([far])
        .map(|s| [s, 1.0, 1.0])
        .collect();
    let response = coupon.strip(tech, &isolated)?.0[0];
    if response <= 0.0 {
        return Err(invalid("isolated strip has no fringe response"));
    }
    let isolated_side = target / response;
    let mut fitted = Vec::with_capacity(gaps.len() + 1);
    for (space, gap) in gaps.iter().copied().zip(gaps_dbu) {
        let wires = [
            isolated[0],
            coupon.parallel(layer, 1, coupon.layers[layer].width + gap),
        ];
        let target = coupon.reference(tech, &wires)?;
        let rows = &mut tech.layers[layer].as_mut().unwrap().contexts[sub].rows;
        for row in rows.iter_mut() {
            row[2] = isolated_side;
        }
        let (g_full, cc) = coupon.strip(tech, &wires)?;
        let rows = &mut tech.layers[layer].as_mut().unwrap().contexts[sub].rows;
        for row in &mut rows[..gaps.len()] {
            row[2] = 0.0;
        }
        let (g_far, _) = coupon.strip(tech, &wires)?;
        let sensitivity = (g_full[0] - g_far[0]) / isolated_side;
        if !(cc > 0.0 && sensitivity > 0.0) {
            return Err(invalid("lateral strip has no coupling or fringe response"));
        }
        let g = (target.ground_ff.iter().sum::<f64>() * 0.5e-3 - g_far[0]) / sensitivity;
        fitted.push([space, target.coupling_ff[0][1] * 1e-3 / cc, g.max(0.0)]);
    }
    fitted.push([far, 0.0, isolated_side]);
    let model = tech.layers[layer].as_mut().unwrap();
    let g_scale = if old_far > 0.0 {
        isolated_side / old_far
    } else {
        1.0
    };
    let near = old
        .iter()
        .find(|r| r[0] >= gaps[0])
        .or_else(|| old.last())
        .map_or(0.0, |r| r[1]);
    let c_scale = if near > 0.0 { fitted[0][1] / near } else { 1.0 };
    for (i, c) in model.contexts.iter_mut().enumerate() {
        if i != sub {
            for row in &mut c.rows {
                row[1] *= c_scale;
                row[2] *= g_scale;
            }
        }
    }
    model.contexts[sub].rows = fitted;
    Ok(())
}

fn set_context(
    tech: &mut RcTech,
    layer: usize,
    over: u32,
    under: Option<u32>,
    rows: Vec<[f64; 3]>,
) {
    let contexts = &mut tech.layers[layer].as_mut().unwrap().contexts;
    if let Some(ctx) = contexts
        .iter_mut()
        .find(|c| (c.over, c.under) == (over, under))
    {
        ctx.rows = rows;
    } else {
        contexts.push(RcContext { over, under, rows });
    }
}

fn set_overlap(tech: &mut RcTech, layer: usize, lower: u32, value: f64) {
    let m = tech.layers[layer].as_mut().unwrap();
    m.area_cap.get_or_insert(0.0);
    if let Some(ov) = m.overlap.iter_mut().find(|o| o.0 == lower) {
        ov.1 = value;
    } else {
        m.overlap.push((lower, value));
    }
}

fn fit_crossing(
    tech: &mut RcTech,
    coupon: &Coupon<'_>,
    lo: usize,
    hi: usize,
) -> Result<CrossoverFringe> {
    let (a, b) = (substrate(tech, lo)?, substrate(tech, hi)?);
    let (lower, upper) = (
        tech.layers[lo].as_ref().unwrap(),
        tech.layers[hi].as_ref().unwrap(),
    );
    if lower.metal == 0 || lower.metal >= upper.metal {
        return Err(invalid("duplicate or invalid calibration metal index"));
    }
    let (lmetal, umetal) = (lower.metal, upper.metal);
    let lower_rows = lower.contexts[a].rows.clone();
    let upper_rows = upper.contexts[b].rows.clone();
    let upper_width_um = coupon.layers[hi].width as f64 / tech.dbu_per_um;
    let mid = coupon.length / 2;
    let wires = [
        coupon.parallel(lo, 0, 0),
        Wire {
            net: 1,
            layer: hi as u32,
            start: [mid, -mid],
            end: [mid, coupon.length - mid],
        },
    ];
    let matrix = coupon.reference(tech, &wires)?;
    let target = matrix.coupling_ff[0][1] * 1e-3;
    // In a crossing, each face sees either a spanning plate or an overlap.
    // Use the same effective area coefficient in both representations.
    let plane = |factor: f64| {
        upper_rows
            .iter()
            .map(|&[space, cc, _]| [space, cc, factor * upper_width_um * 0.5])
            .collect()
    };
    set_context(tech, lo, 0, Some(umetal), lower_rows);
    set_context(tech, hi, lmetal, None, plane(1.0));
    set_overlap(tech, hi, lmetal, 1.0);
    let response = coupon.strip(tech, &wires)?.1;
    if !(response > 0.0 && target.is_finite() && target > 0.0) {
        return Err(invalid("orthogonal strips have no crossover response"));
    }
    let factor = target / response;
    set_context(tech, hi, lmetal, None, plane(factor));
    set_overlap(tech, hi, lmetal, factor);
    let (ground, coupling) = coupon.strip(tech, &wires)?;
    let correction = |i: usize| (ground[i] - matrix.ground_ff[i] * 1e-3) / coupling;
    let (lower_fraction, upper_fraction) = (correction(0), correction(1));
    if ![lower_fraction, upper_fraction]
        .into_iter()
        .all(|f| f.is_finite() && (-8.0..=8.0).contains(&f))
    {
        return Err(invalid(
            "3D FD coupon returned an invalid crossover fringe response",
        ));
    }
    Ok(CrossoverFringe {
        lower_layer: lo as u32,
        upper_layer: hi as u32,
        lower_fraction,
        upper_fraction,
    })
}
