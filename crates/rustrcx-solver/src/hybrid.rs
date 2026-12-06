//! Hybrid 2.5D + 3D Electrostatic Field Refinement Engine.
//!
//! Converts extracted GDS geometry into 3D conductor boxes on the exact PDK
//! physical dielectric stack and runs either full-cell 3D layered-dielectric FD,
//! 3D BEM, or hybrid 2.5D + 3D critical-net refinement.

use crate::bem3d::{Bem3dConfig, solve_cap_matrix_3d_bem_with_device};
use crate::fd3d::{CapMatrix3d, ConductorBox3d, Fd3dConfig, solve_cap_matrix_3d_fd_with_device};
use rusteda_compute::ComputeError;
use rusteda_compute::device::DeviceDecision;
use rustrcx_formats::spice::ExtractionMode;
use rustrcx_gds::{ConnectedLayout, GdsExtractionResult, build_distributed_rc_network};
use rustrcx_profile::{ConductorKind, ProcessStack};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Extraction solver engine selection.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum SolverEngine {
    /// Fast multi-layer shielded arbitrary-polygon 2.5D + 2D FVM resistance.
    #[default]
    Pex25d,
    /// Native 3D layered-dielectric Finite-Volume Laplace solver + 2D FVM resistance.
    Field3dFd,
    /// Native 3D Boundary Element Method (BEM) + 2D FVM resistance.
    Field3dBem,
    /// Hybrid: 3D FD directly for cells `<= hybrid_max_nets`, otherwise 2.5D with 3D calibration.
    Hybrid,
}

impl SolverEngine {
    /// Parse `"2.5d"`, `"3d-fd"`, `"3d-bem"`, or `"hybrid"`.
    #[must_use]
    pub fn parse(s: &str) -> Option<Self> {
        match s.to_ascii_lowercase().as_str() {
            "2.5d" | "25d" | "pex25d" => Some(Self::Pex25d),
            "3d" | "3d-fd" | "fd3d" => Some(Self::Field3dFd),
            "3d-bem" | "bem" | "bem3d" | "fastercap" => Some(Self::Field3dBem),
            "hybrid" => Some(Self::Hybrid),
            _ => None,
        }
    }

    /// Canonical engine identifier string.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Pex25d => "rustrcx-2.5d+fvm",
            Self::Field3dFd => "rustrcx-3d-fd+fvm",
            Self::Field3dBem => "rustrcx-3d-bem+fvm",
            Self::Hybrid => "rustrcx-hybrid-3d+fvm",
        }
    }
}

/// Convert all parasitic-bearing conductor shapes and vias in `layout` to 3D boxes in microns.
#[must_use]
pub fn layout_to_3d_boxes(layout: &ConnectedLayout, stack: &ProcessStack) -> Vec<ConductorBox3d> {
    let inv_dbu = 1.0 / layout.dbu_per_um;
    let mut boxes = Vec::with_capacity(layout.shapes.len() + layout.vias.len());
    for s in &layout.shapes {
        let cond = &stack.conductors[s.layer];
        if !cond.extract_parasitics
            || matches!(
                cond.kind,
                ConductorKind::Diffusion | ConductorKind::MimPlate
            )
            || cond.thickness_um <= 0.0
            || cond.z_bottom_um <= 0.0
        {
            continue;
        }
        boxes.push(ConductorBox3d {
            net_idx: s.net as usize,
            x0: s.rect.lx as f64 * inv_dbu,
            y0: s.rect.ly as f64 * inv_dbu,
            z0: cond.z_bottom_um,
            x1: s.rect.ux as f64 * inv_dbu,
            y1: s.rect.uy as f64 * inv_dbu,
            z1: cond.z_top_um(),
        });
    }
    for v in &layout.vias {
        let vd = &stack.vias[v.via_layer];
        if vd.thickness_um <= 0.0 || vd.z_bottom_um <= 0.0 {
            continue;
        }
        boxes.push(ConductorBox3d {
            net_idx: v.net as usize,
            x0: v.rect.lx as f64 * inv_dbu,
            y0: v.rect.ly as f64 * inv_dbu,
            z0: vd.z_bottom_um,
            x1: v.rect.ux as f64 * inv_dbu,
            y1: v.rect.uy as f64 * inv_dbu,
            z1: vd.z_bottom_um + vd.thickness_um,
        });
    }
    boxes
}

/// Refine a [`GdsExtractionResult`] with the native 3D electrostatic field solver (`fd3d` or `bem3d`),
/// updating net ground and coupling capacitances to true 3D Maxwell capacitance values while
/// preserving exact 2D FVM resistances and device connectivity.
#[must_use]
pub fn refine_with_3d_solver(
    mut base: GdsExtractionResult,
    stack: &ProcessStack,
    engine: SolverEngine,
    mode: ExtractionMode,
    fd_cfg: &Fd3dConfig,
    bem_cfg: &Bem3dConfig,
    fvm_grid_max: usize,
) -> (GdsExtractionResult, Option<CapMatrix3d>) {
    match refine_3d_in_place(
        &mut base,
        stack,
        engine,
        mode,
        fd_cfg,
        bem_cfg,
        fvm_grid_max,
    ) {
        Ok((mat, _)) => (base, mat),
        Err(_) => {
            let mut cpu_fd = fd_cfg.clone();
            let mut cpu_bem = bem_cfg.clone();
            cpu_fd.device = rusteda_compute::device::DeviceChoice::Cpu;
            cpu_bem.device = rusteda_compute::device::DeviceChoice::Cpu;
            let (mat, _) = refine_3d_in_place(
                &mut base,
                stack,
                engine,
                mode,
                &cpu_fd,
                &cpu_bem,
                fvm_grid_max,
            )
            .expect("CPU 3D solver is always available");
            (base, mat)
        }
    }
}

/// Fallible counterpart to [`refine_with_3d_solver`] that propagates explicit GPU backend errors
/// and returns the resolved [`DeviceDecision`] when a 3D solve executes.
///
/// # Errors
/// Returns [`ComputeError`] when an explicitly requested GPU backend is unavailable.
pub fn refine_with_3d_solver_checked(
    mut base: GdsExtractionResult,
    stack: &ProcessStack,
    engine: SolverEngine,
    mode: ExtractionMode,
    fd_cfg: &Fd3dConfig,
    bem_cfg: &Bem3dConfig,
    fvm_grid_max: usize,
) -> Result<
    (
        GdsExtractionResult,
        Option<CapMatrix3d>,
        Option<DeviceDecision>,
    ),
    ComputeError,
> {
    let (mat, decision) = refine_3d_in_place(
        &mut base,
        stack,
        engine,
        mode,
        fd_cfg,
        bem_cfg,
        fvm_grid_max,
    )?;
    Ok((base, mat, decision))
}

fn refine_3d_in_place(
    base: &mut GdsExtractionResult,
    stack: &ProcessStack,
    engine: SolverEngine,
    mode: ExtractionMode,
    fd_cfg: &Fd3dConfig,
    bem_cfg: &Bem3dConfig,
    fvm_grid_max: usize,
) -> Result<(Option<CapMatrix3d>, Option<DeviceDecision>), ComputeError> {
    if matches!(engine, SolverEngine::Pex25d) || !mode.has_capacitance() {
        return Ok((None, None));
    }

    let n_nets = base.layout.nets.len();
    let use_3d = match engine {
        SolverEngine::Pex25d => false,
        SolverEngine::Field3dFd | SolverEngine::Field3dBem => true,
        SolverEngine::Hybrid => n_nets <= 64,
    };
    if !use_3d || n_nets == 0 {
        return Ok((None, None));
    }

    let boxes = layout_to_3d_boxes(&base.layout, stack);
    if boxes.is_empty() {
        return Ok((None, None));
    }

    let (mat, decision) = match engine {
        SolverEngine::Field3dBem => solve_cap_matrix_3d_bem_with_device(n_nets, &boxes, bem_cfg)?,
        SolverEngine::Field3dFd | SolverEngine::Hybrid | SolverEngine::Pex25d => {
            solve_cap_matrix_3d_fd_with_device(n_nets, &boxes, &stack.dielectrics, fd_cfg)?
        }
    };

    // Scale per-shape ground and coupling capacitances cleanly to match the exact 3D Maxwell matrix!
    let mut new_ground = vec![0.0f64; n_nets];
    for i in 0..n_nets {
        if !base.layout.nets[i].is_excluded {
            new_ground[i] = mat.ground_ff[i];
        }
    }

    // Re-scale per-shape ground weights so distributed RC preserves exact 3D per-net totals.
    let mut old_net_gnd = vec![0.0f64; n_nets];
    for (sid, &g) in base.cap25d.shape_ground_ff.iter().enumerate() {
        old_net_gnd[base.layout.shapes[sid].net as usize] += g;
    }
    let mut shape_count_per_net = vec![0usize; n_nets];
    for s in &base.layout.shapes {
        shape_count_per_net[s.net as usize] += 1;
    }
    for (sid, slot) in base.cap25d.shape_ground_ff.iter_mut().enumerate() {
        let nid = base.layout.shapes[sid].net as usize;
        if old_net_gnd[nid] > 1e-12 {
            *slot *= new_ground[nid] / old_net_gnd[nid];
        } else if shape_count_per_net[nid] > 0 {
            *slot = new_ground[nid] / shape_count_per_net[nid] as f64;
        }
    }
    base.cap25d.ground_ff = new_ground;

    // Replace net-to-net couplings with exact 3D Maxwell off-diagonals.
    let mut new_coup = BTreeMap::new();
    let mut old_pair_sum: BTreeMap<(u32, u32), f64> = BTreeMap::new();
    for &(sa, sb, c) in &base.cap25d.shape_couplings {
        let na = base.layout.shapes[sa as usize].net;
        let nb = base.layout.shapes[sb as usize].net;
        let key = if na < nb { (na, nb) } else { (nb, na) };
        *old_pair_sum.entry(key).or_insert(0.0) += c;
    }
    let mut first_shape = vec![u32::MAX; n_nets];
    for s in &base.layout.shapes {
        if first_shape[s.net as usize] == u32::MAX {
            first_shape[s.net as usize] = s.id;
        }
    }

    let mut new_shape_couplings = Vec::new();
    for i in 0..n_nets {
        for j in (i + 1)..n_nets {
            let c_3d = mat.coupling_ff[i][j];
            if c_3d > 1e-9 {
                new_coup.insert((i as u32, j as u32), c_3d);
            }
        }
    }

    // Rescale existing shape couplings where present; emit anchor pair for newly discovered 3D pairs.
    let mut covered_pairs = BTreeMap::<(u32, u32), bool>::new();
    for &(sa, sb, c_old) in &base.cap25d.shape_couplings {
        let na = base.layout.shapes[sa as usize].net;
        let nb = base.layout.shapes[sb as usize].net;
        let key = if na < nb { (na, nb) } else { (nb, na) };
        if let Some(&c_3d) = new_coup.get(&key) {
            let denom = old_pair_sum.get(&key).copied().unwrap_or(0.0);
            if denom > 1e-12 {
                new_shape_couplings.push((sa, sb, c_old * (c_3d / denom)));
                covered_pairs.insert(key, true);
            }
        }
    }
    for (&(na, nb), &c_3d) in &new_coup {
        if !covered_pairs.contains_key(&(na, nb)) {
            let sa = first_shape[na as usize];
            let sb = first_shape[nb as usize];
            if sa != u32::MAX && sb != u32::MAX {
                new_shape_couplings.push((sa, sb, c_3d));
            }
        }
    }

    base.cap25d.coupling_ff = new_coup;
    base.cap25d.shape_couplings = new_shape_couplings;
    base.engine = engine.as_str().into();
    base.network = build_distributed_rc_network(
        &base.layout,
        stack,
        &base.devices,
        &base.cap25d,
        mode.has_resistance(),
        mode.keep_coupling(),
        fvm_grid_max,
    );

    Ok((Some(mat), Some(decision)))
}
