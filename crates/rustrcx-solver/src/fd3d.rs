//! Native pure-Rust 3D Layered-Dielectric Finite-Volume Laplace Electrostatic Solver.
//!
//! Solves $\nabla \cdot (\varepsilon(\mathbf{r}) \nabla \phi) = 0$ on a non-uniform
//! geometrically graded 3D rectilinear grid aligned strictly with every conductor
//! box face and every dielectric stratum boundary ($z_k, \varepsilon_r$).
//!
//! - Exact discrete flux conservation guarantees a symmetric positive-definite
//!   Maxwell capacitance matrix $C_{ij}$ (`C[i][i] > 0`, `C[i][j] <= 0` for `i != j`,
//!   `|C[i][j] - C[j][i]| ~ solver tolerance`).
//! - Multi-threaded across nets and slices via `rayon`, 100% safe Rust.

use crate::device_serde;
use rayon::prelude::*;
use rusteda_compute::ComputeError;
use rusteda_compute::device::{DeviceChoice, DeviceDecision, WorkloadProfile, select_device};
use rusteda_compute::linalg::{Fd3dGrid, fd3d_multi_rhs_pcg};
use rustrcx_profile::DielectricLayer;
use serde::{Deserialize, Serialize};

/// Vacuum permittivity in `aF/um` ($\varepsilon_0 \approx 8.854187817\text{ aF}/\mu\text{m}$).
pub const EPS0_AF_PER_UM: f64 = 8.854_187_817;

/// Axis-aligned 3D conductor box in microns belonging to logical net `net_idx`.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct ConductorBox3d {
    pub net_idx: usize,
    pub x0: f64,
    pub y0: f64,
    pub z0: f64,
    pub x1: f64,
    pub y1: f64,
    pub z1: f64,
}

/// Configuration for the 3D finite-volume electrostatic solver.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Fd3dConfig {
    /// Minimum grid spacing near conductor edges in microns.
    pub h_min_um: f64,
    /// Maximum grid spacing in far-field padding in microns.
    pub h_max_um: f64,
    /// Geometric grading ratio between adjacent grid cells (`1.1..=1.6`).
    pub growth_ratio: f64,
    /// Horizontal & top padding beyond conductor bounding box in microns.
    pub pad_um: f64,
    /// Maximum grid lines along any single axis (prevents runaway RAM).
    pub max_axis_pts: usize,
    /// Relative residual tolerance for PCG convergence.
    pub tolerance: f64,
    /// Maximum PCG iterations per net excitation.
    pub max_iters: usize,
    /// If true, outer side/top domain walls are grounded Dirichlet; if false, zero-flux Neumann.
    pub grounded_outer_walls: bool,
    /// Compute accelerator choice (`cpu`, `gpu`, `auto`, `metal`, `cuda`).
    #[serde(default, with = "device_serde")]
    pub device: DeviceChoice,
}

impl Default for Fd3dConfig {
    fn default() -> Self {
        Self {
            h_min_um: 0.08,
            h_max_um: 1.5,
            growth_ratio: 1.35,
            pad_um: 3.0,
            max_axis_pts: 64,
            tolerance: 1e-7,
            max_iters: 2500,
            grounded_outer_walls: false,
            device: DeviceChoice::Cpu,
        }
    }
}

/// Full 3D Maxwell capacitance matrix result (values in femtofarads `fF`).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CapMatrix3d {
    pub net_count: usize,
    /// Ground capacitance `C_g[i] = sum_j C_maxwell[i][j]` (`fF`, to `z=0` substrate).
    pub ground_ff: Vec<f64>,
    /// Symmetric coupling capacitance matrix (`coupling_ff[i][j] = -C_maxwell[i][j] >= 0`, `fF`).
    pub coupling_ff: Vec<Vec<f64>>,
    /// Grid dimensions `[nx, ny, nz]` (or panel count for BEM).
    pub grid_dims: [usize; 3],
    /// Maximum symmetry error `max |C_ij - C_ji|` (`fF`).
    pub max_asymmetry_ff: f64,
    /// Average solver iterations per net.
    pub avg_iters: f64,
}

impl CapMatrix3d {
    /// Total capacitance of net `i` (`ground + sum_{j != i} coupling[i][j]`, `fF`).
    #[must_use]
    pub fn net_total_ff(&self, i: usize) -> f64 {
        let coup: f64 = (0..self.net_count)
            .filter(|&j| j != i)
            .map(|j| self.coupling_ff[i][j])
            .sum();
        self.ground_ff[i] + coup
    }
}

/// Build a non-uniform 1D graded grid anchored on `anchors` spanning `[lo, hi]`.
fn build_graded_axis(
    anchors: &[f64],
    lo: f64,
    hi: f64,
    h_min: f64,
    h_max: f64,
    ratio: f64,
    max_pts: usize,
) -> Vec<f64> {
    let mut pts = Vec::with_capacity(anchors.len() + 16);
    pts.push(lo);
    pts.push(hi);
    for &a in anchors {
        if a >= lo && a <= hi && a.is_finite() {
            pts.push(a);
        }
    }
    pts.sort_by(f64::total_cmp);
    let eps = (h_min * 1e-3).max(1e-7);
    let mut base = Vec::with_capacity(pts.len());
    for p in pts {
        if base.last().is_none_or(|&prev| (p - prev) > eps) {
            base.push(p);
        }
    }
    if base.len() >= max_pts {
        // Keep ends and evenly sample anchors if the input has too many unique planes.
        let mut out = Vec::with_capacity(max_pts);
        let last = base.len() - 1;
        for i in 0..max_pts {
            out.push(base[(i * last) / (max_pts - 1)]);
        }
        out.dedup_by(|a, b| (*a - *b).abs() <= eps);
        return out;
    }

    // Refine each interval geometrically from both anchor ends toward its midpoint.
    let mut refined = Vec::with_capacity(max_pts);
    for win in base.windows(2) {
        let (a, b) = (win[0], win[1]);
        refined.push(a);
        let span = b - a;
        if span <= h_min * 1.4 {
            continue;
        }
        let mut left = Vec::new();
        let mut right = Vec::new();
        let mut x_l = a;
        let mut x_r = b;
        let mut h = h_min;
        while (x_r - x_l) > 2.2 * h {
            x_l += h;
            x_r -= h;
            left.push(x_l);
            right.push(x_r);
            h = (h * ratio).min(h_max);
        }
        if (x_r - x_l) > 1.4 * h {
            left.push(0.5 * (x_l + x_r));
        }
        refined.extend(left);
        for &xr in right.iter().rev() {
            refined.push(xr);
        }
    }
    refined.push(*base.last().expect("non-empty"));

    // Respect `max_pts` cap while always preserving original anchor lines if possible.
    if refined.len() > max_pts {
        // Coarsen smoothly by increasing target step.
        let scale = (refined.len() as f64 / max_pts as f64).ceil();
        return build_graded_axis(
            anchors,
            lo,
            hi,
            h_min * scale,
            h_max * scale,
            ratio.max(1.4),
            max_pts,
        );
    }
    refined
}

fn eps_r_at(dielectrics: &[DielectricLayer], z: f64) -> f64 {
    for d in dielectrics {
        if z >= d.z_bottom_um && z < d.z_top_um {
            return d.eps_r;
        }
    }
    dielectrics.last().map_or(1.0, |d| d.eps_r)
}

/// Solve the full 3D Maxwell capacitance matrix for `boxes` over grounded substrate `z = 0`
/// embedded in layered `dielectrics`.
///
/// If an explicitly requested GPU backend is unavailable at runtime, falls back to the CPU
/// solver; use [`solve_cap_matrix_3d_fd_with_device`] to receive backend errors and telemetry.
#[must_use]
pub fn solve_cap_matrix_3d_fd(
    net_count: usize,
    boxes: &[ConductorBox3d],
    dielectrics: &[DielectricLayer],
    config: &Fd3dConfig,
) -> CapMatrix3d {
    match solve_cap_matrix_3d_fd_with_device(net_count, boxes, dielectrics, config) {
        Ok((mat, _)) => mat,
        Err(_) => {
            let mut cpu_cfg = config.clone();
            cpu_cfg.device = DeviceChoice::Cpu;
            solve_cap_matrix_3d_fd_with_device(net_count, boxes, dielectrics, &cpu_cfg)
                .expect("CPU FD3D solver is always available")
                .0
        }
    }
}

/// Solve the full 3D Maxwell capacitance matrix and return the resolved accelerator decision.
///
/// # Errors
/// Returns [`ComputeError`] when an explicitly requested GPU backend is not compiled or fails.
pub fn solve_cap_matrix_3d_fd_with_device(
    net_count: usize,
    boxes: &[ConductorBox3d],
    dielectrics: &[DielectricLayer],
    config: &Fd3dConfig,
) -> Result<(CapMatrix3d, DeviceDecision), ComputeError> {
    let threads = rayon::current_num_threads();
    if net_count == 0 || boxes.is_empty() {
        let decision = select_device(
            config.device,
            &WorkloadProfile::fd3d_solve(
                0,
                net_count,
                config.max_iters,
                threads,
                cfg!(target_os = "macos"),
            ),
        )?;
        return Ok((
            CapMatrix3d {
                net_count,
                ground_ff: vec![0.0; net_count],
                coupling_ff: vec![vec![0.0; net_count]; net_count],
                grid_dims: [0, 0, 0],
                max_asymmetry_ff: 0.0,
                avg_iters: 0.0,
            },
            decision,
        ));
    }

    // 1. Collect exact conductor face planes and dielectric interface planes.
    let mut ax = Vec::with_capacity(boxes.len() * 2);
    let mut ay = Vec::with_capacity(boxes.len() * 2);
    let mut az = Vec::with_capacity(boxes.len() * 2 + dielectrics.len() + 2);
    let (mut min_x, mut max_x) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut min_y, mut max_y) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut max_z = 0.0f64;

    for b in boxes {
        ax.push(b.x0);
        ax.push(b.x1);
        ay.push(b.y0);
        ay.push(b.y1);
        az.push(b.z0);
        az.push(b.z1);
        min_x = min_x.min(b.x0);
        max_x = max_x.max(b.x1);
        min_y = min_y.min(b.y0);
        max_y = max_y.max(b.y1);
        max_z = max_z.max(b.z1);
    }
    let z_top = (max_z + config.pad_um.max(max_z * 1.5)).max(2.0);
    for d in dielectrics {
        if d.z_bottom_um > 0.0 && d.z_bottom_um < z_top {
            az.push(d.z_bottom_um);
        }
        if d.z_top_um > 0.0 && d.z_top_um < z_top {
            az.push(d.z_top_um);
        }
    }

    let pad = config.pad_um;
    let xs = build_graded_axis(
        &ax,
        min_x - pad,
        max_x + pad,
        config.h_min_um,
        config.h_max_um,
        config.growth_ratio,
        config.max_axis_pts,
    );
    let ys = build_graded_axis(
        &ay,
        min_y - pad,
        max_y + pad,
        config.h_min_um,
        config.h_max_um,
        config.growth_ratio,
        config.max_axis_pts,
    );
    let zs = build_graded_axis(
        &az,
        0.0,
        z_top,
        config.h_min_um,
        config.h_max_um,
        config.growth_ratio,
        config.max_axis_pts,
    );

    let (nx, ny, nz) = (xs.len(), ys.len(), zs.len());
    let total_nodes = nx * ny * nz;

    // 2. Classify every grid node:
    //    -2 = grounded Dirichlet (substrate z=0, and outer walls if grounded_outer_walls)
    //    -1 = free dielectric node
    //    >=0 = conductor net_idx (Dirichlet fixed potential)
    const FREE: i32 = -1;
    const GROUND: i32 = -2;
    let mut node_kind = vec![FREE; total_nodes];
    let idx3 = |ix: usize, iy: usize, iz: usize| (iz * ny + iy) * nx + ix;

    // Grounded substrate at iz = 0.
    for iy in 0..ny {
        for ix in 0..nx {
            node_kind[idx3(ix, iy, 0)] = GROUND;
        }
    }
    if config.grounded_outer_walls {
        for iz in 0..nz {
            for iy in 0..ny {
                node_kind[idx3(0, iy, iz)] = GROUND;
                node_kind[idx3(nx - 1, iy, iz)] = GROUND;
            }
            for ix in 0..nx {
                node_kind[idx3(ix, 0, iz)] = GROUND;
                node_kind[idx3(ix, ny - 1, iz)] = GROUND;
            }
        }
        for iy in 0..ny {
            for ix in 0..nx {
                node_kind[idx3(ix, iy, nz - 1)] = GROUND;
            }
        }
    }

    // Stamp conductor boxes onto exact grid vertices.
    let eps_tol = (config.h_min_um * 1e-4).max(1e-7);
    for b in boxes {
        if b.net_idx >= net_count {
            continue;
        }
        for iz in 1..nz {
            let z = zs[iz];
            if z < b.z0 - eps_tol || z > b.z1 + eps_tol {
                continue;
            }
            for iy in 0..ny {
                let y = ys[iy];
                if y < b.y0 - eps_tol || y > b.y1 + eps_tol {
                    continue;
                }
                for ix in 0..nx {
                    let x = xs[ix];
                    if x >= b.x0 - eps_tol && x <= b.x1 + eps_tol {
                        node_kind[idx3(ix, iy, iz)] = b.net_idx as i32;
                    }
                }
            }
        }
    }

    // 3. Precompute exact finite-volume symmetric edge weights (conductances in aF)
    //    between every adjacent grid node pair along +X, +Y, +Z!
    //    Each grid cell `(ix, iy, iz)` has uniform permittivity `eps_r(z_mid)` in that stratum.
    let dx: Vec<f64> = xs.windows(2).map(|w| w[1] - w[0]).collect();
    let dy: Vec<f64> = ys.windows(2).map(|w| w[1] - w[0]).collect();
    let dz: Vec<f64> = zs.windows(2).map(|w| w[1] - w[0]).collect();
    let cell_eps: Vec<f64> = (0..(nz - 1))
        .map(|iz| EPS0_AF_PER_UM * eps_r_at(dielectrics, 0.5 * (zs[iz] + zs[iz + 1])))
        .collect();

    // Dual control-volume face areas integrated over the 4 cells sharing each edge!
    // Weight on X-edge `(ix -> ix+1, iy, iz)` = sum over adjacent (dy_half * dz_half * eps) / dx[ix].
    let mut wx = vec![0.0f64; total_nodes]; // edge from (ix,iy,iz) to (ix+1,iy,iz)
    let mut wy = vec![0.0f64; total_nodes]; // edge from (ix,iy,iz) to (ix,iy+1,iz)
    let mut wz = vec![0.0f64; total_nodes]; // edge from (ix,iy,iz) to (ix,iy,iz+1)

    for iz in 0..nz {
        let ez_lo = if iz > 0 {
            0.5 * dz[iz - 1] * cell_eps[iz - 1]
        } else {
            0.0
        };
        let ez_hi = if iz + 1 < nz {
            0.5 * dz[iz] * cell_eps[iz]
        } else {
            0.0
        };
        let ez_sum = ez_lo + ez_hi;

        for iy in 0..ny {
            let hy_lo = if iy > 0 { 0.5 * dy[iy - 1] } else { 0.0 };
            let hy_hi = if iy + 1 < ny { 0.5 * dy[iy] } else { 0.0 };
            let hy_sum = hy_lo + hy_hi;

            for ix in 0..nx {
                let hx_lo = if ix > 0 { 0.5 * dx[ix - 1] } else { 0.0 };
                let hx_hi = if ix + 1 < nx { 0.5 * dx[ix] } else { 0.0 };
                let hx_sum = hx_lo + hx_hi;
                let id = idx3(ix, iy, iz);

                if ix + 1 < nx {
                    wx[id] = (hy_sum * ez_sum) / dx[ix];
                }
                if iy + 1 < ny {
                    wy[id] = (hx_sum * ez_sum) / dy[iy];
                }
                if iz + 1 < nz {
                    wz[id] = (hx_sum * hy_sum * cell_eps[iz]) / dz[iz];
                }
            }
        }
    }

    // Track conductor nodes per net for fast flux integration.
    let mut cond_nodes_by_net: Vec<Vec<usize>> = vec![Vec::new(); net_count];
    for (id, &k) in node_kind.iter().enumerate() {
        if k >= 0 {
            cond_nodes_by_net[k as usize].push(id);
        }
    }

    let stride_z = nx * ny;
    let mut decision = select_device(
        config.device,
        &WorkloadProfile::fd3d_solve(
            total_nodes,
            net_count,
            config.max_iters,
            threads,
            cfg!(target_os = "macos"),
        ),
    )?;

    // 4. Solve one Laplace problem per net: set net `src` to 1V, all others & ground to 0V.
    let gpu_attempt: Option<Vec<(Vec<f64>, usize)>> = if decision.uses_gpu() {
        let mut is_free = vec![0u8; total_nodes];
        let mut diag_dense = vec![0.0f64; total_nodes];
        for id in 0..total_nodes {
            if node_kind[id] == FREE {
                is_free[id] = 1;
                let iz = id / stride_z;
                let rem = id % stride_z;
                let iy = rem / nx;
                let ix = rem % nx;
                let mut d = 0.0;
                if ix > 0 {
                    d += wx[id - 1];
                }
                if ix + 1 < nx {
                    d += wx[id];
                }
                if iy > 0 {
                    d += wy[id - nx];
                }
                if iy + 1 < ny {
                    d += wy[id];
                }
                if iz > 0 {
                    d += wz[id - stride_z];
                }
                if iz + 1 < nz {
                    d += wz[id];
                }
                diag_dense[id] = d;
            }
        }

        let active_nets: Vec<usize> = (0..net_count)
            .filter(|&src| !cond_nodes_by_net[src].is_empty())
            .collect();
        let mut out_cols = vec![(vec![0.0; net_count], 0usize); net_count];
        if active_nets.is_empty() {
            Some(out_cols)
        } else {
            let rhs_list: Vec<Vec<f64>> = active_nets
                .par_iter()
                .map(|&src| {
                    let mut rhs = vec![0.0f64; total_nodes];
                    for &cid in &cond_nodes_by_net[src] {
                        let iz = cid / stride_z;
                        let rem = cid % stride_z;
                        let iy = rem / nx;
                        let ix = rem % nx;
                        if ix > 0 && is_free[cid - 1] != 0 {
                            rhs[cid - 1] += wx[cid - 1];
                        }
                        if ix + 1 < nx && is_free[cid + 1] != 0 {
                            rhs[cid + 1] += wx[cid];
                        }
                        if iy > 0 && is_free[cid - nx] != 0 {
                            rhs[cid - nx] += wy[cid - nx];
                        }
                        if iy + 1 < ny && is_free[cid + nx] != 0 {
                            rhs[cid + nx] += wy[cid];
                        }
                        if iz > 0 && is_free[cid - stride_z] != 0 {
                            rhs[cid - stride_z] += wz[cid - stride_z];
                        }
                        if iz + 1 < nz && is_free[cid + stride_z] != 0 {
                            rhs[cid + stride_z] += wz[cid];
                        }
                    }
                    rhs
                })
                .collect();

            let grid = Fd3dGrid {
                nx,
                ny,
                nz,
                wx: &wx,
                wy: &wy,
                wz: &wz,
                diag: &diag_dense,
                is_free: &is_free,
            };
            match fd3d_multi_rhs_pcg(&grid, &rhs_list, config.tolerance, config.max_iters, true) {
                Ok(gpu_res) => {
                    let active_cols: Vec<(usize, Vec<f64>)> = active_nets
                        .par_iter()
                        .enumerate()
                        .map(|(rhs_idx, &src)| {
                            let sol = &gpu_res.solutions
                                [rhs_idx * total_nodes..(rhs_idx + 1) * total_nodes];
                            let mut phi = sol.to_vec();
                            for &cid in &cond_nodes_by_net[src] {
                                phi[cid] = 1.0;
                            }
                            let col = integrate_maxwell_column(
                                nx,
                                ny,
                                nz,
                                &node_kind,
                                &cond_nodes_by_net,
                                &wx,
                                &wy,
                                &wz,
                                &phi,
                            );
                            (src, col)
                        })
                        .collect();

                    for (src, col) in active_cols {
                        out_cols[src] = (col, gpu_res.total_iters);
                    }
                    Some(out_cols)
                }
                Err(_) if config.device.allows_cpu_fallback() => {
                    decision.selected = rusteda_compute::BackendKind::Cpu;
                    decision.reason = "gpu_runtime_fallback_to_cpu".into();
                    None
                }
                Err(err) => return Err(err),
            }
        }
    } else {
        None
    };

    let columns: Vec<(Vec<f64>, usize)> = if let Some(out_cols) = gpu_attempt {
        out_cols
    } else {
        // Build free-node index map and Jacobi diagonal for compact CPU PCG.
        let mut free_map = vec![usize::MAX; total_nodes];
        let mut free_nodes = Vec::with_capacity(total_nodes);
        for id in 0..total_nodes {
            if node_kind[id] == FREE {
                free_map[id] = free_nodes.len();
                free_nodes.push(id);
            }
        }
        let n_free = free_nodes.len();

        let mut diag = vec![0.0f64; n_free];
        for (fi, &id) in free_nodes.iter().enumerate() {
            let iz = id / stride_z;
            let rem = id % stride_z;
            let iy = rem / nx;
            let ix = rem % nx;
            let mut d = 0.0;
            if ix > 0 {
                d += wx[id - 1];
            }
            if ix + 1 < nx {
                d += wx[id];
            }
            if iy > 0 {
                d += wy[id - nx];
            }
            if iy + 1 < ny {
                d += wy[id];
            }
            if iz > 0 {
                d += wz[id - stride_z];
            }
            if iz + 1 < nz {
                d += wz[id];
            }
            diag[fi] = d;
        }

        (0..net_count)
            .into_par_iter()
            .map(|src| {
                if cond_nodes_by_net[src].is_empty() {
                    return (vec![0.0; net_count], 0);
                }
                // Assemble RHS for free nodes adjacent to `src` (phi_src = 1.0).
                let mut rhs = vec![0.0f64; n_free];
                for &cid in &cond_nodes_by_net[src] {
                    let iz = cid / stride_z;
                    let rem = cid % stride_z;
                    let iy = rem / nx;
                    let ix = rem % nx;
                    if ix > 0 && free_map[cid - 1] != usize::MAX {
                        rhs[free_map[cid - 1]] += wx[cid - 1];
                    }
                    if ix + 1 < nx && free_map[cid + 1] != usize::MAX {
                        rhs[free_map[cid + 1]] += wx[cid];
                    }
                    if iy > 0 && free_map[cid - nx] != usize::MAX {
                        rhs[free_map[cid - nx]] += wy[cid - nx];
                    }
                    if iy + 1 < ny && free_map[cid + nx] != usize::MAX {
                        rhs[free_map[cid + nx]] += wy[cid];
                    }
                    if iz > 0 && free_map[cid - stride_z] != usize::MAX {
                        rhs[free_map[cid - stride_z]] += wz[cid - stride_z];
                    }
                    if iz + 1 < nz && free_map[cid + stride_z] != usize::MAX {
                        rhs[free_map[cid + stride_z]] += wz[cid];
                    }
                }

                // Jacobi-preconditioned Conjugate Gradient on the 3D free-node stencil.
                let mut x = vec![0.0f64; n_free];
                let iters = solve_stencil_pcg(
                    nx,
                    ny,
                    nz,
                    &free_nodes,
                    &free_map,
                    &diag,
                    &wx,
                    &wy,
                    &wz,
                    &rhs,
                    &mut x,
                    config.tolerance,
                    config.max_iters,
                );

                // Reconstruct full potential field `phi` on all grid nodes and integrate exact flux.
                let mut phi = vec![0.0f64; total_nodes];
                for (fi, &id) in free_nodes.iter().enumerate() {
                    phi[id] = x[fi];
                }
                for &cid in &cond_nodes_by_net[src] {
                    phi[cid] = 1.0;
                }

                let col = integrate_maxwell_column(
                    nx,
                    ny,
                    nz,
                    &node_kind,
                    &cond_nodes_by_net,
                    &wx,
                    &wy,
                    &wz,
                    &phi,
                );
                (col, iters)
            })
            .collect()
    };

    // 5. Symmetrize Maxwell matrix and split into positive ground & coupling capacitances.
    let mut c_mat = vec![vec![0.0f64; net_count]; net_count];
    let mut total_iters = 0usize;
    for (src, (col, iters)) in columns.into_iter().enumerate() {
        total_iters += iters;
        for (dst, val) in col.into_iter().enumerate() {
            c_mat[dst][src] = val;
        }
    }

    let mut max_asym = 0.0f64;
    let mut coupling_ff = vec![vec![0.0f64; net_count]; net_count];
    for i in 0..net_count {
        for j in (i + 1)..net_count {
            max_asym = max_asym.max((c_mat[i][j] - c_mat[j][i]).abs());
            let c_ij = (-0.5 * (c_mat[i][j] + c_mat[j][i])).max(0.0);
            coupling_ff[i][j] = c_ij;
            coupling_ff[j][i] = c_ij;
        }
    }

    let mut ground_ff = vec![0.0f64; net_count];
    for i in 0..net_count {
        let sum_coup: f64 = (0..net_count)
            .filter(|&j| j != i)
            .map(|j| coupling_ff[i][j])
            .sum();
        ground_ff[i] = (c_mat[i][i] - sum_coup).max(0.0);
    }

    Ok((
        CapMatrix3d {
            net_count,
            ground_ff,
            coupling_ff,
            grid_dims: [nx, ny, nz],
            max_asymmetry_ff: max_asym,
            avg_iters: total_iters as f64 / net_count.max(1) as f64,
        },
        decision,
    ))
}

/// Integrate exact discrete Gauss flux around every net's conductor surface to form
/// one Maxwell capacitance matrix column (`fF`).
fn integrate_maxwell_column(
    nx: usize,
    ny: usize,
    nz: usize,
    node_kind: &[i32],
    cond_nodes_by_net: &[Vec<usize>],
    wx: &[f64],
    wy: &[f64],
    wz: &[f64],
    phi: &[f64],
) -> Vec<f64> {
    let stride_z = nx * ny;
    let net_count = cond_nodes_by_net.len();
    let mut col = vec![0.0f64; net_count];
    for target in 0..net_count {
        let mut q_af = 0.0f64;
        for &cid in &cond_nodes_by_net[target] {
            let v0 = phi[cid];
            let iz = cid / stride_z;
            let rem = cid % stride_z;
            let iy = rem / nx;
            let ix = rem % nx;
            if ix > 0 && node_kind[cid - 1] != target as i32 {
                q_af += wx[cid - 1] * (v0 - phi[cid - 1]);
            }
            if ix + 1 < nx && node_kind[cid + 1] != target as i32 {
                q_af += wx[cid] * (v0 - phi[cid + 1]);
            }
            if iy > 0 && node_kind[cid - nx] != target as i32 {
                q_af += wy[cid - nx] * (v0 - phi[cid - nx]);
            }
            if iy + 1 < ny && node_kind[cid + nx] != target as i32 {
                q_af += wy[cid] * (v0 - phi[cid + nx]);
            }
            if iz > 0 && node_kind[cid - stride_z] != target as i32 {
                q_af += wz[cid - stride_z] * (v0 - phi[cid - stride_z]);
            }
            if iz + 1 < nz && node_kind[cid + stride_z] != target as i32 {
                q_af += wz[cid] * (v0 - phi[cid + stride_z]);
            }
        }
        col[target] = q_af * 1e-3;
    }
    col
}

fn solve_stencil_pcg(
    nx: usize,
    ny: usize,
    nz: usize,
    free_nodes: &[usize],
    free_map: &[usize],
    diag: &[f64],
    wx: &[f64],
    wy: &[f64],
    wz: &[f64],
    rhs: &[f64],
    x: &mut [f64],
    tol: f64,
    max_iters: usize,
) -> usize {
    let n = free_nodes.len();
    if n == 0 {
        return 0;
    }
    let b_norm2: f64 = rhs.iter().map(|v| v * v).sum();
    if b_norm2 == 0.0 {
        return 0;
    }

    let stride_z = nx * ny;
    let mut r = rhs.to_vec();
    let mut z = vec![0.0f64; n];
    let mut p = vec![0.0f64; n];
    let mut ap = vec![0.0f64; n];
    let mut rz = 0.0f64;
    for i in 0..n {
        let inv_d = if diag[i] > 1e-30 { 1.0 / diag[i] } else { 0.0 };
        z[i] = r[i] * inv_d;
        p[i] = z[i];
        rz += r[i] * z[i];
    }

    let target_r2 = b_norm2 * tol * tol;
    let mut iters = 0;
    for iter in 0..max_iters {
        iters = iter + 1;
        let mut pap = 0.0f64;
        for fi in 0..n {
            let id = free_nodes[fi];
            let iz = id / stride_z;
            let rem = id % stride_z;
            let iy = rem / nx;
            let ix = rem % nx;
            let mut sum = diag[fi] * p[fi];
            if ix > 0 {
                let nb = free_map[id - 1];
                if nb != usize::MAX {
                    sum -= wx[id - 1] * p[nb];
                }
            }
            if ix + 1 < nx {
                let nb = free_map[id + 1];
                if nb != usize::MAX {
                    sum -= wx[id] * p[nb];
                }
            }
            if iy > 0 {
                let nb = free_map[id - nx];
                if nb != usize::MAX {
                    sum -= wy[id - nx] * p[nb];
                }
            }
            if iy + 1 < ny {
                let nb = free_map[id + nx];
                if nb != usize::MAX {
                    sum -= wy[id] * p[nb];
                }
            }
            if iz > 0 {
                let nb = free_map[id - stride_z];
                if nb != usize::MAX {
                    sum -= wz[id - stride_z] * p[nb];
                }
            }
            if iz + 1 < nz {
                let nb = free_map[id + stride_z];
                if nb != usize::MAX {
                    sum -= wz[id] * p[nb];
                }
            }
            ap[fi] = sum;
            pap += p[fi] * sum;
        }
        if pap <= 1e-30 {
            break;
        }
        let alpha = rz / pap;
        let mut r2 = 0.0f64;
        for i in 0..n {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
            r2 += r[i] * r[i];
        }
        if r2 <= target_r2 {
            break;
        }
        let mut rz_next = 0.0f64;
        for i in 0..n {
            let inv_d = if diag[i] > 1e-30 { 1.0 / diag[i] } else { 0.0 };
            z[i] = r[i] * inv_d;
            rz_next += r[i] * z[i];
        }
        if rz <= 1e-30 {
            break;
        }
        let beta = rz_next / rz;
        for i in 0..n {
            p[i] = z[i] + beta * p[i];
        }
        rz = rz_next;
    }
    iters
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parallel_plate_layered_dielectric_matches_exact_analytical_formula() {
        // Infinite parallel-plate capacitor with Neumann side walls (mirror planes):
        // Domain [0, 2] x [0, 2], z=0 grounded substrate, plate at z=1.0..1.2 spanning entire XY.
        // Two dielectric layers: z in [0, 0.5] eps_r=2.0, z in [0.5, 1.0] eps_r=6.0.
        // Exact analytical C = eps0 * A / (0.5/2.0 + 0.5/6.0) = eps0 * 4 / (1/3) = 12 * eps0 aF.
        let dielectrics = vec![
            DielectricLayer {
                name: "d1".into(),
                z_bottom_um: 0.0,
                z_top_um: 0.5,
                eps_r: 2.0,
            },
            DielectricLayer {
                name: "d2".into(),
                z_bottom_um: 0.5,
                z_top_um: 2.0,
                eps_r: 6.0,
            },
        ];
        let boxes = vec![ConductorBox3d {
            net_idx: 0,
            x0: 0.0,
            y0: 0.0,
            z0: 1.0,
            x1: 2.0,
            y1: 2.0,
            z1: 1.2,
        }];
        let cfg = Fd3dConfig {
            pad_um: 0.0, // Plate spans domain -> exact 1D Neumann mirror parallel plate!
            h_min_um: 0.1,
            h_max_um: 0.25,
            tolerance: 1e-10,
            ..Fd3dConfig::default()
        };
        let res = solve_cap_matrix_3d_fd(1, &boxes, &dielectrics, &cfg);
        let exact_ff = (12.0 * EPS0_AF_PER_UM) * 1e-3;
        let rel_err = (res.ground_ff[0] - exact_ff).abs() / exact_ff;
        assert!(
            rel_err < 1e-6,
            "expected {exact_ff} fF, got {} fF (rel err {rel_err})",
            res.ground_ff[0]
        );
    }

    #[test]
    fn two_coupled_wires_produce_symmetric_maxwell_matrix() {
        let dielectrics = vec![DielectricLayer {
            name: "SiO2".into(),
            z_bottom_um: 0.0,
            z_top_um: 20.0,
            eps_r: 4.1,
        }];
        let boxes = vec![
            ConductorBox3d {
                net_idx: 0,
                x0: 0.0,
                y0: 0.0,
                z0: 1.0,
                x1: 4.0,
                y1: 0.2,
                z1: 1.4,
            },
            ConductorBox3d {
                net_idx: 1,
                x0: 0.0,
                y0: 0.4,
                z0: 1.0,
                x1: 4.0,
                y1: 0.6,
                z1: 1.4,
            },
        ];
        let cfg = Fd3dConfig {
            h_min_um: 0.1,
            h_max_um: 1.0,
            pad_um: 2.0,
            max_axis_pts: 36,
            tolerance: 1e-8,
            ..Fd3dConfig::default()
        };
        let res = solve_cap_matrix_3d_fd(2, &boxes, &dielectrics, &cfg);
        assert!(res.ground_ff[0] > 0.05);
        assert!(res.coupling_ff[0][1] > 0.05);
        assert!(
            res.max_asymmetry_ff < 1e-6,
            "asymmetry too high: {}",
            res.max_asymmetry_ff
        );
        // Identical symmetric wires must have identical self & ground capacitances.
        assert!((res.ground_ff[0] - res.ground_ff[1]).abs() < 1e-5);
    }

    #[cfg(target_os = "macos")]
    #[test]
    fn fd3d_gpu_matches_cpu_within_1e_5_on_multi_conductor_geometry() {
        let dielectrics = vec![
            DielectricLayer {
                name: "IMD1".into(),
                z_bottom_um: 0.0,
                z_top_um: 1.5,
                eps_r: 3.9,
            },
            DielectricLayer {
                name: "IMD2".into(),
                z_bottom_um: 1.5,
                z_top_um: 20.0,
                eps_r: 4.3,
            },
        ];
        // Four-conductor multi-layer bus + crossing metal2 strap.
        let boxes = vec![
            ConductorBox3d {
                net_idx: 0,
                x0: 0.0,
                y0: 0.0,
                z0: 0.8,
                x1: 3.0,
                y1: 0.2,
                z1: 1.2,
            },
            ConductorBox3d {
                net_idx: 1,
                x0: 0.0,
                y0: 0.4,
                z0: 0.8,
                x1: 3.0,
                y1: 0.6,
                z1: 1.2,
            },
            ConductorBox3d {
                net_idx: 2,
                x0: 0.0,
                y0: 0.8,
                z0: 0.8,
                x1: 3.0,
                y1: 1.0,
                z1: 1.2,
            },
            ConductorBox3d {
                net_idx: 3,
                x0: 1.0,
                y0: -0.2,
                z0: 1.6,
                x1: 1.4,
                y1: 1.2,
                z1: 2.0,
            },
        ];
        let base_cfg = Fd3dConfig {
            h_min_um: 0.12,
            h_max_um: 1.0,
            pad_um: 2.0,
            max_axis_pts: 32,
            tolerance: 1e-8,
            max_iters: 2500,
            ..Fd3dConfig::default()
        };
        let (cpu, cpu_dec) = solve_cap_matrix_3d_fd_with_device(4, &boxes, &dielectrics, &base_cfg)
            .expect("CPU FD3D solve");
        assert!(!cpu_dec.uses_gpu());

        let gpu_cfg = Fd3dConfig {
            device: DeviceChoice::Gpu,
            ..base_cfg
        };
        let (gpu, gpu_dec) = solve_cap_matrix_3d_fd_with_device(4, &boxes, &dielectrics, &gpu_cfg)
            .expect("GPU FD3D solve");
        assert!(
            gpu_dec.uses_gpu(),
            "expected Metal GPU decision: {gpu_dec:?}"
        );
        assert_eq!(cpu.grid_dims, gpu.grid_dims);

        for i in 0..4 {
            let rel =
                (cpu.ground_ff[i] - gpu.ground_ff[i]).abs() / cpu.ground_ff[i].abs().max(1e-9);
            assert!(
                rel < 1e-5,
                "ground[{i}] mismatch: cpu={} gpu={} (rel={rel:.3e})",
                cpu.ground_ff[i],
                gpu.ground_ff[i]
            );
            for j in 0..4 {
                if i == j {
                    continue;
                }
                let denom = cpu.coupling_ff[i][j]
                    .abs()
                    .max(cpu.ground_ff[i].abs())
                    .max(1e-9);
                let rel_c = (cpu.coupling_ff[i][j] - gpu.coupling_ff[i][j]).abs() / denom;
                assert!(
                    rel_c < 1e-5,
                    "coupling[{i}][{j}] mismatch: cpu={} gpu={} (rel={rel_c:.3e})",
                    cpu.coupling_ff[i][j],
                    gpu.coupling_ff[i][j]
                );
            }
        }
    }
}
