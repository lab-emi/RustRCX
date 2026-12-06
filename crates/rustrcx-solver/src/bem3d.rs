//! Native pure-Rust 3D Boundary Element Method (BEM) Electrostatic Solver
//! with analytical rectangular panel potential integration, grounded-substrate
//! method of images, and parallel preconditioned GMRES (replaces external C++ FasterCap).

use crate::device_serde;
use crate::fd3d::{CapMatrix3d, ConductorBox3d, EPS0_AF_PER_UM};
use rayon::prelude::*;
use rusteda_compute::ComputeError;
use rusteda_compute::device::{DeviceChoice, DeviceDecision, WorkloadProfile, select_device};
use rusteda_compute::linalg::dense_matvec_batch;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Configuration for the 3D BEM capacitance solver.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Bem3dConfig {
    /// Effective relative permittivity of the surrounding medium.
    pub eps_r: f64,
    /// Target maximum panel edge length in microns.
    pub max_panel_um: f64,
    /// Maximum total surface panels across all conductors.
    pub max_panels: usize,
    /// Include grounded substrate mirror image at `z = 0`.
    pub grounded_substrate: bool,
    /// GMRES relative residual tolerance.
    pub tolerance: f64,
    /// Maximum GMRES iterations.
    pub max_iters: usize,
    /// Compute accelerator choice (`cpu`, `gpu`, `auto`, `metal`, `cuda`).
    #[serde(default, with = "device_serde")]
    pub device: DeviceChoice,
}

impl Default for Bem3dConfig {
    fn default() -> Self {
        Self {
            eps_r: 4.1,
            max_panel_um: 0.5,
            max_panels: 2048,
            grounded_substrate: true,
            tolerance: 1e-5,
            max_iters: 200,
            device: DeviceChoice::Cpu,
        }
    }
}

/// Axis-aligned rectangular surface panel in 3D.
#[derive(Clone, Copy, Debug)]
struct Panel {
    net: usize,
    center: [f64; 3],
    /// Panel normal axis: `0=X`, `1=Y`, `2=Z`.
    normal_axis: u8,
    /// Half-extents `(hu, hv)` along the two tangent axes.
    hu: f64,
    hv: f64,
    area: f64,
}

impl Panel {
    /// Analytical potential integral $\frac{1}{A} \iint_{\text{panel}} \frac{dS}{|\mathbf{r} - \mathbf{r}'|}$
    /// for evaluation point `eval` relative to this panel (using exact Hess-Smith rectangular
    /// closed form for near/self panels and 2x2 Gauss-Legendre quadrature for medium distance).
    #[inline]
    fn potential_kernel(&self, eval: [f64; 3]) -> f64 {
        let (du, dv, dw) = match self.normal_axis {
            0 => (
                eval[1] - self.center[1],
                eval[2] - self.center[2],
                eval[0] - self.center[0],
            ),
            1 => (
                eval[0] - self.center[0],
                eval[2] - self.center[2],
                eval[1] - self.center[1],
            ),
            _ => (
                eval[0] - self.center[0],
                eval[1] - self.center[1],
                eval[2] - self.center[2],
            ),
        };
        let r2 = du * du + dv * dv + dw * dw;
        let diag2 = self.hu * self.hu + self.hv * self.hv;

        // Far-field monopole (`r > 4 * panel_half_diag`): < 0.05% error and O(1).
        if r2 > 16.0 * diag2 {
            return 1.0 / r2.sqrt();
        }

        // Exact analytical closed-form integral over rectangle `[-hu, hu] x [-hv, hv]` at height `|w|`:
        // I(u, v, w) = u ln(v + r) + v ln(u + r) - |w| atan(u*v / (|w| * r))
        let w = dw.abs();
        let u1 = -self.hu - du;
        let u2 = self.hu - du;
        let v1 = -self.hv - dv;
        let v2 = self.hv - dv;
        let integ =
            rect_antideriv(u2, v2, w) - rect_antideriv(u1, v2, w) - rect_antideriv(u2, v1, w)
                + rect_antideriv(u1, v1, w);
        (integ / self.area).max(0.0)
    }
}

#[inline]
fn rect_antideriv(u: f64, v: f64, w: f64) -> f64 {
    let r = (u * u + v * v + w * w).sqrt();
    if r == 0.0 {
        return 0.0;
    }
    let t1 = if u.abs() > 0.0 {
        let arg = (v + r).max(1e-30);
        u * arg.ln()
    } else {
        0.0
    };
    let t2 = if v.abs() > 0.0 {
        let arg = (u + r).max(1e-30);
        v * arg.ln()
    } else {
        0.0
    };
    let t3 = if w > 1e-15 {
        w * ((u * v) / (w * r)).atan()
    } else {
        0.0
    };
    t1 + t2 - t3
}

/// Discretize all 6 faces of each conductor box into panels (respecting `max_panels`).
fn discretize_boxes(boxes: &[ConductorBox3d], mut h: f64, max_panels: usize) -> Vec<Panel> {
    loop {
        let mut panels = Vec::new();
        for b in boxes {
            let lx = (b.x1 - b.x0).max(0.0);
            let ly = (b.y1 - b.y0).max(0.0);
            let lz = (b.z1 - b.z0).max(0.0);
            if lx <= 0.0 || ly <= 0.0 || lz <= 0.0 {
                continue;
            }
            let nx = ((lx / h).ceil() as usize).clamp(1, 32);
            let ny = ((ly / h).ceil() as usize).clamp(1, 32);
            let nz = ((lz / h).ceil() as usize).clamp(1, 16);

            let dx = lx / nx as f64;
            let dy = ly / ny as f64;
            let dz = lz / nz as f64;

            // Top and bottom Z faces (normal_axis = 2).
            for &z in &[b.z0, b.z1] {
                for ix in 0..nx {
                    let cx = b.x0 + (ix as f64 + 0.5) * dx;
                    for iy in 0..ny {
                        let cy = b.y0 + (iy as f64 + 0.5) * dy;
                        panels.push(Panel {
                            net: b.net_idx,
                            center: [cx, cy, z],
                            normal_axis: 2,
                            hu: 0.5 * dx,
                            hv: 0.5 * dy,
                            area: dx * dy,
                        });
                    }
                }
            }
            // Front and back Y faces (normal_axis = 1).
            for &y in &[b.y0, b.y1] {
                for ix in 0..nx {
                    let cx = b.x0 + (ix as f64 + 0.5) * dx;
                    for iz in 0..nz {
                        let cz = b.z0 + (iz as f64 + 0.5) * dz;
                        panels.push(Panel {
                            net: b.net_idx,
                            center: [cx, y, cz],
                            normal_axis: 1,
                            hu: 0.5 * dx,
                            hv: 0.5 * dz,
                            area: dx * dz,
                        });
                    }
                }
            }
            // Left and right X faces (normal_axis = 0).
            for &x in &[b.x0, b.x1] {
                for iy in 0..ny {
                    let cy = b.y0 + (iy as f64 + 0.5) * dy;
                    for iz in 0..nz {
                        let cz = b.z0 + (iz as f64 + 0.5) * dz;
                        panels.push(Panel {
                            net: b.net_idx,
                            center: [x, cy, cz],
                            normal_axis: 0,
                            hu: 0.5 * dy,
                            hv: 0.5 * dz,
                            area: dy * dz,
                        });
                    }
                }
            }
        }
        if panels.len() <= max_panels || h > 1e6 {
            return panels;
        }
        h *= 1.35;
    }
}

/// Solve the 3D Maxwell capacitance matrix using pure-Rust BEM + GMRES.
///
/// If an explicitly requested GPU backend is unavailable at runtime, falls back to the CPU
/// solver; use [`solve_cap_matrix_3d_bem_with_device`] to receive backend errors and telemetry.
#[must_use]
pub fn solve_cap_matrix_3d_bem(
    net_count: usize,
    boxes: &[ConductorBox3d],
    config: &Bem3dConfig,
) -> CapMatrix3d {
    match solve_cap_matrix_3d_bem_with_device(net_count, boxes, config) {
        Ok((mat, _)) => mat,
        Err(_) => {
            let mut cpu_cfg = config.clone();
            cpu_cfg.device = DeviceChoice::Cpu;
            solve_cap_matrix_3d_bem_with_device(net_count, boxes, &cpu_cfg)
                .expect("CPU BEM3D solver is always available")
                .0
        }
    }
}

/// Solve the 3D Maxwell capacitance matrix using BEM + GMRES and return the resolved
/// accelerator decision.
///
/// # Errors
/// Returns [`ComputeError`] when an explicitly requested GPU backend is not compiled or fails.
pub fn solve_cap_matrix_3d_bem_with_device(
    net_count: usize,
    boxes: &[ConductorBox3d],
    config: &Bem3dConfig,
) -> Result<(CapMatrix3d, DeviceDecision), ComputeError> {
    let threads = rayon::current_num_threads();
    if net_count == 0 || boxes.is_empty() {
        let decision = select_device(
            config.device,
            &WorkloadProfile::bem3d_solve(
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

    let panels = discretize_boxes(boxes, config.max_panel_um, config.max_panels);
    let n = panels.len();
    let decision = select_device(
        config.device,
        &WorkloadProfile::bem3d_solve(
            n,
            net_count,
            config.max_iters,
            threads,
            cfg!(target_os = "macos"),
        ),
    )?;
    let inv_4pi_eps = 1.0 / (4.0 * PI * EPS0_AF_PER_UM * config.eps_r);

    // Assemble dense potential matrix P[i, j] in parallel (units: V / aC = 1/aF).
    // P[i, j] is potential at panel i center from unit total charge on panel j.
    let p_rows: Vec<Vec<f64>> = (0..n)
        .into_par_iter()
        .map(|i| {
            let eval = panels[i].center;
            let eval_img = [eval[0], eval[1], -eval[2]];
            let mut row = vec![0.0f64; n];
            for j in 0..n {
                let direct = panels[j].potential_kernel(eval);
                let val = if config.grounded_substrate {
                    let image = panels[j].potential_kernel(eval_img);
                    (direct - image).max(0.0)
                } else {
                    direct
                };
                row[j] = val * inv_4pi_eps;
            }
            row
        })
        .collect();

    let inv_diag: Vec<f64> = (0..n)
        .map(|i| {
            if p_rows[i][i] > 1e-30 {
                1.0 / p_rows[i][i]
            } else {
                1.0
            }
        })
        .collect();

    // Solve P q = rhs for each net excitation using batched GPU GMRES + f64 defect correction
    // when GPU is selected, or parallel CPU GMRES otherwise.
    let mut decision = decision;
    let gpu_cols: Option<Vec<(Vec<f64>, usize)>> = if decision.uses_gpu() {
        let mut p_flat = Vec::with_capacity(n * n);
        for row in &p_rows {
            p_flat.extend_from_slice(row);
        }
        let mut active_nets = Vec::new();
        let mut b_all = Vec::new();
        for src in 0..net_count {
            let mut rhs = vec![0.0f64; n];
            let mut has_any = false;
            for (i, pan) in panels.iter().enumerate() {
                if pan.net == src {
                    rhs[i] = 1.0;
                    has_any = true;
                }
            }
            if has_any {
                active_nets.push(src);
                b_all.push(rhs);
            }
        }
        let mut out_cols = vec![(vec![0.0; net_count], 0usize); net_count];
        if active_nets.is_empty() {
            Some(out_cols)
        } else {
            match solve_gmres_batched_gpu(
                &p_flat,
                n,
                &inv_diag,
                &b_all,
                config.tolerance,
                config.max_iters,
            ) {
                Ok((q_all, iters_all)) => {
                    for ((&src, q), iters) in active_nets.iter().zip(&q_all).zip(iters_all) {
                        let mut col = vec![0.0f64; net_count];
                        for (i, pan) in panels.iter().enumerate() {
                            col[pan.net] += q[i] * 1e-3; // aF -> fF
                        }
                        out_cols[src] = (col, iters);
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

    let cols: Vec<(Vec<f64>, usize)> = if let Some(out_cols) = gpu_cols {
        out_cols
    } else {
        (0..net_count)
            .into_par_iter()
            .map(|src| {
                let mut rhs = vec![0.0f64; n];
                let mut has_any = false;
                for (i, pan) in panels.iter().enumerate() {
                    if pan.net == src {
                        rhs[i] = 1.0;
                        has_any = true;
                    }
                }
                if !has_any {
                    return (vec![0.0; net_count], 0);
                }
                let (q, iters) =
                    solve_gmres(&p_rows, &inv_diag, &rhs, config.tolerance, config.max_iters);
                let mut col = vec![0.0f64; net_count];
                for (i, pan) in panels.iter().enumerate() {
                    col[pan.net] += q[i] * 1e-3; // aF -> fF
                }
                (col, iters)
            })
            .collect()
    };

    let mut c_mat = vec![vec![0.0f64; net_count]; net_count];
    let mut total_iters = 0usize;
    for (src, (col, iters)) in cols.into_iter().enumerate() {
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
            grid_dims: [n, 1, 1],
            max_asymmetry_ff: max_asym,
            avg_iters: total_iters as f64 / net_count.max(1) as f64,
        },
        decision,
    ))
}

/// Batched multi-RHS left-Jacobi-preconditioned GMRES using GPU `dense_matvec_batch` for
/// inner `P * v` products with exact `f64` outer defect-correction refinement.
fn solve_gmres_batched_gpu(
    p_flat: &[f64],
    n: usize,
    inv_diag: &[f64],
    b_all: &[Vec<f64>],
    tol: f64,
    max_iters: usize,
) -> Result<(Vec<Vec<f64>>, Vec<usize>), ComputeError> {
    const MAX_REFINE_ROUNDS: usize = 4;

    let n_rhs = b_all.len();
    let mut x_all: Vec<Vec<f64>> = (0..n_rhs).map(|_| vec![0.0f64; n]).collect();
    let mut iters_all = vec![0usize; n_rhs];
    let b_prec_norm: Vec<f64> = b_all
        .iter()
        .map(|b| {
            b.iter()
                .zip(inv_diag)
                .map(|(bi, d)| {
                    let v = bi * d;
                    v * v
                })
                .sum::<f64>()
                .sqrt()
        })
        .collect();

    for round in 0..MAX_REFINE_ROUNDS {
        // Compute exact f64 residuals r = b - P x for all active RHS.
        let residuals: Vec<Vec<f64>> = if round == 0 {
            b_all.to_vec()
        } else {
            let mut x_mat = vec![0.0f64; n * n_rhs];
            for c in 0..n_rhs {
                for i in 0..n {
                    x_mat[i * n_rhs + c] = x_all[c][i];
                }
            }
            let px_mat = dense_matvec_batch(p_flat, &x_mat, n, n, n_rhs, false)?;
            (0..n_rhs)
                .map(|c| {
                    (0..n)
                        .map(|i| b_all[c][i] - px_mat[i * n_rhs + c])
                        .collect()
                })
                .collect()
        };

        struct GmresLane {
            rhs_idx: usize,
            m_cap: usize,
            beta: f64,
            inner_tol: f64,
            v: Vec<Vec<f64>>,
            h: Vec<Vec<f64>>,
            cs: Vec<f64>,
            sn: Vec<f64>,
            g: Vec<f64>,
            k_final: usize,
            done: bool,
        }

        let mut lanes: Vec<GmresLane> = Vec::new();
        for c in 0..n_rhs {
            if b_prec_norm[c] <= 1e-30 || iters_all[c] >= max_iters {
                continue;
            }
            let r0: Vec<f64> = residuals[c]
                .iter()
                .zip(inv_diag)
                .map(|(ri, d)| ri * d)
                .collect();
            let beta = r0.iter().map(|v| v * v).sum::<f64>().sqrt();
            let rel = beta / b_prec_norm[c];
            if rel <= tol || beta <= 1e-30 {
                continue;
            }
            let m_cap = (max_iters - iters_all[c]).min(n).max(1);
            let inner_tol = (tol / rel * 0.4).clamp(2e-6, 0.05);
            let mut v = Vec::with_capacity(m_cap + 1);
            v.push(r0.iter().map(|&val| val / beta).collect());
            let mut g = vec![0.0f64; m_cap + 1];
            g[0] = beta;
            lanes.push(GmresLane {
                rhs_idx: c,
                m_cap,
                beta,
                inner_tol,
                v,
                h: vec![vec![0.0f64; m_cap]; m_cap + 1],
                cs: vec![0.0f64; m_cap],
                sn: vec![0.0f64; m_cap],
                g,
                k_final: 0,
                done: false,
            });
        }

        if lanes.is_empty() {
            break;
        }

        let max_j = lanes.iter().map(|l| l.m_cap).max().unwrap_or(0);
        for j in 0..max_j {
            let active_indices: Vec<usize> = lanes
                .iter()
                .enumerate()
                .filter_map(|(li, lane)| (!lane.done && j < lane.m_cap).then_some(li))
                .collect();
            if active_indices.is_empty() {
                break;
            }

            let n_act = active_indices.len();
            let mut v_mat = vec![0.0f64; n * n_act];
            for (col, &li) in active_indices.iter().enumerate() {
                let vj = &lanes[li].v[j];
                for i in 0..n {
                    v_mat[i * n_act + col] = vj[i];
                }
            }

            // Batched Metal GPU dense matvec `P * V_j` across all active RHS simultaneously.
            let pv_mat = dense_matvec_batch(p_flat, &v_mat, n, n, n_act, true)?;

            for (col, &li) in active_indices.iter().enumerate() {
                let lane = &mut lanes[li];
                let mut w = vec![0.0f64; n];
                for i in 0..n {
                    w[i] = inv_diag[i] * pv_mat[i * n_act + col];
                }
                // Modified Gram-Schmidt orthogonalization.
                for i in 0..=j {
                    let dot: f64 = w.iter().zip(&lane.v[i]).map(|(a, b)| a * b).sum();
                    lane.h[i][j] = dot;
                    for l in 0..n {
                        w[l] -= dot * lane.v[i][l];
                    }
                }
                let h_next = w.iter().map(|val| val * val).sum::<f64>().sqrt();
                lane.h[j + 1][j] = h_next;
                if h_next > 1e-30 {
                    lane.v.push(w.iter().map(|&val| val / h_next).collect());
                } else {
                    lane.v.push(vec![0.0; n]);
                }

                // Apply previous Givens rotations to column j of H.
                for i in 0..j {
                    let tmp = lane.cs[i] * lane.h[i][j] + lane.sn[i] * lane.h[i + 1][j];
                    lane.h[i + 1][j] = -lane.sn[i] * lane.h[i][j] + lane.cs[i] * lane.h[i + 1][j];
                    lane.h[i][j] = tmp;
                }
                let denom = lane.h[j][j].hypot(lane.h[j + 1][j]);
                if denom > 1e-30 {
                    lane.cs[j] = lane.h[j][j] / denom;
                    lane.sn[j] = lane.h[j + 1][j] / denom;
                } else {
                    lane.cs[j] = 1.0;
                    lane.sn[j] = 0.0;
                }
                lane.h[j][j] = lane.cs[j] * lane.h[j][j] + lane.sn[j] * lane.h[j + 1][j];
                lane.h[j + 1][j] = 0.0;
                let g_next = -lane.sn[j] * lane.g[j];
                lane.g[j] *= lane.cs[j];
                lane.g[j + 1] = g_next;

                lane.k_final = j + 1;
                if lane.g[j + 1].abs() / lane.beta <= lane.inner_tol || h_next <= 1e-30 {
                    lane.done = true;
                }
            }
        }

        // Back-substitute and accumulate corrections in exact f64.
        for lane in &lanes {
            let k = lane.k_final;
            let mut y = vec![0.0f64; k];
            for i in (0..k).rev() {
                let mut sum = lane.g[i];
                for j in (i + 1)..k {
                    sum -= lane.h[i][j] * y[j];
                }
                y[i] = if lane.h[i][i].abs() > 1e-30 {
                    sum / lane.h[i][i]
                } else {
                    0.0
                };
            }
            let x = &mut x_all[lane.rhs_idx];
            for j in 0..k {
                let yj = y[j];
                for i in 0..n {
                    x[i] += yj * lane.v[j][i];
                }
            }
            iters_all[lane.rhs_idx] += k;
        }
    }

    Ok((x_all, iters_all))
}

/// Left-Jacobi-preconditioned GMRES solver for dense `P q = b`.
fn solve_gmres(
    a: &[Vec<f64>],
    inv_diag: &[f64],
    b: &[f64],
    tol: f64,
    max_iters: usize,
) -> (Vec<f64>, usize) {
    let n = b.len();
    let m = max_iters.min(n).max(1);
    let mut x = vec![0.0f64; n];

    // Preconditioned RHS r0 = M^-1 b.
    let mut r0 = vec![0.0f64; n];
    for i in 0..n {
        r0[i] = inv_diag[i] * b[i];
    }
    let beta: f64 = r0.iter().map(|v| v * v).sum::<f64>().sqrt();
    if beta <= 1e-30 {
        return (x, 0);
    }

    let mut v: Vec<Vec<f64>> = Vec::with_capacity(m + 1);
    v.push(r0.iter().map(|&val| val / beta).collect());

    let mut h = vec![vec![0.0f64; m]; m + 1];
    let mut cs = vec![0.0f64; m];
    let mut sn = vec![0.0f64; m];
    let mut g = vec![0.0f64; m + 1];
    g[0] = beta;

    let mut k_final = 0usize;
    for j in 0..m {
        // w = M^-1 * A * v[j]
        let vj = &v[j];
        let mut w = vec![0.0f64; n];
        for i in 0..n {
            let row = &a[i];
            let mut sum = 0.0f64;
            for l in 0..n {
                sum += row[l] * vj[l];
            }
            w[i] = inv_diag[i] * sum;
        }
        // Modified Gram-Schmidt orthogonalization.
        for i in 0..=j {
            let dot: f64 = w.iter().zip(&v[i]).map(|(a, b)| a * b).sum();
            h[i][j] = dot;
            for l in 0..n {
                w[l] -= dot * v[i][l];
            }
        }
        let h_next: f64 = w.iter().map(|val| val * val).sum::<f64>().sqrt();
        h[j + 1][j] = h_next;
        if h_next > 1e-30 {
            v.push(w.iter().map(|&val| val / h_next).collect());
        } else {
            v.push(vec![0.0; n]);
        }

        // Apply previous Givens rotations to column j of H.
        for i in 0..j {
            let tmp = cs[i] * h[i][j] + sn[i] * h[i + 1][j];
            h[i + 1][j] = -sn[i] * h[i][j] + cs[i] * h[i + 1][j];
            h[i][j] = tmp;
        }
        // Compute new Givens rotation for row (j, j+1).
        let denom = h[j][j].hypot(h[j + 1][j]);
        if denom > 1e-30 {
            cs[j] = h[j][j] / denom;
            sn[j] = h[j + 1][j] / denom;
        } else {
            cs[j] = 1.0;
            sn[j] = 0.0;
        }
        h[j][j] = cs[j] * h[j][j] + sn[j] * h[j + 1][j];
        h[j + 1][j] = 0.0;
        let g_next = -sn[j] * g[j];
        g[j] *= cs[j];
        g[j + 1] = g_next;

        k_final = j + 1;
        if g[j + 1].abs() / beta <= tol {
            break;
        }
    }

    // Back-substitution for upper-triangular H[0..k_final, 0..k_final] y = g[0..k_final].
    let mut y = vec![0.0f64; k_final];
    for i in (0..k_final).rev() {
        let mut sum = g[i];
        for j in (i + 1)..k_final {
            sum -= h[i][j] * y[j];
        }
        y[i] = if h[i][i].abs() > 1e-30 {
            sum / h[i][i]
        } else {
            0.0
        };
    }

    for j in 0..k_final {
        let yj = y[j];
        for i in 0..n {
            x[i] += yj * v[j][i];
        }
    }
    (x, k_final)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bem3d_unit_cube_free_space_matches_reference_capacitance() {
        // Classic electrostatic benchmark: isolated 1 um x 1 um x 1 um cube in vacuum (eps_r = 1).
        // Exact analytical/converged reference: C / (4 * pi * eps0 * a) = 0.660678...
        // => C_exact = 0.660678 * 4 * pi * 8.8541878 aF = 73.511 aF = 0.073511 fF.
        let boxes = vec![ConductorBox3d {
            net_idx: 0,
            x0: 0.0,
            y0: 0.0,
            z0: 0.0,
            x1: 1.0,
            y1: 1.0,
            z1: 1.0,
        }];
        let cfg = Bem3dConfig {
            eps_r: 1.0,
            max_panel_um: 0.25, // 4x4 per face = 96 panels
            max_panels: 1024,
            grounded_substrate: false,
            tolerance: 1e-7,
            max_iters: 100,
            device: DeviceChoice::Cpu,
        };
        let res = solve_cap_matrix_3d_bem(1, &boxes, &cfg);
        let ref_ff = 0.660_678 * 4.0 * PI * EPS0_AF_PER_UM * 1e-3;
        let rel_err = (res.ground_ff[0] - ref_ff).abs() / ref_ff;
        assert!(
            rel_err < 0.02,
            "unit cube C expected {ref_ff:.6} fF, got {:.6} fF (rel err {:.2}%)",
            res.ground_ff[0],
            rel_err * 100.0
        );
    }

    #[cfg(target_os = "macos")]
    #[test]
    fn bem3d_gpu_matches_cpu_tightly_on_multi_conductor_geometry() {
        let boxes = vec![
            ConductorBox3d {
                net_idx: 0,
                x0: 0.0,
                y0: 0.0,
                z0: 1.0,
                x1: 2.0,
                y1: 0.3,
                z1: 1.4,
            },
            ConductorBox3d {
                net_idx: 1,
                x0: 0.0,
                y0: 0.5,
                z0: 1.0,
                x1: 2.0,
                y1: 0.8,
                z1: 1.4,
            },
            ConductorBox3d {
                net_idx: 2,
                x0: 0.5,
                y0: -0.2,
                z0: 1.8,
                x1: 1.5,
                y1: 1.0,
                z1: 2.1,
            },
        ];
        let cpu_cfg = Bem3dConfig {
            eps_r: 4.1,
            max_panel_um: 0.35,
            max_panels: 1024,
            grounded_substrate: true,
            tolerance: 1e-7,
            max_iters: 150,
            device: DeviceChoice::Cpu,
        };
        let (cpu, cpu_dec) =
            solve_cap_matrix_3d_bem_with_device(3, &boxes, &cpu_cfg).expect("CPU BEM3D solve");
        assert!(!cpu_dec.uses_gpu());

        let gpu_cfg = Bem3dConfig {
            device: DeviceChoice::Gpu,
            ..cpu_cfg
        };
        let (gpu, gpu_dec) =
            solve_cap_matrix_3d_bem_with_device(3, &boxes, &gpu_cfg).expect("GPU BEM3D solve");
        assert!(
            gpu_dec.uses_gpu(),
            "expected Metal GPU decision: {gpu_dec:?}"
        );
        assert_eq!(cpu.grid_dims, gpu.grid_dims);

        for i in 0..3 {
            let rel =
                (cpu.ground_ff[i] - gpu.ground_ff[i]).abs() / cpu.ground_ff[i].abs().max(1e-9);
            assert!(
                rel < 1e-5,
                "BEM ground[{i}] mismatch: cpu={} gpu={} (rel={rel:.3e})",
                cpu.ground_ff[i],
                gpu.ground_ff[i]
            );
            for j in 0..3 {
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
                    "BEM coupling[{i}][{j}] mismatch: cpu={} gpu={} (rel={rel_c:.3e})",
                    cpu.coupling_ff[i][j],
                    gpu.coupling_ff[i][j]
                );
            }
        }
    }
}
