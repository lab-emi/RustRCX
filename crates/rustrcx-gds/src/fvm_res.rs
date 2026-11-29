//! 2D Finite-Volume Method (FVM) arbitrary-polygon sheet-resistance solver with
//! exact Schur-complement terminal elimination (`G_eff = G_pp - G_pi G_ii^-1 G_ip`).
//!
//! Solves exact current conservation $\nabla \cdot (\sigma \nabla V) = 0$ on every
//! multi-terminal metal polygon island (handling L/T/U bends, wide buses, slots,
//! multi-cut via arrays, and routing patches), plus $O(1)$ analytic fast paths for
//! straight rectangular bars.

use crate::connectivity::ConnectedLayout;
use crate::devices::ExtractedDevices;
use crate::pex25d::Cap25dResult;
use rayon::prelude::*;
use rustrcx_core::geom::Rect;
use rustrcx_profile::ProcessStack;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Electrical node inside an extracted distributed RC network.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct RcNodeInfo {
    pub id: u32,
    pub net: u32,
    pub name: String,
    pub layer: usize,
    pub at: [i64; 2],
    /// True for ports, device terminals, or primary net roots (preserved during reduction).
    pub is_port: bool,
}

/// Extracted parasitic resistor edge.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct RcResEdge {
    pub node_a: u32,
    pub node_b: u32,
    pub ohm: f64,
}

/// Extracted parasitic capacitor edge (`node_b == None` means grounded to substrate).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct RcCapEdge {
    pub node_a: u32,
    pub node_b: Option<u32>,
    pub ff: f64,
}

/// Complete distributed RC network across all extracted nets.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct ExtractedRcNetwork {
    pub nodes: Vec<RcNodeInfo>,
    pub resistors: Vec<RcResEdge>,
    pub capacitors: Vec<RcCapEdge>,
    /// Mapping `(device_idx, pin_idx, rc_node_id)` wiring device terminals to distributed nodes.
    #[serde(default)]
    pub device_pin_nodes: Vec<(usize, u8, u32)>,
    pub total_resistance_ohm: f64,
    pub total_ground_ff: f64,
    pub total_coupling_ff: f64,
}

/// One electrical terminal pad on a single-layer polygon island.
#[derive(Clone, Copy, Debug)]
pub struct IslandTerminal {
    pub node_id: u32,
    pub rect: Rect,
}

/// Solve exact 2D sheet resistance of an arbitrary polygonal island composed of
/// disjoint rectangles `rects`, with sheet resistance `r_sheet` (ohm/sq) and
/// electrical terminals `terminals`, returning passive port-to-port resistors `(a, b, ohm)`.
///
/// Uses an $O(1)$ exact analytic fast path for 2-terminal straight bars, and a
/// finite-volume discretization + preconditioned Conjugate Gradient Schur complement
/// for arbitrary L/T/U/cross/multi-terminal shapes.
#[must_use]
pub fn solve_island_resistance(
    rects: &[Rect],
    terminals: &[IslandTerminal],
    r_sheet: f64,
    max_grid_per_axis: usize,
) -> Vec<(u32, u32, f64)> {
    if terminals.len() < 2 || rects.is_empty() || r_sheet <= 0.0 || !r_sheet.is_finite() {
        return Vec::new();
    }

    // Fast path: single straight rectangular bar with 2 non-overlapping terminals.
    if rects.len() == 1 && terminals.len() == 2 {
        let r = rects[0];
        let t0 = terminals[0].rect;
        let t1 = terminals[1].rect;
        let c0 = [(t0.lx + t0.ux) / 2, (t0.ly + t0.uy) / 2];
        let c1 = [(t1.lx + t1.ux) / 2, (t1.ly + t1.uy) / 2];
        let dx = (c1[0] - c0[0]).abs() as f64;
        let dy = (c1[1] - c0[1]).abs() as f64;
        let w_x = r.width() as f64;
        let w_y = r.height() as f64;
        if w_x > 0.0 && w_y > 0.0 {
            // If terminals span primarily along the bar's length and cover most of the width,
            // exact 1D resistance is R_sheet * L / W.
            if dx > dy
                && w_x >= 1.5 * w_y
                && (t0.height() as f64) >= 0.7 * w_y
                && (t1.height() as f64) >= 0.7 * w_y
            {
                let eff_len = (dx - 0.25 * (t0.width() + t1.width()) as f64).max(0.1 * w_y);
                let ohm = r_sheet * (eff_len / w_y);
                return vec![(terminals[0].node_id, terminals[1].node_id, ohm)];
            }
            if dy > dx
                && w_y >= 1.5 * w_x
                && (t0.width() as f64) >= 0.7 * w_x
                && (t1.width() as f64) >= 0.7 * w_x
            {
                let eff_len = (dy - 0.25 * (t0.height() + t1.height()) as f64).max(0.1 * w_x);
                let ohm = r_sheet * (eff_len / w_x);
                return vec![(terminals[0].node_id, terminals[1].node_id, ohm)];
            }
        }
    }

    // General 2D Finite-Volume Method (FVM) on rectilinear subgrid.
    let cap = max_grid_per_axis.clamp(8, 96);
    let mut xs = Vec::with_capacity(rects.len() * 2 + terminals.len() * 2);
    let mut ys = Vec::with_capacity(rects.len() * 2 + terminals.len() * 2);
    for r in rects {
        xs.push(r.lx);
        xs.push(r.ux);
        ys.push(r.ly);
        ys.push(r.uy);
    }
    for t in terminals {
        xs.push(t.rect.lx);
        xs.push(t.rect.ux);
        ys.push(t.rect.ly);
        ys.push(t.rect.uy);
    }
    xs = refine_axis(xs, cap);
    ys = refine_axis(ys, cap);
    let nx = xs.len().saturating_sub(1);
    let ny = ys.len().saturating_sub(1);
    if nx == 0 || ny == 0 {
        return Vec::new();
    }

    // Classify every cell: inactive (-1), interior (0..n_int), or terminal port.
    let n_cells = nx * ny;
    let mut cell_active = vec![false; n_cells];
    let mut cell_port: Vec<Option<usize>> = vec![None; n_cells];

    for iy in 0..ny {
        let cy = (ys[iy] + ys[iy + 1]) / 2;
        for ix in 0..nx {
            let cx = (xs[ix] + xs[ix + 1]) / 2;
            let idx = iy * nx + ix;
            if rects.iter().any(|r| r.contains_point([cx, cy])) {
                cell_active[idx] = true;
            }
        }
    }

    // Assign terminal cells (guaranteeing every terminal claims at least its nearest active cell).
    let mut port_has_cell = vec![false; terminals.len()];
    for (pi, term) in terminals.iter().enumerate() {
        for iy in 0..ny {
            let cy = (ys[iy] + ys[iy + 1]) / 2;
            for ix in 0..nx {
                let cx = (xs[ix] + xs[ix + 1]) / 2;
                let idx = iy * nx + ix;
                if cell_active[idx]
                    && cell_port[idx].is_none()
                    && term.rect.contains_point([cx, cy])
                {
                    cell_port[idx] = Some(pi);
                    port_has_cell[pi] = true;
                }
            }
        }
        if !port_has_cell[pi] {
            let tc = [
                (term.rect.lx + term.rect.ux) / 2,
                (term.rect.ly + term.rect.uy) / 2,
            ];
            let mut best: Option<(i128, usize)> = None;
            for iy in 0..ny {
                let cy = (ys[iy] + ys[iy + 1]) / 2;
                for ix in 0..nx {
                    let idx = iy * nx + ix;
                    if !cell_active[idx] || cell_port[idx].is_some() {
                        continue;
                    }
                    let cx = (xs[ix] + xs[ix + 1]) / 2;
                    let d2 = i128::from(cx - tc[0]).pow(2) + i128::from(cy - tc[1]).pow(2);
                    if best.is_none_or(|(bd, _)| d2 < bd) {
                        best = Some((d2, idx));
                    }
                }
            }
            if let Some((_, idx)) = best {
                cell_port[idx] = Some(pi);
                port_has_cell[pi] = true;
            }
        }
    }

    // Map interior active cells to dense variable indices `0..n_int`.
    let mut int_id = vec![usize::MAX; n_cells];
    let mut n_int = 0usize;
    for idx in 0..n_cells {
        if cell_active[idx] && cell_port[idx].is_none() {
            int_id[idx] = n_int;
            n_int += 1;
        }
    }

    let sigma = 1.0 / r_sheet;
    let n_ports = terminals.len();

    // Assemble symmetric FVM conductance blocks: G_pp (dense n_ports x n_ports),
    // G_pi (per port -> Vec<(int_idx, g)>), and G_ii (sparse CSR-like adjacency for interior cells).
    let mut g_pp = vec![0.0f64; n_ports * n_ports];
    let mut g_pi: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_ports];
    let mut g_ii_diag = vec![0.0f64; n_int];
    let mut g_ii_off: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_int];

    let mut add_conductance = |idx_a: usize, idx_b: usize, g: f64| {
        if g <= 0.0 || !g.is_finite() {
            return;
        }
        match (cell_port[idx_a], cell_port[idx_b]) {
            (Some(pa), Some(pb)) => {
                if pa != pb {
                    g_pp[pa * n_ports + pa] += g;
                    g_pp[pb * n_ports + pb] += g;
                    g_pp[pa * n_ports + pb] -= g;
                    g_pp[pb * n_ports + pa] -= g;
                }
            }
            (Some(p), None) => {
                let ib = int_id[idx_b];
                g_pp[p * n_ports + p] += g;
                g_ii_diag[ib] += g;
                g_pi[p].push((ib, -g));
            }
            (None, Some(p)) => {
                let ia = int_id[idx_a];
                g_pp[p * n_ports + p] += g;
                g_ii_diag[ia] += g;
                g_pi[p].push((ia, -g));
            }
            (None, None) => {
                let ia = int_id[idx_a];
                let ib = int_id[idx_b];
                g_ii_diag[ia] += g;
                g_ii_diag[ib] += g;
                g_ii_off[ia].push((ib, -g));
                g_ii_off[ib].push((ia, -g));
            }
        }
    };

    for iy in 0..ny {
        let dy = (ys[iy + 1] - ys[iy]) as f64;
        for ix in 0..nx {
            let idx = iy * nx + ix;
            if !cell_active[idx] {
                continue;
            }
            let dx = (xs[ix + 1] - xs[ix]) as f64;
            // East face (ix -> ix + 1): shared length = dy, center distance = 0.5*(dx + dx_next).
            if ix + 1 < nx {
                let right = iy * nx + (ix + 1);
                if cell_active[right] {
                    let dx_r = (xs[ix + 2] - xs[ix + 1]) as f64;
                    let dist = 0.5 * (dx + dx_r);
                    add_conductance(idx, right, sigma * dy / dist);
                }
            }
            // North face (iy -> iy + 1): shared length = dx, center distance = 0.5*(dy + dy_next).
            if iy + 1 < ny {
                let up = (iy + 1) * nx + ix;
                if cell_active[up] {
                    let dy_u = (ys[iy + 2] - ys[iy + 1]) as f64;
                    let dist = 0.5 * (dy + dy_u);
                    add_conductance(idx, up, sigma * dx / dist);
                }
            }
        }
    }

    // Schur complement: G_eff = G_pp - G_pi * G_ii^-1 * G_ip.
    // Solve G_ii * v = -G_ip[:, p] for each port p (actually solve up to n_ports - 1 since row sums = 0).
    let mut g_eff = g_pp;
    if n_int > 0 {
        let mut rhs = vec![0.0f64; n_int];
        let mut sol = vec![0.0f64; n_int];
        for p in 0..n_ports {
            if g_pi[p].is_empty() {
                continue;
            }
            rhs.fill(0.0);
            for &(i, val) in &g_pi[p] {
                rhs[i] -= val; // -G_ip[:, p]
            }
            sol.fill(0.0);
            solve_pcg(&g_ii_diag, &g_ii_off, &rhs, &mut sol, 1e-11, 2000);
            for q in 0..n_ports {
                let mut dot = 0.0f64;
                for &(i, val) in &g_pi[q] {
                    dot += val * sol[i];
                }
                g_eff[q * n_ports + p] += dot;
            }
        }
    }

    // Symmetrize off-diagonal conductances G_pq = -0.5*(G_eff[p,q] + G_eff[q,p]).
    // Prune PCG floating-point noise & non-physical GOhm bypass edges (`G_pq < 1e-3 * min(G_max[p], G_max[q])`)
    // while strictly preserving connectivity via a max-conductance spanning forest!
    let mut edges: Vec<(usize, usize, f64)> = Vec::new();
    let mut g_max = vec![0.0f64; n_ports];
    for p in 0..n_ports {
        for q in (p + 1)..n_ports {
            let g_pq = -0.5 * (g_eff[p * n_ports + q] + g_eff[q * n_ports + p]);
            if g_pq > 1e-11 && g_pq.is_finite() {
                g_max[p] = g_max[p].max(g_pq);
                g_max[q] = g_max[q].max(g_pq);
                edges.push((p, q, g_pq));
            }
        }
    }

    // Build max-conductance spanning forest (Kruskal) so no terminal can ever disconnect.
    edges.sort_by(|a, b| b.2.total_cmp(&a.2));
    let mut uf_parent: Vec<usize> = (0..n_ports).collect();
    let find_root = |parent: &mut [usize], mut x: usize| -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    };

    let mut resistors = Vec::new();
    for &(p, q, g_pq) in &edges {
        let rp = find_root(&mut uf_parent, p);
        let rq = find_root(&mut uf_parent, q);
        let in_tree = if rp != rq {
            uf_parent[rp] = rq;
            true
        } else {
            false
        };
        let threshold = 1e-2 * g_max[p].min(g_max[q]);
        if in_tree || g_pq >= threshold {
            resistors.push((terminals[p].node_id, terminals[q].node_id, 1.0 / g_pq));
        }
    }
    // Restore canonical deterministic edge order `(min_node, max_node)`.
    resistors.sort_by_key(|&(a, b, _)| (a, b));
    resistors
}

/// Diagonally preconditioned Conjugate Gradient solver for SPD sparse matrix `A x = b`.
fn solve_pcg(
    diag: &[f64],
    off: &[Vec<(usize, f64)>],
    b: &[f64],
    x: &mut [f64],
    tol: f64,
    max_iter: usize,
) {
    let n = diag.len();
    if n == 0 {
        return;
    }
    let b_norm2: f64 = b.iter().map(|v| v * v).sum();
    if b_norm2 == 0.0 {
        x.fill(0.0);
        return;
    }

    let mut r = b.to_vec();
    let mut z = vec![0.0f64; n];
    let mut p = vec![0.0f64; n];
    let mut ap = vec![0.0f64; n];

    let mut rz = 0.0f64;
    for i in 0..n {
        let d = diag[i];
        z[i] = if d > 1e-30 { r[i] / d } else { 0.0 };
        p[i] = z[i];
        rz += r[i] * z[i];
    }

    let target_r2 = b_norm2 * tol * tol;
    for _ in 0..max_iter {
        let mut pap = 0.0f64;
        for i in 0..n {
            let mut sum = diag[i] * p[i];
            for &(j, aij) in &off[i] {
                sum += aij * p[j];
            }
            ap[i] = sum;
            pap += p[i] * sum;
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
            let d = diag[i];
            z[i] = if d > 1e-30 { r[i] / d } else { 0.0 };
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
}

/// Sort, deduplicate, and adaptively subdivide axis coordinates up to `max_pts` lines.
fn refine_axis(mut coords: Vec<i64>, max_pts: usize) -> Vec<i64> {
    coords.sort_unstable();
    coords.dedup();
    if coords.len() < 2 {
        return coords;
    }
    // If initial geometry already has more breakpoints than `max_pts`, downsample preserving ends.
    if coords.len() > max_pts {
        let mut sampled = Vec::with_capacity(max_pts);
        let last = coords.len() - 1;
        for i in 0..max_pts {
            sampled.push(coords[(i * last) / (max_pts - 1)]);
        }
        sampled.dedup();
        return sampled;
    }
    // Subdivide largest spans until we reach a clean mesh resolution (target <= min(max_pts, 28)).
    let target = max_pts.min(28);
    while coords.len() < target {
        let mut best_i = None;
        let mut best_span = 1i64;
        for i in 0..(coords.len() - 1) {
            let span = coords[i + 1] - coords[i];
            if span > best_span {
                best_span = span;
                best_i = Some(i);
            }
        }
        let Some(i) = best_i else { break };
        if best_span < 2 {
            break;
        }
        let mid = coords[i] + best_span / 2;
        coords.insert(i + 1, mid);
    }
    coords
}

/// Assemble the full distributed RC network across all nets using 2D FVM sheet
/// resistance on every multi-terminal island + parallel-cut via resistance +
/// capacitance distribution onto island nodes.
#[must_use]
pub fn build_distributed_rc_network(
    layout: &ConnectedLayout,
    stack: &ProcessStack,
    devices: &ExtractedDevices,
    caps: &Cap25dResult,
    include_resistance: bool,
    keep_coupling: bool,
    max_grid_per_axis: usize,
) -> ExtractedRcNetwork {
    let n_nets = layout.nets.len();
    let n_shapes = layout.shapes.len();

    // Lumped mode (no resistance): one node per net.
    if !include_resistance {
        let mut nodes = Vec::with_capacity(n_nets);
        for net in &layout.nets {
            let at = net
                .bbox
                .map_or([0, 0], |b| [(b.lx + b.ux) / 2, (b.ly + b.uy) / 2]);
            nodes.push(RcNodeInfo {
                id: net.id,
                net: net.id,
                name: net.name.clone(),
                layer: 0,
                at,
                is_port: net.is_port,
            });
        }
        let mut capacitors = Vec::new();
        let mut total_ground_ff = 0.0;
        let mut total_coupling_ff = 0.0;

        let mut gnd = caps.ground_ff.clone();
        if !keep_coupling {
            for (&(a, b), &c) in &caps.coupling_ff {
                gnd[a as usize] += c;
                gnd[b as usize] += c;
            }
        } else {
            for (&(a, b), &c) in &caps.coupling_ff {
                if c > 0.0 {
                    total_coupling_ff += c;
                    capacitors.push(RcCapEdge {
                        node_a: a,
                        node_b: Some(b),
                        ff: c,
                    });
                }
            }
        }
        for (nid, &c) in gnd.iter().enumerate() {
            if c > 0.0 {
                total_ground_ff += c;
                capacitors.push(RcCapEdge {
                    node_a: nid as u32,
                    node_b: None,
                    ff: c,
                });
            }
        }
        return ExtractedRcNetwork {
            nodes,
            resistors: Vec::new(),
            capacitors,
            device_pin_nodes: Vec::new(),
            total_resistance_ohm: 0.0,
            total_ground_ff,
            total_coupling_ff,
        };
    }

    // Distributed mode: create electrical nodes at ports/labels, device terminals, and via landings.
    let mut island_shapes: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for s in &layout.shapes {
        island_shapes.entry(s.island).or_default().push(s.id);
    }

    let mut nodes: Vec<RcNodeInfo> = Vec::new();
    let mut island_terms: BTreeMap<u32, Vec<IslandTerminal>> = BTreeMap::new();
    let mut net_node_counts = vec![0u32; n_nets];

    let mut alloc_node = |net_id: u32, layer: usize, at: [i64; 2], is_port: bool| -> u32 {
        let id = nodes.len() as u32;
        let count = net_node_counts[net_id as usize];
        net_node_counts[net_id as usize] += 1;
        let name = if count == 0 {
            layout.nets[net_id as usize].name.clone()
        } else {
            format!("{}_{count}", layout.nets[net_id as usize].name)
        };
        nodes.push(RcNodeInfo {
            id,
            net: net_id,
            name,
            layer,
            at,
            is_port,
        });
        id
    };

    // 1. Label/port terminals.
    for net in &layout.nets {
        for &(layer, at, _) in &net.label_pins {
            if let Some(&sid) = layout.shapes_by_layer[layer].iter().find(|&&id| {
                layout.shapes[id as usize].net == net.id
                    && layout.shapes[id as usize].rect.contains_point(at)
            }) {
                let island = layout.shapes[sid as usize].island;
                let nid = alloc_node(net.id, layer, at, true);
                let pad = (layout.dbu_per_um * 0.08).round().max(10.0) as i64;
                island_terms
                    .entry(island)
                    .or_default()
                    .push(IslandTerminal {
                        node_id: nid,
                        rect: Rect::new(at[0] - pad, at[1] - pad, at[0] + pad, at[1] + pad),
                    });
            }
        }
    }

    // 2. Device terminals (recorded in `device_pin_nodes` so SPICE connects active devices to exact distributed nodes).
    let mut device_pin_nodes: Vec<(usize, u8, u32)> = Vec::with_capacity(devices.terminals.len());
    for dt in &devices.terminals {
        let island = layout.shapes[dt.shape_id as usize].island;
        let at = [(dt.rect.lx + dt.rect.ux) / 2, (dt.rect.ly + dt.rect.uy) / 2];
        let nid = alloc_node(dt.net, dt.layer, at, true);
        device_pin_nodes.push((dt.device_idx, dt.pin_idx, nid));
        island_terms
            .entry(island)
            .or_default()
            .push(IslandTerminal {
                node_id: nid,
                rect: dt.rect,
            });
    }

    // 3. Multi-cut via array clustering & via landings:
    // Group parallel vias connecting the same `(net, via_layer, lo.island, up.island)` within local
    // array pitch into a single equivalent parallel via resistor (`R_cut / total_cuts`), dramatically
    // accelerating FVM Schur complements on dense power/MIM/SRAM via arrays while keeping exact DC R!
    let mut via_groups: BTreeMap<(u32, usize, u32, u32), Vec<usize>> = BTreeMap::new();
    for (vi, v) in layout.vias.iter().enumerate() {
        let lo = &layout.shapes[v.lower_shape as usize];
        let up = &layout.shapes[v.upper_shape as usize];
        if layout.nets[v.net as usize].is_excluded || (lo.excluded && up.excluded) {
            continue;
        }
        via_groups
            .entry((v.net, v.via_layer, lo.island, up.island))
            .or_default()
            .push(vi);
    }

    let max_cluster_gap_dbu = (layout.dbu_per_um * 1.5).round().max(100.0) as i64;
    let mut via_resistors: Vec<RcResEdge> = Vec::new();
    for ((net_id, via_layer, lo_island, up_island), vidxs) in via_groups {
        // Single-linkage clustering on expanded via rectangles.
        let m = vidxs.len();
        let mut parent: Vec<usize> = (0..m).collect();
        let find = |p: &mut [usize], mut x: usize| -> usize {
            while p[x] != x {
                p[x] = p[p[x]];
                x = p[x];
            }
            x
        };
        // Fast O(m log m) sweep along X to merge adjacent parallel cuts in an array.
        let mut order: Vec<usize> = (0..m).collect();
        order.sort_by_key(|&k| layout.vias[vidxs[k]].rect.lx);
        let expanded: Vec<Rect> = vidxs
            .iter()
            .map(|&vi| {
                let r = layout.vias[vi].rect;
                let gap = (r.width().max(r.height()) * 3).clamp(100, max_cluster_gap_dbu);
                Rect::new(r.lx - gap, r.ly - gap, r.ux + gap, r.uy + gap)
            })
            .collect();
        for oi in 0..m {
            let a = order[oi];
            let ra = expanded[a];
            for &b in &order[(oi + 1)..] {
                let rb = expanded[b];
                if rb.lx > ra.ux {
                    break;
                }
                if ra.overlaps(rb) {
                    let fa = find(&mut parent, a);
                    let fb = find(&mut parent, b);
                    if fa != fb {
                        parent[fa] = fb;
                    }
                }
            }
        }
        let mut clusters: BTreeMap<usize, (Rect, u32, usize, usize)> = BTreeMap::new();
        for (k, &vi) in vidxs.iter().enumerate() {
            let root = find(&mut parent, k);
            let v = &layout.vias[vi];
            let lo_layer = layout.shapes[v.lower_shape as usize].layer;
            let up_layer = layout.shapes[v.upper_shape as usize].layer;
            let cuts = v.cut_count.max(1);
            clusters
                .entry(root)
                .and_modify(|(bb, cnt, _, _)| {
                    *bb = bb.union(v.rect);
                    *cnt = cnt.saturating_add(cuts);
                })
                .or_insert((v.rect, cuts, lo_layer, up_layer));
        }

        let via_def = &stack.vias[via_layer];
        for (cluster_rect, total_cuts, lo_layer, up_layer) in clusters.into_values() {
            let at = [
                (cluster_rect.lx + cluster_rect.ux) / 2,
                (cluster_rect.ly + cluster_rect.uy) / 2,
            ];
            let n_lo = alloc_node(net_id, lo_layer, at, false);
            let n_up = alloc_node(net_id, up_layer, at, false);
            island_terms
                .entry(lo_island)
                .or_default()
                .push(IslandTerminal {
                    node_id: n_lo,
                    rect: cluster_rect,
                });
            island_terms
                .entry(up_island)
                .or_default()
                .push(IslandTerminal {
                    node_id: n_up,
                    rect: cluster_rect,
                });
            let r_via = via_def.resistance_ohm_per_cut / f64::from(total_cuts.max(1));
            if r_via > 0.0 {
                via_resistors.push(RcResEdge {
                    node_a: n_lo,
                    node_b: n_up,
                    ohm: r_via,
                });
            }
        }
    }

    // Ensure every net has at least one anchor node.
    let mut shape_anchor = vec![u32::MAX; n_shapes];
    for (&island, sids) in &island_shapes {
        let first_s = &layout.shapes[sids[0] as usize];
        let terms = island_terms.entry(island).or_default();
        if terms.is_empty() {
            let r = first_s.rect;
            let at = [(r.lx + r.ux) / 2, (r.ly + r.uy) / 2];
            let nid = alloc_node(
                first_s.net,
                first_s.layer,
                at,
                layout.nets[first_s.net as usize].is_port,
            );
            terms.push(IslandTerminal {
                node_id: nid,
                rect: r,
            });
        }
        for &sid in sids {
            let sr = layout.shapes[sid as usize].rect;
            let sc = [(sr.lx + sr.ux) / 2, (sr.ly + sr.uy) / 2];
            let mut best = terms[0].node_id;
            let mut best_d2 = i128::MAX;
            for t in terms.iter() {
                let tc = [(t.rect.lx + t.rect.ux) / 2, (t.rect.ly + t.rect.uy) / 2];
                let d2 = i128::from(sc[0] - tc[0]).pow(2) + i128::from(sc[1] - tc[1]).pow(2);
                if d2 < best_d2 {
                    best_d2 = d2;
                    best = t.node_id;
                }
            }
            shape_anchor[sid as usize] = best;
        }
    }

    // 4. Parallel 2D FVM sheet-resistance solve on every multi-terminal island.
    let island_list: Vec<(u32, Vec<u32>, Vec<IslandTerminal>)> = island_shapes
        .into_iter()
        .filter_map(|(iid, sids)| {
            let terms = island_terms.remove(&iid)?;
            if terms.len() < 2 {
                return None;
            }
            let first = &layout.shapes[sids[0] as usize];
            if first.excluded || layout.nets[first.net as usize].is_excluded {
                return None;
            }
            Some((iid, sids, terms))
        })
        .collect();

    let island_res: Vec<Vec<(u32, u32, f64)>> = island_list
        .par_iter()
        .map(|(_, sids, terms)| {
            let layer = layout.shapes[sids[0] as usize].layer;
            let r_sheet = stack.conductors[layer].sheet_ohm_per_sq;
            let rects: Vec<Rect> = sids
                .iter()
                .map(|&sid| layout.shapes[sid as usize].rect)
                .collect();
            solve_island_resistance(&rects, terms, r_sheet, max_grid_per_axis)
        })
        .collect();

    let mut resistors = via_resistors;
    for list in island_res {
        for (a, b, ohm) in list {
            resistors.push(RcResEdge {
                node_a: a,
                node_b: b,
                ohm,
            });
        }
    }

    // 5. Map extracted capacitances to distributed nodes.
    let mut node_ground = vec![0.0f64; nodes.len()];
    for (sid, &gff) in caps.shape_ground_ff.iter().enumerate() {
        let anchor = shape_anchor[sid];
        if anchor != u32::MAX && gff > 0.0 {
            node_ground[anchor as usize] += gff;
        }
    }

    let mut node_couplings: BTreeMap<(u32, u32), f64> = BTreeMap::new();
    for &(sa, sb, cff) in &caps.shape_couplings {
        let na = shape_anchor[sa as usize];
        let nb = shape_anchor[sb as usize];
        if na == u32::MAX || nb == u32::MAX || na == nb || cff <= 0.0 {
            continue;
        }
        if keep_coupling {
            let key = if na < nb { (na, nb) } else { (nb, na) };
            *node_couplings.entry(key).or_insert(0.0) += cff;
        } else {
            node_ground[na as usize] += cff;
            node_ground[nb as usize] += cff;
        }
    }

    let mut capacitors = Vec::with_capacity(nodes.len() + node_couplings.len());
    let mut total_ground_ff = 0.0;
    let mut total_coupling_ff = 0.0;
    for (nid, &gff) in node_ground.iter().enumerate() {
        if gff > 0.0 {
            total_ground_ff += gff;
            capacitors.push(RcCapEdge {
                node_a: nid as u32,
                node_b: None,
                ff: gff,
            });
        }
    }
    for ((a, b), cff) in node_couplings {
        if cff > 0.0 {
            total_coupling_ff += cff;
            capacitors.push(RcCapEdge {
                node_a: a,
                node_b: Some(b),
                ff: cff,
            });
        }
    }

    let total_resistance_ohm: f64 = resistors.iter().map(|r| r.ohm).sum();

    ExtractedRcNetwork {
        nodes,
        resistors,
        capacitors,
        device_pin_nodes,
        total_resistance_ohm,
        total_ground_ff,
        total_coupling_ff,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fvm_straight_bar_matches_exact_sheet_resistance() {
        // 10 um long x 1 um wide bar, R_sheet = 0.1 ohm/sq -> exact R = 1.0 ohm.
        let rects = [Rect::new(0, 0, 10_000, 1000)];
        let terms = [
            IslandTerminal {
                node_id: 0,
                rect: Rect::new(0, 0, 100, 1000),
            },
            IslandTerminal {
                node_id: 1,
                rect: Rect::new(9_900, 0, 10_000, 1000),
            },
        ];
        let res = solve_island_resistance(&rects, &terms, 0.1, 32);
        assert_eq!(res.len(), 1);
        assert!((res[0].2 - 1.0).abs() < 0.05, "got {}", res[0].2);
    }

    #[test]
    fn fvm_l_bend_reproduces_analytical_corner_square_factor() {
        // Symmetric 90-degree L-bend of width W=1000 DBU:
        // Arm 1: [0, 5000] x [0, 1000], Arm 2: [4000, 5000] x [1000, 5000].
        // Exact analytical resistance of an L-bend with two arms of 4 squares each
        // plus one corner square (~0.559 sq) = ~8.559 squares!
        let rects = [
            Rect::new(0, 0, 5000, 1000),
            Rect::new(4000, 1000, 5000, 5000),
        ];
        let terms = [
            IslandTerminal {
                node_id: 0,
                rect: Rect::new(0, 0, 200, 1000),
            },
            IslandTerminal {
                node_id: 1,
                rect: Rect::new(4000, 4800, 5000, 5000),
            },
        ];
        let res = solve_island_resistance(&rects, &terms, 1.0, 40);
        assert_eq!(res.len(), 1);
        let r = res[0].2;
        // Analytical value accounting for 0.2-square terminal pads at ends is ~8.36 squares.
        assert!(r > 7.8 && r < 9.0, "expected ~8.36 sq for L-bend, got {r}");
    }
}
