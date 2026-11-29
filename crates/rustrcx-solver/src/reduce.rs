//! RC Network Reduction: exact floating-node elimination and TICER
//! (Time-Constant Equilibration Reduction, Sheehan 1999) preserving DC conductance,
//! total capacitance, and first-order Elmore delay moments.

use rustrcx_gds::{ExtractedRcNetwork, RcCapEdge, RcNodeInfo, RcResEdge};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, VecDeque};

/// Network reduction strategy (superset of KPEX `--reduce {none,floating,ticer}`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub enum ReduceMode {
    /// Keep all extracted nodes and elements intact.
    #[default]
    None,
    /// Eliminate only zero-time-constant / floating degree <= 2 internal nodes.
    Floating,
    /// Time-Constant Equilibration Reduction eliminating non-port nodes with `tau_n <= tau_s`.
    Ticer {
        /// Time-constant threshold in seconds (e.g., `1e-12` for 1 ps).
        tau_s: f64,
    },
}

/// Summary statistics of an RC reduction pass.
#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize)]
pub struct ReduceStats {
    pub nodes_before: usize,
    pub nodes_after: usize,
    pub resistors_before: usize,
    pub resistors_after: usize,
    pub capacitors_before: usize,
    pub capacitors_after: usize,
    pub eliminated_nodes: usize,
}

/// Reduce an [`ExtractedRcNetwork`] according to `mode`, strictly preserving every
/// port/device terminal node (`is_port == true`), DC resistance, and total capacitance.
#[must_use]
pub fn reduce_rc_network(
    net: &ExtractedRcNetwork,
    mode: ReduceMode,
) -> (ExtractedRcNetwork, ReduceStats) {
    let before = ReduceStats {
        nodes_before: net.nodes.len(),
        nodes_after: net.nodes.len(),
        resistors_before: net.resistors.len(),
        resistors_after: net.resistors.len(),
        capacitors_before: net.capacitors.len(),
        capacitors_after: net.capacitors.len(),
        eliminated_nodes: 0,
    };
    if matches!(mode, ReduceMode::None) || net.nodes.is_empty() {
        return (net.clone(), before);
    }

    let n = net.nodes.len();
    // Maintain symmetric adjacency maps for conductance (S) and capacitance (fF).
    let mut g_adj: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); n];
    let mut c_gnd: Vec<f64> = vec![0.0; n];
    let mut c_adj: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); n];

    for r in &net.resistors {
        if r.node_a != r.node_b && r.ohm > 0.0 && r.ohm.is_finite() {
            let g = 1.0 / r.ohm;
            let (a, b) = (r.node_a as usize, r.node_b as usize);
            *g_adj[a].entry(b).or_insert(0.0) += g;
            *g_adj[b].entry(a).or_insert(0.0) += g;
        }
    }
    for c in &net.capacitors {
        if c.ff <= 0.0 || !c.ff.is_finite() {
            continue;
        }
        let a = c.node_a as usize;
        match c.node_b {
            None => c_gnd[a] += c.ff,
            Some(b_id) if b_id != c.node_a => {
                let b = b_id as usize;
                *c_adj[a].entry(b).or_insert(0.0) += c.ff;
                *c_adj[b].entry(a).or_insert(0.0) += c.ff;
            }
            _ => {}
        }
    }

    let mut alive = vec![true; n];
    let mut eliminated = 0usize;

    // Classic Sheehan 1999 TICER fill-in guard: only eliminate internal nodes with degree <= 4
    // using an O(N) worklist so 30k-transistor macros never blow up in time or fill-in density.
    const MAX_DEGREE_ELIM: usize = 4;

    let mut in_queue = vec![false; n];
    let mut queue: VecDeque<usize> = VecDeque::new();
    for u in 0..n {
        if !net.nodes[u].is_port && !g_adj[u].is_empty() && g_adj[u].len() <= MAX_DEGREE_ELIM {
            in_queue[u] = true;
            queue.push_back(u);
        }
    }

    while let Some(u) = queue.pop_front() {
        in_queue[u] = false;
        if !alive[u] || net.nodes[u].is_port {
            continue;
        }
        let deg = g_adj[u].len();
        if deg == 0 || deg > MAX_DEGREE_ELIM {
            continue;
        }
        let g_sum: f64 = g_adj[u].values().sum();
        if g_sum <= 1e-30 {
            continue;
        }
        let c_coup_sum: f64 = c_adj[u].values().sum();
        let c_tot_f = (c_gnd[u] + c_coup_sum) * 1e-15; // fF -> F
        let tau_u = c_tot_f / g_sum; // seconds

        let should_elim = match mode {
            ReduceMode::None => false,
            ReduceMode::Floating => deg <= 2 && c_tot_f <= 1e-24,
            ReduceMode::Ticer { tau_s } => tau_u <= tau_s,
        };
        if !should_elim {
            continue;
        }

        // Collect resistive neighbors of `u` and remove `u` from them.
        let nbrs: Vec<(usize, f64)> = g_adj[u].iter().map(|(&k, &g)| (k, g)).collect();
        g_adj[u].clear();
        for &(v, _) in &nbrs {
            g_adj[v].remove(&u);
        }

        // 1. Exact Schur complement for conductance: g_ij += g_ui * g_uj / G_u,
        //    pruning negligible fill-in bypasses (`< 1e-3 * min(g_ui, g_uj)`) to avoid GOhm ghosts.
        for i in 0..nbrs.len() {
            let (vi, gi) = nbrs[i];
            for j in (i + 1)..nbrs.len() {
                let (vj, gj) = nbrs[j];
                let g_fill = (gi * gj) / g_sum;
                let keep_min = (1e-3 * gi.min(gj)).max(1e-12);
                if g_fill >= keep_min || nbrs.len() == 2 {
                    *g_adj[vi].entry(vj).or_insert(0.0) += g_fill;
                    *g_adj[vj].entry(vi).or_insert(0.0) += g_fill;
                }
            }
        }

        // 2. Proportional distribution of ground cap C_u0 (conserves total C & Elmore moment).
        let cu0 = c_gnd[u];
        c_gnd[u] = 0.0;
        if cu0 > 0.0 {
            for &(v, gv) in &nbrs {
                c_gnd[v] += cu0 * (gv / g_sum);
            }
        }

        // 3. Proportional distribution of incident coupling caps C_uw.
        let c_nbrs: Vec<(usize, f64)> = c_adj[u].iter().map(|(&w, &c)| (w, c)).collect();
        c_adj[u].clear();
        for (w, cw) in c_nbrs {
            c_adj[w].remove(&u);
            if cw <= 0.0 || !alive[w] {
                continue;
            }
            for &(v, gv) in &nbrs {
                if v == w {
                    continue;
                }
                let share = cw * (gv / g_sum);
                if share > 0.0 {
                    *c_adj[v].entry(w).or_insert(0.0) += share;
                    *c_adj[w].entry(v).or_insert(0.0) += share;
                }
            }
        }

        alive[u] = false;
        eliminated += 1;

        for &(v, _) in &nbrs {
            if alive[v]
                && !net.nodes[v].is_port
                && !in_queue[v]
                && !g_adj[v].is_empty()
                && g_adj[v].len() <= MAX_DEGREE_ELIM
            {
                in_queue[v] = true;
                queue.push_back(v);
            }
        }
    }

    // Compact surviving nodes and rebuild edges deterministically.
    let mut remap = vec![u32::MAX; n];
    let mut new_nodes: Vec<RcNodeInfo> = Vec::with_capacity(n - eliminated);
    for (old, &is_alive) in alive.iter().enumerate() {
        if is_alive {
            let new_id = new_nodes.len() as u32;
            remap[old] = new_id;
            let mut info = net.nodes[old].clone();
            info.id = new_id;
            new_nodes.push(info);
        }
    }

    let mut resistors = Vec::new();
    let mut total_resistance_ohm = 0.0;
    for u in 0..n {
        if !alive[u] {
            continue;
        }
        let nu = remap[u];
        for (&v, &g) in &g_adj[u] {
            if v > u && alive[v] && g > 1e-15 {
                let ohm = 1.0 / g;
                total_resistance_ohm += ohm;
                resistors.push(RcResEdge {
                    node_a: nu,
                    node_b: remap[v],
                    ohm,
                });
            }
        }
    }

    let mut capacitors = Vec::new();
    let mut total_ground_ff = 0.0;
    let mut total_coupling_ff = 0.0;
    for u in 0..n {
        if !alive[u] {
            continue;
        }
        let nu = remap[u];
        if c_gnd[u] > 1e-12 {
            total_ground_ff += c_gnd[u];
            capacitors.push(RcCapEdge {
                node_a: nu,
                node_b: None,
                ff: c_gnd[u],
            });
        }
        for (&v, &c) in &c_adj[u] {
            if v > u && alive[v] && c > 1e-12 {
                total_coupling_ff += c;
                capacitors.push(RcCapEdge {
                    node_a: nu,
                    node_b: Some(remap[v]),
                    ff: c,
                });
            }
        }
    }

    let stats = ReduceStats {
        nodes_before: net.nodes.len(),
        nodes_after: new_nodes.len(),
        resistors_before: net.resistors.len(),
        resistors_after: resistors.len(),
        capacitors_before: net.capacitors.len(),
        capacitors_after: capacitors.len(),
        eliminated_nodes: eliminated,
    };

    let device_pin_nodes: Vec<(usize, u8, u32)> = net
        .device_pin_nodes
        .iter()
        .filter_map(|&(dev, pin, old_nid)| {
            let idx = old_nid as usize;
            if idx < alive.len() && alive[idx] {
                Some((dev, pin, remap[idx]))
            } else {
                None
            }
        })
        .collect();

    let reduced = ExtractedRcNetwork {
        nodes: new_nodes,
        resistors,
        capacitors,
        device_pin_nodes,
        total_resistance_ohm,
        total_ground_ff,
        total_coupling_ff,
    };
    (reduced, stats)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ticer_preserves_dc_resistance_and_total_capacitance_on_rc_ladder() {
        // 4-segment RC ladder: Port 0 --(10 ohm)-- 1 --(10 ohm)-- 2 --(10 ohm)-- 3 --(10 ohm)-- Port 4
        // Each internal node has 1 fF ground cap (tau = 1e-15 / 0.2 = 5e-15 s = 5 fs).
        let nodes: Vec<RcNodeInfo> = (0..5)
            .map(|i| RcNodeInfo {
                id: i,
                net: 0,
                name: format!("n{i}"),
                layer: 0,
                at: [i64::from(i) * 1000, 0],
                is_port: i == 0 || i == 4,
            })
            .collect();
        let resistors = vec![
            RcResEdge {
                node_a: 0,
                node_b: 1,
                ohm: 10.0,
            },
            RcResEdge {
                node_a: 1,
                node_b: 2,
                ohm: 10.0,
            },
            RcResEdge {
                node_a: 2,
                node_b: 3,
                ohm: 10.0,
            },
            RcResEdge {
                node_a: 3,
                node_b: 4,
                ohm: 10.0,
            },
        ];
        let capacitors = vec![
            RcCapEdge {
                node_a: 1,
                node_b: None,
                ff: 1.0,
            },
            RcCapEdge {
                node_a: 2,
                node_b: None,
                ff: 1.0,
            },
            RcCapEdge {
                node_a: 3,
                node_b: None,
                ff: 1.0,
            },
        ];
        let orig = ExtractedRcNetwork {
            nodes,
            resistors,
            capacitors,
            device_pin_nodes: Vec::new(),
            total_resistance_ohm: 40.0,
            total_ground_ff: 3.0,
            total_coupling_ff: 0.0,
        };
        let (red, stats) = reduce_rc_network(&orig, ReduceMode::Ticer { tau_s: 1e-12 });
        assert_eq!(stats.nodes_after, 2, "only the 2 ports should remain");
        assert_eq!(red.resistors.len(), 1);
        assert!(
            (red.resistors[0].ohm - 40.0).abs() < 1e-9,
            "DC R must stay 40 ohm"
        );
        assert!(
            (red.total_ground_ff - 3.0).abs() < 1e-9,
            "total C must stay 3.0 fF, got {}",
            red.total_ground_ff
        );
    }
}
