//! Frequency-domain port admittance matrix verifier $Y(j\omega) = G + j\omega C$.
//!
//! Computes exact port admittance matrices via complex Schur complement
//! $Y_{\text{port}}(j\omega) = Y_{pp} - Y_{pi} Y_{ii}^{-1} Y_{ip}$ at DC and
//! logarithmically spaced frequencies, checking relative Frobenius norm error
//! between a reference RC network and a reduced/candidate RC network.

use rustrcx_gds::ExtractedRcNetwork;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, Default)]
struct C64(f64, f64);

impl C64 {
    #[inline]
    fn add(self, o: Self) -> Self {
        Self(self.0 + o.0, self.1 + o.1)
    }
    #[inline]
    fn sub(self, o: Self) -> Self {
        Self(self.0 - o.0, self.1 - o.1)
    }
    #[inline]
    fn mul(self, o: Self) -> Self {
        Self(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
    #[inline]
    fn norm2(self) -> f64 {
        self.0 * self.0 + self.1 * self.1
    }
    #[inline]
    fn div(self, o: Self) -> Self {
        let d = o.norm2();
        if d <= 1e-60 {
            Self(0.0, 0.0)
        } else {
            Self(
                (self.0 * o.0 + self.1 * o.1) / d,
                (self.1 * o.0 - self.0 * o.1) / d,
            )
        }
    }
}

/// Admittance comparison at one frequency point.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub struct FrequencyCheckPoint {
    pub freq_hz: f64,
    pub relative_frobenius_error: f64,
    pub passed: bool,
}

/// Complete multi-frequency admittance verification report.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct AdmittanceCheckReport {
    pub passed: bool,
    pub max_relative_error: f64,
    pub worst_relative_error: f64,
    pub worst_freq_hz: f64,
    pub port_count: usize,
    pub points: Vec<FrequencyCheckPoint>,
}

/// Compute the dense complex port admittance matrix $Y_{\text{port}}(j\omega)$ (in Siemens)
/// for ports ordered by `port_names`.
fn port_admittance_matrix(
    net: &ExtractedRcNetwork,
    port_names: &[String],
    freq_hz: f64,
) -> Vec<Vec<C64>> {
    let n = net.nodes.len();
    let p_count = port_names.len();
    let omega = 2.0 * PI * freq_hz;

    let name_to_port: BTreeMap<&str, usize> = port_names
        .iter()
        .enumerate()
        .map(|(i, s)| (s.as_str(), i))
        .collect();

    let mut is_port_slot = vec![None; n];
    let mut int_nodes = Vec::new();
    for (idx, node) in net.nodes.iter().enumerate() {
        if let Some(&pi) = name_to_port.get(node.name.as_str()) {
            is_port_slot[idx] = Some(pi);
        } else {
            int_nodes.push(idx);
        }
    }
    let m = int_nodes.len();
    let mut int_pos = vec![usize::MAX; n];
    for (k, &orig) in int_nodes.iter().enumerate() {
        int_pos[orig] = k;
    }

    let mut y_pp = vec![vec![C64::default(); p_count]; p_count];
    let mut y_pi = vec![vec![C64::default(); m]; p_count];
    let mut y_ii = vec![vec![C64::default(); m]; m];

    let mut stamp = |u: usize, v: Option<usize>, y: C64| {
        let mut add_entry = |a: usize, b: usize, val: C64| match (is_port_slot[a], is_port_slot[b])
        {
            (Some(pa), Some(pb)) => y_pp[pa][pb] = y_pp[pa][pb].add(val),
            (Some(pa), None) => y_pi[pa][int_pos[b]] = y_pi[pa][int_pos[b]].add(val),
            (None, Some(_)) => {} // Symmetric: Y_ip = Y_pi^T
            (None, None) => y_ii[int_pos[a]][int_pos[b]] = y_ii[int_pos[a]][int_pos[b]].add(val),
        };
        add_entry(u, u, y);
        if let Some(vb) = v {
            add_entry(vb, vb, y);
            let neg = C64(-y.0, -y.1);
            add_entry(u, vb, neg);
            add_entry(vb, u, neg);
        }
    };

    for r in &net.resistors {
        if r.node_a != r.node_b && r.ohm > 0.0 {
            stamp(
                r.node_a as usize,
                Some(r.node_b as usize),
                C64(1.0 / r.ohm, 0.0),
            );
        }
    }
    if omega > 0.0 {
        for c in &net.capacitors {
            if c.ff > 0.0 {
                let b_im = omega * c.ff * 1e-15;
                stamp(
                    c.node_a as usize,
                    c.node_b.map(|v| v as usize),
                    C64(0.0, b_im),
                );
            }
        }
    }

    if m == 0 {
        return y_pp;
    }

    // Factor Y_ii with partial-pivoting Gaussian elimination and solve Y_ii X = Y_ip.
    let mut lu = y_ii;
    let mut piv: Vec<usize> = (0..m).collect();
    for k in 0..m {
        let mut best = k;
        let mut best_n2 = lu[k][k].norm2();
        for i in (k + 1)..m {
            let n2 = lu[i][k].norm2();
            if n2 > best_n2 {
                best_n2 = n2;
                best = i;
            }
        }
        if best != k {
            lu.swap(k, best);
            piv.swap(k, best);
        }
        if best_n2 <= 1e-60 {
            continue;
        }
        let diag = lu[k][k];
        for i in (k + 1)..m {
            let mult = lu[i][k].div(diag);
            lu[i][k] = mult;
            for j in (k + 1)..m {
                let sub = mult.mul(lu[k][j]);
                lu[i][j] = lu[i][j].sub(sub);
            }
        }
    }

    // Solve for each port column p: rhs[i] = Y_pi[p][i] (since Y_ip = Y_pi^T).
    for p in 0..p_count {
        let mut sol = vec![C64::default(); m];
        for i in 0..m {
            sol[i] = y_pi[p][piv[i]];
        }
        for i in 0..m {
            for j in 0..i {
                let sub = lu[i][j].mul(sol[j]);
                sol[i] = sol[i].sub(sub);
            }
        }
        for i in (0..m).rev() {
            for j in (i + 1)..m {
                let sub = lu[i][j].mul(sol[j]);
                sol[i] = sol[i].sub(sub);
            }
            if lu[i][i].norm2() > 1e-60 {
                sol[i] = sol[i].div(lu[i][i]);
            } else {
                sol[i] = C64::default();
            }
        }
        for q in 0..p_count {
            let mut dot = C64::default();
            for i in 0..m {
                dot = dot.add(y_pi[q][i].mul(sol[i]));
            }
            y_pp[q][p] = y_pp[q][p].sub(dot);
        }
    }

    y_pp
}

/// Verify `candidate` RC network against `reference` across a logarithmic frequency sweep
/// (optionally including DC `0 Hz`) using exact port admittance Frobenius error.
#[must_use]
pub fn verify_admittance_sweep(
    reference: &ExtractedRcNetwork,
    candidate: &ExtractedRcNetwork,
    f_start_hz: f64,
    f_stop_hz: f64,
    points_per_decade: usize,
    include_dc: bool,
    max_relative_error: f64,
) -> AdmittanceCheckReport {
    let mut port_names: Vec<String> = reference
        .nodes
        .iter()
        .filter(|n| n.is_port)
        .map(|n| n.name.clone())
        .collect();
    port_names.sort();
    port_names.dedup();

    let mut freqs = Vec::new();
    if include_dc {
        freqs.push(0.0);
    }
    if f_start_hz > 0.0 && f_stop_hz >= f_start_hz {
        if (f_stop_hz - f_start_hz).abs() <= f_start_hz * 1e-9 {
            freqs.push(f_start_hz);
        } else {
            let decades = (f_stop_hz / f_start_hz).log10().max(0.0);
            let total_pts = ((decades * points_per_decade.max(1) as f64).ceil() as usize).max(1);
            for k in 0..=total_pts {
                let frac = k as f64 / total_pts as f64;
                freqs.push(f_start_hz * (f_stop_hz / f_start_hz).powf(frac));
            }
        }
    }

    let mut points = Vec::with_capacity(freqs.len());
    let mut worst_err = 0.0f64;
    let mut worst_freq = 0.0f64;
    let mut all_pass = true;

    for f in freqs {
        let y_ref = port_admittance_matrix(reference, &port_names, f);
        let y_cand = port_admittance_matrix(candidate, &port_names, f);
        let mut diff2 = 0.0f64;
        let mut ref2 = 0.0f64;
        for i in 0..port_names.len() {
            for j in 0..port_names.len() {
                diff2 += y_ref[i][j].sub(y_cand[i][j]).norm2();
                ref2 += y_ref[i][j].norm2();
            }
        }
        let rel = if ref2 > 1e-60 {
            (diff2 / ref2).sqrt()
        } else {
            0.0
        };
        let passed = rel <= max_relative_error;
        if !passed {
            all_pass = false;
        }
        if rel >= worst_err {
            worst_err = rel;
            worst_freq = f;
        }
        points.push(FrequencyCheckPoint {
            freq_hz: f,
            relative_frobenius_error: rel,
            passed,
        });
    }

    AdmittanceCheckReport {
        passed: all_pass,
        max_relative_error,
        worst_relative_error: worst_err,
        worst_freq_hz: worst_freq,
        port_count: port_names.len(),
        points,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reduce::{ReduceMode, reduce_rc_network};
    use rustrcx_gds::{RcCapEdge, RcNodeInfo, RcResEdge};

    #[test]
    fn admittance_verifier_confirms_ticer_accuracy_below_1_percent_up_to_10ghz() {
        let nodes: Vec<RcNodeInfo> = (0..5)
            .map(|i| RcNodeInfo {
                id: i,
                net: 0,
                name: format!("p{i}"),
                layer: 0,
                at: [i64::from(i) * 1000, 0],
                is_port: i == 0 || i == 4,
            })
            .collect();
        let orig = ExtractedRcNetwork {
            nodes,
            resistors: vec![
                RcResEdge {
                    node_a: 0,
                    node_b: 1,
                    ohm: 5.0,
                },
                RcResEdge {
                    node_a: 1,
                    node_b: 2,
                    ohm: 5.0,
                },
                RcResEdge {
                    node_a: 2,
                    node_b: 3,
                    ohm: 5.0,
                },
                RcResEdge {
                    node_a: 3,
                    node_b: 4,
                    ohm: 5.0,
                },
            ],
            capacitors: vec![
                RcCapEdge {
                    node_a: 1,
                    node_b: None,
                    ff: 0.5,
                },
                RcCapEdge {
                    node_a: 2,
                    node_b: None,
                    ff: 0.5,
                },
                RcCapEdge {
                    node_a: 3,
                    node_b: None,
                    ff: 0.5,
                },
            ],
            device_pin_nodes: Vec::new(),
            total_resistance_ohm: 20.0,
            total_ground_ff: 1.5,
            total_coupling_ff: 0.0,
        };
        let (reduced, _) = reduce_rc_network(&orig, ReduceMode::Ticer { tau_s: 1e-12 });
        let report = verify_admittance_sweep(&orig, &reduced, 1e6, 1e10, 5, true, 0.01);
        assert!(
            report.passed,
            "TICER admittance error {:.4e} at {} Hz exceeded 1%",
            report.worst_relative_error, report.worst_freq_hz
        );
    }
}
