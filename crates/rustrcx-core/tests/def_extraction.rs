//! Phase 6A release gate using the same routed IR that a DEF reader supplies.

use rustrcx_core::extract::{
    ExtractInput, ExtractLimits, RcContext, RcLayer, RcNetwork, RcNode, RcTech,
    extract_cpu_calibrated, extract_cpu_ref,
};
use rustrcx_core::ir::{Access, RouteLayer, Routes, Terminal, Wire, wire_rect};
use rustrcx_formats::spef::{self, Connection, Direction, Header, Net, Node};
use rustrcx_profile::{Corner, PdkKind, builtin_stack};
use rustrcx_solver::{
    ConductorBox3d, DefCalibrationConfig, calibrate_def_tech, def_corner_dielectrics,
    solve_cap_matrix_3d_fd,
};
use sha2::{Digest, Sha256};
use std::io::{self, Write};
use std::process::Command;
use std::time::Instant;

fn benchmark_routes() -> (Vec<RouteLayer>, RcTech, Routes) {
    let layers: Vec<_> = (0..4)
        .map(|i| RouteLayer {
            name: format!("Metal{}", i + 1),
            width: 160,
            spacing: 220,
            vertical: Some(i % 2 == 1),
        })
        .collect();
    let mut tech = RcTech {
        dbu_per_um: 1000.0,
        layers: Vec::new(),
        via_ohm: Vec::new(),
    };
    for (i, l) in layers.iter().enumerate() {
        let rows = vec![
            [0.0, 9.0e-5, 2.8e-5],
            [0.22, 4e-5, 3.2e-5],
            [0.40, 1.8e-5, 3.5e-5],
            [0.80, 0.0, 4.0e-5],
        ];
        let mut contexts = vec![RcContext {
            over: 0,
            under: None,
            rows: rows.clone(),
        }];
        for lower in 1..=i as u32 {
            contexts.push(RcContext {
                over: lower,
                under: None,
                rows: rows.clone(),
            });
        }
        tech.layers.push(Some(RcLayer {
            metal: i as u32 + 1,
            width: l.width,
            sheet_ohm: 0.1,
            contexts,
            area_cap: Some(3.0e-5),
            overlap: (1..=i as u32).map(|lower| (lower, 6.0e-5)).collect(),
        }));
    }
    let mut routes = Routes::default();
    // Mixed-length buses, staggered tracks, interlayer crossings and sparse
    // spaces throughout a nontrivial die extent. Coordinates are exact DBU.
    for tile in 0..1024i64 {
        let [x, y] = [tile % 32 * 24_000, tile / 32 * 24_000];
        for (i, layer) in layers.iter().enumerate() {
            for k in 0..13i64 {
                let layer_number = i as i64;
                let track = 1600 + (k % 6) * 380 + (k / 6) * 5200 + layer_number * 100;
                let along = 4100 + (k * 2389 + layer_number * 1307 + tile * 313) % 8100;
                let length = 2000 + (k * 1093 + layer_number * 401 + tile * 271) % 4500;
                let (start, end) = if layer.vertical == Some(true) {
                    ([x + track, y + along], [x + track, y + along + length])
                } else {
                    ([x + along, y + track], [x + along + length, y + track])
                };
                let net = routes.nets.len() as u32;
                routes.nets.push(net);
                routes.wires.push(Wire {
                    net,
                    layer: i as u32,
                    start,
                    end,
                });
            }
        }
    }
    (layers, tech, routes)
}

struct HashOutput(Sha256);
impl Write for HashOutput {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        self.0.update(data);
        Ok(data.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

fn spef_hash(network: &RcNetwork) -> String {
    let names: Vec<_> = network
        .nets
        .iter()
        .map(|n| format!("route_{}", n.net))
        .collect();
    let keys: Vec<_> = names.iter().map(String::as_str).collect();
    let node = |i: usize, k: u32| match network.nets[i].nodes[k as usize] {
        RcNode::Internal(number) => Node::Internal(number),
        RcNode::Pin(pin) => Node::Port(format!("p{pin}")),
    };
    let ports: Vec<_> = network
        .nets
        .iter()
        .map(|n| (format!("p{}", n.net), Direction::Output))
        .collect();
    let mut coupling = vec![Vec::new(); names.len()];
    for cap in &network.couplings {
        let ((a, na), (b, nb)) = (cap.a, cap.b);
        coupling[a as usize].push((na, b as usize, nb, cap.pf));
        coupling[b as usize].push((nb, a as usize, na, cap.pf));
    }
    let mut hash = HashOutput(Sha256::new());
    spef::write_streamed(
        &Header {
            design: "phase6_routed".into(),
            vendor: "RustRCX".into(),
            program: "rustrcx-core".into(),
            version: "0.1".into(),
            date: "1970-01-01".into(),
        },
        &ports,
        &keys,
        std::iter::empty::<&str>(),
        |i| {
            let n = &network.nets[i];
            Ok(Net {
                name: names[i].clone(),
                nodes: (0..n.nodes.len() as u32).map(|j| node(i, j)).collect(),
                connections: vec![Connection {
                    node: 0,
                    direction: Direction::Output,
                    cell: None,
                }],
                ground: n.ground.clone(),
                couplings: std::mem::take(&mut coupling[i]),
                resistors: n.resistors.clone(),
            })
        },
        |i, j| Ok(node(i, j)),
        &mut hash,
    )
    .unwrap();
    format!("{:x}", hash.0.finalize())
}

#[test]
#[ignore = "release-only child process for the DEF performance gate"]
fn routed_def_worker() {
    let threads: usize = std::env::var("RUSTRCX_DEF_BENCH_THREADS")
        .unwrap()
        .parse()
        .unwrap();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap();
    let (layers, tech, mut routes) = benchmark_routes();
    let terminals = port_access(&mut routes);
    let limits = ExtractLimits::default();
    let start = Instant::now();
    let network = pool
        .install(|| {
            extract_cpu_ref(
                &ExtractInput {
                    layers: &layers,
                    vias: &[],
                    routes: &routes,
                    nets: None,
                    terminals: &terminals,
                    passive: &[],
                    instances: None,
                    held_bytes: 0,
                    tech: &tech,
                },
                &limits,
            )
        })
        .unwrap();
    let extract_ms = start.elapsed().as_secs_f64() * 1000.0;
    assert!(network.stats.lattice_wires >= 50_000);
    assert!(network.stats.couplings > 40_000);
    let start = Instant::now();
    let hash = spef_hash(&network);
    let spef_ms = start.elapsed().as_secs_f64() * 1000.0;
    println!(
        "DEF {threads}T wires={} couplings={} work={} extract_ms={extract_ms:.6} spef_ms={spef_ms:.6} SHA-256={hash}",
        network.stats.lattice_wires, network.stats.couplings, network.stats.work
    );
}

#[test]
#[ignore = "opt-in host timing and peak RSS gate; run in release on a quiet machine"]
fn routed_def_release_gate() {
    let mut hash = None;
    for threads in [1, 2, 4] {
        let exe = std::env::current_exe().unwrap();
        let mut cmd = Command::new("/usr/bin/time");
        if cfg!(target_os = "macos") {
            cmd.arg("-lp");
        } else {
            cmd.args(["-f", "peak_rss_kib=%M wall_seconds=%e"]);
        }
        let out = cmd
            .arg(exe)
            .args(["--ignored", "--exact", "routed_def_worker", "--nocapture"])
            .env("RUSTRCX_DEF_BENCH_THREADS", threads.to_string())
            .output()
            .unwrap();
        let stdout = String::from_utf8(out.stdout).unwrap();
        let stderr = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{stdout}\n{stderr}");
        let receipt = stdout
            .lines()
            .find(|line| line.starts_with("DEF "))
            .unwrap();
        let (timing, digest) = receipt.split_once(" SHA-256=").unwrap();
        assert_eq!(*hash.get_or_insert_with(|| digest.to_owned()), digest);
        let extract: f64 = timing
            .split_whitespace()
            .find_map(|s| s.strip_prefix("extract_ms="))
            .unwrap()
            .parse()
            .unwrap();
        let rss = if cfg!(target_os = "macos") {
            stderr
                .lines()
                .find(|l| l.contains("maximum resident set size"))
                .unwrap()
                .split_whitespace()
                .next()
                .unwrap()
                .parse::<u64>()
                .unwrap()
        } else {
            stderr
                .split_whitespace()
                .find_map(|s| s.strip_prefix("peak_rss_kib="))
                .unwrap()
                .parse::<u64>()
                .unwrap()
                * 1024
        };
        println!("{receipt} peak_rss_bytes={rss}");
        assert!(rss < 180 << 20, "DEF RSS {rss}");
        if threads == 2 {
            assert!(extract < 1000.0, "2T DEF extraction {extract:.3} ms");
        }
    }
}

fn port_access(routes: &mut Routes) -> Vec<Terminal> {
    routes.access = routes
        .wires
        .iter()
        .map(|w| Access {
            net: w.net,
            pin: w.net,
            layer: w.layer,
            at: w.start,
        })
        .collect();
    routes
        .wires
        .iter()
        .map(|w| Terminal {
            net: w.net,
            pin: w.net,
            driver: true,
        })
        .collect()
}

#[test]
fn fitted_corners_match_held_out_3d_fd_nets_and_are_monotone() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    pool.install(|| {
        let (mut layers, mut template, _) = benchmark_routes();
        for (i, l) in layers.iter_mut().enumerate().skip(1) {
            l.width = 200;
            template.layers[i].as_mut().unwrap().width = l.width;
        }
        let settings = DefCalibrationConfig::default();
        let mut patterns = Vec::new();
        // Held-out lengths, offsets, spacings and crossover coordinates.
        for (i, layer) in layers.iter().enumerate() {
            let start = [-720, -80];
            let end = [16_320, -80];
            let first = Wire {
                net: 0,
                layer: i as u32,
                start,
                end,
            };
            patterns.push(vec![first]);
            for gap in [
                layer.spacing,
                layer.spacing * 5 / 4,
                layer.spacing * 3,
                4 * layer.spacing,
            ] {
                let offset = layer.width + gap;
                patterns.push(vec![
                    first,
                    Wire {
                        net: 1,
                        start: [start[0] + 30, start[1] + offset],
                        end: [end[0] + 30, end[1] + offset],
                        ..first
                    },
                ]);
            }
            for hi in i + 1..layers.len() {
                patterns.push(vec![
                    first,
                    Wire {
                        net: 1,
                        layer: hi as u32,
                        start: [7520, -8410],
                        end: [7520, 7980],
                    },
                ]);
            }
        }
        let mut previous = Vec::new();
        let mut worst = 0.0f64;
        for corner in [Corner::Min, Corner::Nom, Corner::Max] {
            let start = Instant::now();
            let stack = builtin_stack(PdkKind::IhpSg13g2, corner);
            let calibration = calibrate_def_tech(&template, &layers, &stack, &settings).unwrap();
            let dies = def_corner_dielectrics(&stack);
            let mut totals = Vec::new();
            let mut worst_corner = 0.0f64;
            for wires in &patterns {
                let boxes: Vec<_> = wires
                    .iter()
                    .map(|w| {
                        let layer = &layers[w.layer as usize];
                        let physical = stack
                            .conductors
                            .iter()
                            .find(|c| c.name == layer.name)
                            .unwrap();
                        let r = wire_rect(w, layer.width).unwrap();
                        ConductorBox3d {
                            net_idx: w.net as usize,
                            x0: r.lx as f64 / 1000.0,
                            x1: r.ux as f64 / 1000.0,
                            y0: r.ly as f64 / 1000.0,
                            y1: r.uy as f64 / 1000.0,
                            z0: physical.z_bottom_um,
                            z1: physical.z_top_um(),
                        }
                    })
                    .collect();
                let matrix = solve_cap_matrix_3d_fd(wires.len(), &boxes, &dies, &settings.field);
                let mut routes = Routes {
                    wires: wires.clone(),
                    nets: wires.iter().map(|w| w.net).collect(),
                    ..Routes::default()
                };
                let terminals = port_access(&mut routes);
                let rc = extract_cpu_calibrated(
                    &ExtractInput {
                        layers: &layers,
                        vias: &[],
                        routes: &routes,
                        nets: None,
                        terminals: &terminals,
                        passive: &[],
                        instances: None,
                        held_bytes: 0,
                        tech: &calibration.tech,
                    },
                    &ExtractLimits::default(),
                    &calibration.crossover_fringe,
                )
                .unwrap();
                let mut actual: Vec<_> = rc
                    .nets
                    .iter()
                    .map(|n| n.ground.iter().sum::<f64>() * 1000.0)
                    .collect();
                for cap in rc.couplings {
                    actual[cap.a.0 as usize] += 1000.0 * cap.pf;
                    actual[cap.b.0 as usize] += 1000.0 * cap.pf;
                }
                for (i, ff) in actual.into_iter().enumerate() {
                    let fd = matrix.net_total_ff(i);
                    let error = ((ff / fd) - 1.0).abs() * 100.0;
                    if error > 2.5 {
                        eprintln!(
                            "{} {wires:?} net={i} actual={ff:.6} FD={fd:.6} error={error:.6}% \
                             cc_actual={:.6} cc_FD={:?} dims={:?}",
                            corner.as_str(),
                            rc.stats.coupling_pf * 1000.0,
                            matrix.coupling_ff[i],
                            matrix.grid_dims
                        );
                    }
                    worst_corner = worst_corner.max(error);
                    totals.push(ff);
                }
            }
            if !previous.is_empty() {
                assert!(previous.iter().zip(&totals).all(|(prev, this)| prev < this));
            }
            previous = totals;
            worst = worst.max(worst_corner);
            println!(
                "3D-FD {} patterns={} nets={} worst_total_error={worst_corner:.6}% elapsed_s={:.6}",
                corner.as_str(),
                patterns.len(),
                previous.len(),
                start.elapsed().as_secs_f64()
            );
        }
        assert!(
            worst <= 2.5,
            "worst held-out total-capacitance error {worst:.6}%"
        );
    });
}
