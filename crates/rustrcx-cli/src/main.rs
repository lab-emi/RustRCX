//! Unified `rustrcx` CLI: full GDSII parasitic extraction (2.5D, 3D FD, 3D BEM,
//! Hybrid), 2D FVM sheet resistance, TICER reduction, Y(jw) admittance verification,
//! SPICE/SPEF/overlay generation, and fast local region inspection.

use clap::{Parser, Subcommand};
use rustrcx_core::geom::Rect;
use rustrcx_core::local::{LocalShape, inspect_shapes};
use rustrcx_formats::overlay::EXTRACT_REPORT_SCHEMA;
use rustrcx_formats::spice::{ExtractionMode, write_spice_subckt};
use rustrcx_gds::{
    CutRule, ExclusionLayerRule, ExclusionMode, GdsError, GdsExtractConfig, HierarchicalConfig,
    HierarchyStats, PortLabelMode, extract_flattened_layout, extract_gds_file,
    extract_gds_file_hierarchical, read_gds_file,
};
use rustrcx_profile::{
    Corner, GdsLayerPair, PdkKind, apply_magic_rules, builtin_stack, parse_magic_extract,
};
use rustrcx_solver::{
    AdmittanceCheckReport, Bem3dConfig, Fd3dConfig, ReduceMode, SolverEngine, layout_to_3d_boxes,
    reduce_rc_network, refine_with_3d_solver, solve_cap_matrix_3d_bem, solve_cap_matrix_3d_fd,
    verify_admittance_sweep,
};
use serde::Serialize;
use std::fs::{self, File};
use std::io::BufWriter;
use std::path::PathBuf;
use std::time::Instant;

#[derive(Debug, Parser)]
#[command(
    name = "rustrcx",
    version,
    about = "Pure-Rust 2.5D/3D parasitic extraction engine (GDSII -> SPICE/SPEF/Overlay) for RustEDA"
)]
struct Cli {
    /// Number of Rayon worker threads (default: all logical cores).
    #[arg(long, global = true)]
    threads: Option<usize>,

    #[command(subcommand)]
    command: Command,
}

#[derive(Debug, clap::Args)]
struct ExtractGdsArgs {
    /// Input `.gds` or `.gds.gz` layout file.
    gds: PathBuf,
    /// Target PDK (`sky130A`, `ihp-sg13g2`, `gf180mcuD`).
    #[arg(long, default_value = "ihp-sg13g2")]
    pdk: String,
    /// Extraction corner (`min`, `nom`, `max`).
    #[arg(long, default_value = "nom")]
    corner: String,
    /// Top cell name (defaults to auto-detected top cell).
    #[arg(long)]
    cell: Option<String>,
    /// Parasitic solver engine (`2.5d`, `3d-fd`, `3d-bem`, `hybrid`).
    #[arg(long, default_value = "2.5d")]
    engine: String,
    /// Extraction mode (`devices`, `c`, `cc`, `r`, `rc`, `rcc`). Defaults to `devices`
    /// with `--hierarchical` and `rcc` otherwise.
    #[arg(long)]
    mode: Option<String>,
    /// Cache cell masters and export stitched subcircuits in SPICE.
    #[arg(long)]
    hierarchical: bool,
    /// Port label promotion (`auto`, `top`).
    #[arg(long, default_value = "auto")]
    port_labels: String,
    /// Optional Magic `.tech` / `-extract.tech` file to overlay live PDK coefficients.
    #[arg(long)]
    magic_tech: Option<PathBuf>,
    /// Exclusion marker policy (`ignore`, `tie`, `ports`).
    #[arg(long, default_value = "ignore")]
    exclusion_markers: String,
    /// Custom exclusion marker `L/D` or `L/D:layer1,layer2` (repeatable).
    #[arg(long = "exclusion-marker-layer")]
    exclusion_marker_layers: Vec<String>,
    /// Blackbox child cell `CELL[=PREFIX]` (repeatable, glob supported).
    #[arg(long = "cut")]
    cut_cells: Vec<String>,
    /// Exclude net pattern from substrate C and R (repeatable, glob supported).
    #[arg(long = "exclude-net")]
    exclude_nets: Vec<String>,
    /// Minimum coupling capacitor to keep coupled (fF); smaller ones ground.
    #[arg(long, default_value_t = 0.0)]
    min_coupling_ff: f64,
    /// RC reduction mode (`none`, `floating`, `ticer`).
    #[arg(long, default_value = "none")]
    reduce: String,
    /// TICER time-constant threshold in seconds (default `1e-12` = 1 ps).
    #[arg(long, default_value_t = 1e-12)]
    reduce_tau: f64,
    /// Verify reduced RC admittance from START to STOP Hz (`START,STOP`, e.g., `1e6,1e10`).
    #[arg(long)]
    check_frequency_range: Option<String>,
    /// Maximum allowed relative Frobenius admittance error (default `0.01` = 1%).
    #[arg(long, default_value_t = 0.01)]
    check_max_relative_error: f64,
    /// 3D FD minimum grid spacing near edges (um).
    #[arg(long, default_value_t = 0.08)]
    fd_hmin: f64,
    /// 3D FD maximum grid lines per axis.
    #[arg(long, default_value_t = 56)]
    fd_max_axis: usize,
    /// 2D FVM maximum grid lines per axis per polygon island.
    #[arg(long, default_value_t = 32)]
    fvm_grid_max: usize,
    /// Output SPICE PEX subcircuit path.
    #[arg(long)]
    out_spice: Option<PathBuf>,
    /// Output IEEE 1481 SPEF path.
    #[arg(long)]
    out_spef: Option<PathBuf>,
    /// Output `RustLayout` parasitic overlay JSON (`rustrcx.overlay.v1`) path.
    #[arg(long)]
    out_overlay: Option<PathBuf>,
    /// Emit structured JSON summary on stdout.
    #[arg(long)]
    json: bool,
}

#[derive(Debug, Subcommand)]
enum Command {
    /// Full GDSII parasitic extraction (connectivity, devices, 2.5D/3D C, 2D FVM R, reduction).
    ExtractGds(Box<ExtractGdsArgs>),
    /// Standalone 3D Maxwell capacitance matrix solver (`3d-fd` or `3d-bem`) on a GDS cell.
    Solve3d {
        gds: PathBuf,
        #[arg(long, default_value = "ihp-sg13g2")]
        pdk: String,
        #[arg(long, default_value = "nom")]
        corner: String,
        #[arg(long)]
        cell: Option<String>,
        /// 3D engine (`3d-fd` or `3d-bem`).
        #[arg(long, default_value = "3d-fd")]
        engine: String,
        #[arg(long, default_value_t = 0.08)]
        h_min: f64,
        #[arg(long, default_value_t = 64)]
        max_axis: usize,
        #[arg(long)]
        json: bool,
    },
    /// Fast local bounding-box parasitic inspection returning `rustrcx.overlay.v1` JSON.
    InspectRegion {
        gds: PathBuf,
        #[arg(long, default_value = "ihp-sg13g2")]
        pdk: String,
        #[arg(long, default_value = "nom")]
        corner: String,
        #[arg(long)]
        cell: Option<String>,
        /// Optional DBU bbox filter `x0,y0,x1,y1`.
        #[arg(long, allow_hyphen_values = true)]
        bbox: Option<String>,
        #[arg(long, default_value_t = 64)]
        max_hotspots: usize,
    },
    /// List cells and top-level hierarchy in a GDSII file.
    ListCells {
        gds: PathBuf,
        #[arg(long)]
        json: bool,
    },
}

#[derive(Serialize)]
struct ExtractSummary {
    schema: &'static str,
    status: &'static str,
    cell: String,
    pdk: String,
    corner: String,
    engine: String,
    mode: String,
    elapsed_ms: f64,
    nets: usize,
    shapes: usize,
    vias: usize,
    mosfets: usize,
    nmos: usize,
    pmos: usize,
    bipolar: usize,
    mos_caps: usize,
    varactors: usize,
    diodes: usize,
    bulk_issues: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    hierarchy: Option<HierarchyStats>,
    mim_caps: usize,
    resistors_drawn: usize,
    rc_nodes: usize,
    rc_resistors: usize,
    rc_capacitors: usize,
    total_ground_ff: f64,
    total_coupling_ff: f64,
    total_resistance_ohm: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    admittance_check: Option<AdmittanceCheckReport>,
}

fn parse_exclusion_layer(spec: &str) -> Result<ExclusionLayerRule, String> {
    let (ld, layers) = match spec.split_once(':') {
        Some((a, b)) => (
            a,
            b.split(',')
                .filter(|s| !s.is_empty())
                .map(ToOwned::to_owned)
                .collect(),
        ),
        None => (spec, Vec::new()),
    };
    let (l, d) = ld
        .split_once('/')
        .ok_or_else(|| format!("expected L/D[:layers], got '{spec}'"))?;
    let layer: i16 = l.parse().map_err(|_| format!("invalid layer '{l}'"))?;
    let datatype: i16 = d.parse().map_err(|_| format!("invalid datatype '{d}'"))?;
    Ok(ExclusionLayerRule {
        gds: GdsLayerPair::new(layer, datatype),
        layers,
    })
}

fn parse_cut_rule(spec: &str) -> CutRule {
    match spec.split_once('=') {
        Some((pat, pref)) => CutRule {
            pattern: pat.to_owned(),
            prefix: Some(pref.to_owned()),
        },
        None => CutRule {
            pattern: spec.to_owned(),
            prefix: None,
        },
    }
}

fn parse_bbox(spec: &str) -> Result<Rect, String> {
    let parts: Vec<i64> = spec
        .split(',')
        .map(|s| s.trim().parse::<i64>())
        .collect::<Result<Vec<_>, _>>()
        .map_err(|_| format!("invalid bbox '{spec}'; expected x0,y0,x1,y1"))?;
    if parts.len() != 4 {
        return Err(format!("expected 4 coordinates in bbox '{spec}'"));
    }
    Ok(Rect::new(parts[0], parts[1], parts[2], parts[3]))
}

fn main() {
    if let Err(err) = run() {
        eprintln!("ERROR: {err}");
        std::process::exit(2);
    }
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let cli = Cli::parse();
    if let Some(n) = cli.threads {
        if n > 0 {
            let _ = rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build_global();
        }
    }

    match cli.command {
        Command::ExtractGds(args) => {
            let ExtractGdsArgs {
                gds,
                pdk,
                corner,
                cell,
                engine,
                mode,
                hierarchical,
                port_labels,
                magic_tech,
                exclusion_markers,
                exclusion_marker_layers,
                cut_cells,
                exclude_nets,
                min_coupling_ff,
                reduce,
                reduce_tau,
                check_frequency_range,
                check_max_relative_error,
                fd_hmin,
                fd_max_axis,
                fvm_grid_max,
                out_spice,
                out_spef,
                out_overlay,
                json,
            } = *args;
            let started = Instant::now();
            let pdk_kind = PdkKind::parse(&pdk).ok_or_else(|| {
                format!("unsupported PDK '{pdk}' (use sky130A, ihp-sg13g2, gf180mcuD)")
            })?;
            let corner_kind = Corner::parse(&corner)
                .ok_or_else(|| format!("unsupported corner '{corner}' (use min, nom, max)"))?;
            let solver_engine = SolverEngine::parse(&engine).ok_or_else(|| {
                format!("unsupported engine '{engine}' (use 2.5d, 3d-fd, 3d-bem, hybrid)")
            })?;
            let mode = mode
                .as_deref()
                .unwrap_or(if hierarchical { "devices" } else { "rcc" });
            let ext_mode = ExtractionMode::parse(mode).ok_or_else(|| {
                format!("unsupported mode '{mode}' (use devices, c, cc, r, rc, rcc)")
            })?;
            let excl_mode = ExclusionMode::parse(&exclusion_markers)
                .ok_or_else(|| format!("unsupported exclusion mode '{exclusion_markers}'"))?;
            let pl_mode = match port_labels.to_ascii_lowercase().as_str() {
                "top" => PortLabelMode::Top,
                "auto" => PortLabelMode::Auto,
                _ => return Err(format!("unsupported port-labels '{port_labels}'").into()),
            };

            let mut stack = builtin_stack(pdk_kind, corner_kind);
            if let Some(mpath) = &magic_tech {
                let text = fs::read_to_string(mpath)?;
                let nom = parse_magic_extract(&text, "()")?;
                let variant = parse_magic_extract(&text, corner_kind.magic_variant())?;
                apply_magic_rules(&mut stack, &variant, Some(&nom));
            }

            let custom_exclusions: Vec<ExclusionLayerRule> = exclusion_marker_layers
                .iter()
                .map(|s| parse_exclusion_layer(s))
                .collect::<Result<_, _>>()?;
            let cut_rules: Vec<CutRule> = cut_cells.iter().map(|s| parse_cut_rule(s)).collect();

            let cfg = GdsExtractConfig {
                cell,
                mode: ext_mode,
                port_labels: pl_mode,
                exclusion_mode: excl_mode,
                custom_exclusions,
                cut_rules,
                exclude_nets,
                include_diagonal: true,
                fvm_grid_max,
                max_hotspots: 128,
                min_coupling_ff,
            };

            let hierarchy = if hierarchical {
                if solver_engine != SolverEngine::Pex25d
                    || !reduce.eq_ignore_ascii_case("none")
                    || check_frequency_range.is_some()
                {
                    return Err(GdsError::Invalid(
                        "hierarchical SPICE uses the 2.5d engine with unreduced parasitics".into(),
                    )
                    .into());
                }
                Some(extract_gds_file_hierarchical(
                    &gds,
                    &stack,
                    &HierarchicalConfig {
                        extraction: cfg.clone(),
                        ..HierarchicalConfig::default()
                    },
                )?)
            } else {
                None
            };
            let fd_cfg = Fd3dConfig {
                h_min_um: fd_hmin,
                max_axis_pts: fd_max_axis,
                ..Fd3dConfig::default()
            };
            let bem_cfg = Bem3dConfig::default();

            let mut flat_result = if hierarchy.is_none() {
                let base = extract_gds_file(&gds, &stack, &cfg)?;
                Some(
                    refine_with_3d_solver(
                        base,
                        &stack,
                        solver_engine,
                        ext_mode,
                        &fd_cfg,
                        &bem_cfg,
                        fvm_grid_max,
                    )
                    .0,
                )
            } else {
                None
            };

            let red_mode = match reduce.to_ascii_lowercase().as_str() {
                "none" => ReduceMode::None,
                "floating" => ReduceMode::Floating,
                "ticer" => ReduceMode::Ticer { tau_s: reduce_tau },
                _ => return Err(format!("unsupported reduce mode '{reduce}'").into()),
            };

            let orig_net = check_frequency_range
                .as_ref()
                .and(flat_result.as_ref())
                .map(|r| r.network.clone());
            if let Some(result) = &mut flat_result
                && !matches!(red_mode, ReduceMode::None)
            {
                let (reduced, _rstats) = reduce_rc_network(&result.network, red_mode);
                result.network = reduced;
            }
            let result = if let Some(h) = &hierarchy {
                &h.flattened
            } else {
                flat_result
                    .as_ref()
                    .ok_or_else(|| GdsError::Invalid("missing extraction result".into()))?
            };

            let admittance_check =
                if let (Some(range), Some(orig_net)) = (&check_frequency_range, &orig_net) {
                    let freqs: Vec<f64> = range
                        .split([',', ':'])
                        .map(|s| s.trim().parse::<f64>())
                        .collect::<Result<_, _>>()?;
                    if freqs.len() < 2 {
                        return Err(format!("expected at least START,STOP Hz in '{range}'").into());
                    }
                    let f0 = freqs[0];
                    let f1 = *freqs.last().unwrap_or(&f0);
                    Some(verify_admittance_sweep(
                        orig_net,
                        &result.network,
                        f0,
                        f1,
                        10,
                        true,
                        check_max_relative_error,
                    ))
                } else {
                    None
                };

            if let Some(sp) = &out_spice {
                let out = BufWriter::new(File::create(sp)?);
                if let Some(h) = &hierarchy {
                    h.write_spice(out)?;
                } else {
                    let sub = result.to_spice_subckt(&stack.default_substrate_net);
                    write_spice_subckt(&sub, out)?;
                }
            }
            if let Some(sp) = &out_spef {
                let file = File::create(sp)?;
                result.write_spef(BufWriter::new(file))?;
            }
            if let Some(ov_path) = &out_overlay {
                let overlay = result.to_overlay();
                fs::write(ov_path, serde_json::to_string_pretty(&overlay)?)?;
            }

            let elapsed_ms = started.elapsed().as_secs_f64() * 1e3;
            let summary = ExtractSummary {
                schema: EXTRACT_REPORT_SCHEMA,
                status: if admittance_check.as_ref().is_none_or(|c| c.passed) {
                    "ok"
                } else {
                    "admittance_failed"
                },
                cell: result.layout.top_cell.clone(),
                pdk: result.pdk.clone(),
                corner: result.corner.clone(),
                engine: result.engine.clone(),
                mode: mode.to_ascii_lowercase(),
                elapsed_ms,
                nets: result.layout.nets.len(),
                shapes: result.layout.shapes.len(),
                vias: result.layout.vias.len(),
                mosfets: result.devices.mosfet_count,
                nmos: result.devices.nmos_count,
                pmos: result.devices.pmos_count,
                bipolar: result.devices.bipolar_count,
                mos_caps: result.devices.moscap_count,
                varactors: result.devices.varactor_count,
                diodes: result.devices.diode_count,
                bulk_issues: result.devices.bulk_issues.len(),
                hierarchy: hierarchy.as_ref().map(|h| h.stats),
                mim_caps: result.devices.mim_cap_count,
                resistors_drawn: result.devices.resistor_count,
                rc_nodes: result.network.nodes.len(),
                rc_resistors: result.network.resistors.len(),
                rc_capacitors: result.network.capacitors.len(),
                total_ground_ff: result.network.total_ground_ff,
                total_coupling_ff: result.network.total_coupling_ff,
                total_resistance_ohm: result.network.total_resistance_ohm,
                admittance_check,
            };

            if json {
                println!("{}", serde_json::to_string_pretty(&summary)?);
            } else {
                println!(
                    "RustRCX [{} | {} | {}] cell='{}' ({:.2} ms): {} nets, {} shapes, {} MOSFETs, C_gnd={:.3} fF, C_coup={:.3} fF, R_tot={:.2} ohm",
                    summary.pdk,
                    summary.corner,
                    summary.engine,
                    summary.cell,
                    summary.elapsed_ms,
                    summary.nets,
                    summary.shapes,
                    summary.mosfets,
                    summary.total_ground_ff,
                    summary.total_coupling_ff,
                    summary.total_resistance_ohm
                );
            }
        }

        Command::Solve3d {
            gds,
            pdk,
            corner,
            cell,
            engine,
            h_min,
            max_axis,
            json,
        } => {
            let started = Instant::now();
            let pdk_kind = PdkKind::parse(&pdk).ok_or("unsupported PDK")?;
            let corner_kind = Corner::parse(&corner).ok_or("unsupported corner")?;
            let stack = builtin_stack(pdk_kind, corner_kind);
            let lib = read_gds_file(&gds)?;
            let flat = lib.flatten(cell.as_deref(), &[])?;
            let res = extract_flattened_layout(&flat, &stack, &GdsExtractConfig::default());
            let boxes = layout_to_3d_boxes(&res.layout, &stack);
            let n_nets = res.layout.nets.len();
            let mat = if engine.eq_ignore_ascii_case("3d-bem") || engine.eq_ignore_ascii_case("bem")
            {
                solve_cap_matrix_3d_bem(n_nets, &boxes, &Bem3dConfig::default())
            } else {
                solve_cap_matrix_3d_fd(
                    n_nets,
                    &boxes,
                    &stack.dielectrics,
                    &Fd3dConfig {
                        h_min_um: h_min,
                        max_axis_pts: max_axis,
                        ..Fd3dConfig::default()
                    },
                )
            };
            let elapsed_ms = started.elapsed().as_secs_f64() * 1e3;
            let net_names: Vec<&str> = res.layout.nets.iter().map(|n| n.name.as_str()).collect();
            if json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&serde_json::json!({
                        "cell": res.layout.top_cell,
                        "engine": engine,
                        "elapsed_ms": elapsed_ms,
                        "net_names": net_names,
                        "matrix": mat,
                    }))?
                );
            } else {
                println!(
                    "3D Solve [{}] cell='{}' ({:.2} ms) grid={:?} avg_iters={:.1} max_asym={:.2e} fF",
                    engine,
                    res.layout.top_cell,
                    elapsed_ms,
                    mat.grid_dims,
                    mat.avg_iters,
                    mat.max_asymmetry_ff
                );
                for (i, name) in net_names.iter().enumerate() {
                    println!(
                        "  {name:20} C_tot={:9.4} fF (C_gnd={:9.4} fF)",
                        mat.net_total_ff(i),
                        mat.ground_ff[i]
                    );
                }
            }
        }

        Command::InspectRegion {
            gds,
            pdk,
            corner,
            cell,
            bbox,
            max_hotspots,
        } => {
            let pdk_kind = PdkKind::parse(&pdk).ok_or("unsupported PDK")?;
            let corner_kind = Corner::parse(&corner).ok_or("unsupported corner")?;
            let stack = builtin_stack(pdk_kind, corner_kind);
            let lib = read_gds_file(&gds)?;
            let flat = lib.flatten(cell.as_deref(), &[])?;
            let filter_box = bbox.as_deref().map(parse_bbox).transpose()?;
            let res = extract_flattened_layout(&flat, &stack, &GdsExtractConfig::default());

            let local_tech = stack.to_local_tech(flat.dbu_per_um);
            let shapes: Vec<LocalShape> = res
                .layout
                .shapes
                .iter()
                .filter(|s| filter_box.is_none_or(|b| b.overlaps(s.rect)))
                .map(|s| LocalShape {
                    layer: s.layer as u32,
                    rect: s.rect,
                    net: s.net,
                })
                .collect();
            let report = inspect_shapes(&shapes, &local_tech, max_hotspots);
            println!("{}", serde_json::to_string_pretty(&report)?);
        }

        Command::ListCells { gds, json } => {
            let lib = read_gds_file(&gds)?;
            let tops = lib.top_cells();
            if json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&serde_json::json!({
                        "dbu_per_um": lib.dbu_per_um,
                        "top_cells": tops,
                        "cell_count": lib.cells.len(),
                        "cells": lib.cells.keys().collect::<Vec<_>>(),
                    }))?
                );
            } else {
                println!(
                    "GDSII dbu_per_um={} cells={} top={:?}",
                    lib.dbu_per_um,
                    lib.cells.len(),
                    tops
                );
                for (name, c) in &lib.cells {
                    let shapes: usize = c.shapes.values().map(Vec::len).sum();
                    println!(
                        "  {name:32} shapes={shapes:<8} labels={:<5} refs={}",
                        c.labels.len(),
                        c.refs.len()
                    );
                }
            }
        }
    }

    Ok(())
}
