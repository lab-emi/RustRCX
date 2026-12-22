//! Unified `rustrcx` CLI: full GDSII parasitic extraction (2.5D, 3D FD, 3D BEM,
//! Hybrid), 2D FVM sheet resistance, TICER reduction, Y(jw) admittance verification,
//! SPICE/SPEF/overlay generation, and fast local region inspection.

use clap::{Parser, Subcommand, ValueEnum};
use rusteda_compute::device::{DeviceChoice, DeviceDecision, WorkloadProfile, select_device};
use rustrcx_core::geom::Rect;
use rustrcx_core::local::{LocalShape, inspect_shapes};
use rustrcx_formats::overlay::EXTRACT_REPORT_SCHEMA;
use rustrcx_formats::spice::{ExtractionMode, write_spice_subckt};
use rustrcx_gds::{
    CutReport, CutRule, ExclusionLayerRule, ExclusionMode, GdsError, GdsExtractConfig,
    HierarchicalConfig, HierarchyStats, PortLabelMode, extract_flattened_layout, extract_gds_file,
    extract_gds_file_hierarchical, read_gds_file,
};
use rustrcx_profile::{
    Corner, GdsLayerPair, PdkKind, apply_magic_rules, builtin_stack, parse_magic_extract,
};
use rustrcx_solver::{
    AdmittanceCheckReport, Bem3dConfig, Fd3dConfig, ReduceMode, SolverEngine, layout_to_3d_boxes,
    reduce_rc_network, refine_with_3d_solver_checked, solve_cap_matrix_3d_bem_with_device,
    solve_cap_matrix_3d_fd_with_device, verify_admittance_sweep,
};
use serde::Serialize;
use std::fs::{self, File};
use std::io::BufWriter;
use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

/// Cut-cell warnings printed in text mode; JSON carries all of them.
const MAX_PRINTED_WARNINGS: usize = 20;

const AFTER_HELP: &str = "\
Getting Started:
  # Extract RC parasitics to SPICE and SPEF (2.5D engine, default CPU):
  rustrcx extract-gds cell.gds --pdk ihp-sg13g2 --out-spice cell.pex.sp --out-spef cell.spef

  # Extract with 3D finite-volume field refinement on Apple Metal GPU (or auto):
  rustrcx extract-gds cell.gds --engine 3d-fd --device auto --format json

  # Standalone 3D Maxwell capacitance solve (FD or BEM) with Metal GPU acceleration:
  rustrcx solve3d cell.gds --engine 3d-fd --h-min 0.08 --max-axis 64 --device gpu --verbose
  rustrcx solve3d cell.gds --engine 3d-bem --bem-max-panels 2048 --device auto --format json

  # List cells or inspect a bounding box for local parasitic hotspots:
  rustrcx list-cells design.gds --format json
  rustrcx inspect-region design.gds --bbox 0,0,10000,10000";

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
enum CliDevice {
    Cpu,
    Gpu,
    Auto,
    Metal,
    Cuda,
}

impl From<CliDevice> for DeviceChoice {
    fn from(value: CliDevice) -> Self {
        match value {
            CliDevice::Cpu => Self::Cpu,
            CliDevice::Gpu => Self::Gpu,
            CliDevice::Auto => Self::Auto,
            CliDevice::Metal => Self::Metal,
            CliDevice::Cuda => Self::Cuda,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, ValueEnum)]
enum OutputFormat {
    #[default]
    Text,
    Json,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Solve3dEngine {
    Fd,
    Bem,
}

impl Solve3dEngine {
    fn parse(raw: &str) -> Result<Self, String> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "3d" | "3d-fd" | "fd" | "fd3d" => Ok(Self::Fd),
            "3d-bem" | "bem" | "bem3d" | "fastercap" => Ok(Self::Bem),
            _ => Err(format!(
                "unsupported 3D engine '{raw}' (expected '3d-fd' or '3d-bem')"
            )),
        }
    }

    const fn canonical_name(self) -> &'static str {
        match self {
            Self::Fd => "3d-fd",
            Self::Bem => "3d-bem",
        }
    }
}

#[derive(Debug, Parser)]
#[command(
    name = "rustrcx",
    version,
    about = "Pure-Rust 2.5D/3D parasitic extraction engine (GDSII -> SPICE/SPEF/Overlay) for RustEDA",
    after_help = AFTER_HELP
)]
struct Cli {
    /// Number of Rayon worker threads (`0` = all logical cores, default: all logical cores).
    #[arg(long, global = true)]
    threads: Option<usize>,

    /// Compute accelerator (`auto`, `cpu`, `gpu`, `metal`, `cuda`; default: `auto`, reads `$RUSTEDA_DEVICE`).
    #[arg(long, value_enum, global = true)]
    device: Option<CliDevice>,

    /// Output format (`text` or `json`).
    #[arg(long, value_enum, default_value_t = OutputFormat::Text, global = true)]
    format: OutputFormat,

    /// Emit structured JSON summary on stdout (alias for `--format json`).
    #[arg(long, global = true)]
    json: bool,

    /// Suppress non-essential status output.
    #[arg(short, long, global = true)]
    quiet: bool,

    /// Print verbose diagnostics (including accelerator selection) to stderr.
    #[arg(short, long, global = true)]
    verbose: bool,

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
    #[arg(long, visible_alias = "h-min", default_value_t = 0.08)]
    fd_hmin: f64,
    /// 3D FD maximum grid lines per axis.
    #[arg(long, visible_alias = "max-axis", default_value_t = 56)]
    fd_max_axis: usize,
    /// 3D BEM maximum total surface panels across all conductors.
    #[arg(long, default_value_t = 2048)]
    bem_max_panels: usize,
    /// 3D BEM target maximum panel edge length (um).
    #[arg(long, default_value_t = 0.5)]
    bem_max_panel_um: f64,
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
    /// Fail if the GDS has no labeled external ports, instead of exporting every net as a port.
    #[arg(long)]
    strict_ports: bool,
    /// Comma-separated external ports the GDS must label, in `.SUBCKT` order (implies
    /// `--strict-ports`).
    #[arg(long)]
    expected_ports: Option<String>,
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
        /// 3D FD minimum grid spacing near edges (um).
        #[arg(long, visible_alias = "fd-hmin", default_value_t = 0.08)]
        h_min: f64,
        /// 3D FD maximum grid lines per axis.
        #[arg(long, visible_alias = "fd-max-axis", default_value_t = 64)]
        max_axis: usize,
        /// 3D BEM maximum total surface panels across all conductors.
        #[arg(long, default_value_t = 2048)]
        bem_max_panels: usize,
        /// 3D BEM target maximum panel edge length (um).
        #[arg(long, default_value_t = 0.5)]
        bem_max_panel_um: f64,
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
    ListCells { gds: PathBuf },
}

#[derive(Debug, Serialize)]
struct DeviceReport {
    requested: &'static str,
    selected: &'static str,
    task: &'static str,
    reason: String,
    hardware: String,
}

impl From<&DeviceDecision> for DeviceReport {
    fn from(d: &DeviceDecision) -> Self {
        Self {
            requested: d.requested.name(),
            selected: d.selected.name(),
            task: d.task.name(),
            reason: d.reason.clone(),
            hardware: d.hardware.clone(),
        }
    }
}

#[derive(Debug, Serialize)]
struct ExtractSummary {
    schema: &'static str,
    status: &'static str,
    cell: String,
    pdk: String,
    corner: String,
    engine: String,
    mode: String,
    device: DeviceReport,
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
    #[serde(skip_serializing_if = "Option::is_none")]
    cut_report: Option<CutReport>,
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

fn resolve_threads(threads: Option<usize>) -> usize {
    let available = std::thread::available_parallelism()
        .map(usize::from)
        .unwrap_or(1);
    match threads {
        None => available,
        Some(0) => {
            let _ = rayon::ThreadPoolBuilder::new()
                .num_threads(available)
                .build_global();
            available
        }
        Some(n) => {
            let _ = rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build_global();
            n
        }
    }
}

fn main() -> ExitCode {
    match run() {
        Ok(code) => code,
        Err(err) => {
            eprintln!("ERROR: {err}");
            ExitCode::from(2)
        }
    }
}

fn run() -> Result<ExitCode, Box<dyn std::error::Error>> {
    let cli = Cli::parse();
    let resolved_threads = resolve_threads(cli.threads);
    let device_choice = DeviceChoice::resolve_cli(cli.device.map(DeviceChoice::from));
    let use_json = cli.json || cli.format == OutputFormat::Json;
    let quiet = cli.quiet;
    let verbose = cli.verbose && !quiet;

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
                bem_max_panels,
                bem_max_panel_um,
                fvm_grid_max,
                out_spice,
                out_spef,
                out_overlay,
                strict_ports,
                expected_ports,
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

            let expected_ports: Option<Vec<String>> = expected_ports.map(|list| {
                let names = list.split(',').map(str::trim);
                names.filter(|n| !n.is_empty()).map(str::to_owned).collect()
            });
            let strict_ports = strict_ports || expected_ports.is_some();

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
                let mut stitched = extract_gds_file_hierarchical(
                    &gds,
                    &stack,
                    &HierarchicalConfig {
                        extraction: cfg.clone(),
                        ..HierarchicalConfig::default()
                    },
                )?;
                if strict_ports {
                    stitched.require_ports(expected_ports.as_deref())?;
                }
                Some(stitched)
            } else {
                None
            };
            let fd_cfg = Fd3dConfig {
                h_min_um: fd_hmin,
                max_axis_pts: fd_max_axis,
                device: device_choice,
                ..Fd3dConfig::default()
            };
            let bem_cfg = Bem3dConfig {
                max_panels: bem_max_panels,
                max_panel_um: bem_max_panel_um,
                device: device_choice,
                ..Bem3dConfig::default()
            };

            let mut resolved_decision: Option<DeviceDecision> = None;
            let mut flat_result = if hierarchy.is_none() {
                let base = extract_gds_file(&gds, &stack, &cfg)?;
                let (refined, _mat, decision) = refine_with_3d_solver_checked(
                    base,
                    &stack,
                    solver_engine,
                    ext_mode,
                    &fd_cfg,
                    &bem_cfg,
                    fvm_grid_max,
                )?;
                resolved_decision = decision;
                Some(refined)
            } else {
                None
            };
            let device_decision = match resolved_decision {
                Some(d) => d,
                None => select_device(
                    device_choice,
                    &WorkloadProfile::serial_or_io(resolved_threads),
                )?,
            };
            if verbose {
                eprintln!("[rustrcx] {}", device_decision.summary_line());
            }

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

            let substrate = &stack.default_substrate_net;
            // Checked before any output is written, also when no SPICE file was asked for.
            let strict = if strict_ports && hierarchy.is_none() {
                Some(result.to_spice_subckt_strict(substrate, expected_ports.as_deref())?)
            } else {
                None
            };
            if let Some(sp) = &out_spice {
                if let Some(h) = &hierarchy {
                    let out = BufWriter::new(File::create(sp)?);
                    h.write_spice(out)?;
                } else {
                    let sub = strict.unwrap_or_else(|| result.to_spice_subckt(substrate));
                    let out = BufWriter::new(File::create(sp)?);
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

            let admittance_passed = admittance_check.as_ref().is_none_or(|c| c.passed);
            let elapsed_ms = started.elapsed().as_secs_f64() * 1e3;
            let summary = ExtractSummary {
                schema: EXTRACT_REPORT_SCHEMA,
                status: if admittance_passed {
                    "ok"
                } else {
                    "admittance_failed"
                },
                cell: result.layout.top_cell.clone(),
                pdk: result.pdk.clone(),
                corner: result.corner.clone(),
                engine: result.engine.clone(),
                mode: mode.to_ascii_lowercase(),
                device: DeviceReport::from(&device_decision),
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
                cut_report: result.cut_report.clone(),
            };

            if use_json {
                println!("{}", serde_json::to_string_pretty(&summary)?);
            } else if !quiet {
                println!(
                    "RustRCX [{} | {} | {} | {}] cell='{}' ({:.2} ms): {} nets, {} shapes, {} MOSFETs, C_gnd={:.3} fF, C_coup={:.3} fF, R_tot={:.2} ohm",
                    summary.pdk,
                    summary.corner,
                    summary.engine,
                    summary.device.selected,
                    summary.cell,
                    summary.elapsed_ms,
                    summary.nets,
                    summary.shapes,
                    summary.mosfets,
                    summary.total_ground_ff,
                    summary.total_coupling_ff,
                    summary.total_resistance_ohm
                );
                let warnings = summary.cut_report.iter().flat_map(|c| &c.warnings);
                for warning in warnings.clone().take(MAX_PRINTED_WARNINGS) {
                    eprintln!("WARNING: {warning}");
                }
                let hidden = warnings.count().saturating_sub(MAX_PRINTED_WARNINGS);
                if hidden > 0 {
                    eprintln!("WARNING: {hidden} more cut-cell warnings (use --json to see all)");
                }
            }
            if !admittance_passed {
                return Ok(ExitCode::from(1));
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
            bem_max_panels,
            bem_max_panel_um,
        } => {
            let started = Instant::now();
            let engine_kind = Solve3dEngine::parse(&engine)?;
            let pdk_kind = PdkKind::parse(&pdk).ok_or_else(|| {
                format!("unsupported PDK '{pdk}' (use sky130A, ihp-sg13g2, gf180mcuD)")
            })?;
            let corner_kind = Corner::parse(&corner)
                .ok_or_else(|| format!("unsupported corner '{corner}' (use min, nom, max)"))?;
            let stack = builtin_stack(pdk_kind, corner_kind);
            let lib = read_gds_file(&gds)?;
            let flat = lib.flatten(cell.as_deref(), &[])?;
            let res = extract_flattened_layout(&flat, &stack, &GdsExtractConfig::default());
            let boxes = layout_to_3d_boxes(&res.layout, &stack);
            let n_nets = res.layout.nets.len();
            let (mat, device_decision) = match engine_kind {
                Solve3dEngine::Bem => solve_cap_matrix_3d_bem_with_device(
                    n_nets,
                    &boxes,
                    &Bem3dConfig {
                        max_panels: bem_max_panels,
                        max_panel_um: bem_max_panel_um,
                        device: device_choice,
                        ..Bem3dConfig::default()
                    },
                )?,
                Solve3dEngine::Fd => solve_cap_matrix_3d_fd_with_device(
                    n_nets,
                    &boxes,
                    &stack.dielectrics,
                    &Fd3dConfig {
                        h_min_um: h_min,
                        max_axis_pts: max_axis,
                        device: device_choice,
                        ..Fd3dConfig::default()
                    },
                )?,
            };
            if verbose {
                eprintln!("[rustrcx] {}", device_decision.summary_line());
            }
            let elapsed_ms = started.elapsed().as_secs_f64() * 1e3;
            let net_names: Vec<&str> = res.layout.nets.iter().map(|n| n.name.as_str()).collect();
            let device_report = DeviceReport::from(&device_decision);
            if use_json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&serde_json::json!({
                        "cell": res.layout.top_cell,
                        "engine": engine_kind.canonical_name(),
                        "device": device_report,
                        "elapsed_ms": elapsed_ms,
                        "net_names": net_names,
                        "matrix": mat,
                    }))?
                );
            } else if !quiet {
                println!(
                    "3D Solve [{} | {}] cell='{}' ({:.2} ms) grid={:?} avg_iters={:.1} max_asym={:.2e} fF",
                    engine_kind.canonical_name(),
                    device_decision.selected.name(),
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
            let pdk_kind = PdkKind::parse(&pdk).ok_or_else(|| {
                format!("unsupported PDK '{pdk}' (use sky130A, ihp-sg13g2, gf180mcuD)")
            })?;
            let corner_kind = Corner::parse(&corner)
                .ok_or_else(|| format!("unsupported corner '{corner}' (use min, nom, max)"))?;
            let decision = select_device(
                device_choice,
                &WorkloadProfile::serial_or_io(resolved_threads),
            )?;
            if verbose {
                eprintln!("[rustrcx] {}", decision.summary_line());
            }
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

        Command::ListCells { gds } => {
            let decision = select_device(
                device_choice,
                &WorkloadProfile::serial_or_io(resolved_threads),
            )?;
            if verbose {
                eprintln!("[rustrcx] {}", decision.summary_line());
            }
            let lib = read_gds_file(&gds)?;
            let tops = lib.top_cells();
            if use_json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&serde_json::json!({
                        "dbu_per_um": lib.dbu_per_um,
                        "top_cells": tops,
                        "cell_count": lib.cells.len(),
                        "cells": lib.cells.keys().collect::<Vec<_>>(),
                    }))?
                );
            } else if !quiet {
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

    Ok(ExitCode::SUCCESS)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solve3d_engine_rejects_unknown_names() {
        assert_eq!(Solve3dEngine::parse("3d-fd"), Ok(Solve3dEngine::Fd));
        assert_eq!(Solve3dEngine::parse("3d-bem"), Ok(Solve3dEngine::Bem));
        assert_eq!(Solve3dEngine::parse("bem"), Ok(Solve3dEngine::Bem));
        assert!(Solve3dEngine::parse("2.5d").is_err());
        assert!(Solve3dEngine::parse("unknown-solver").is_err());
    }

    #[test]
    fn cli_parses_global_flags_and_aliases() {
        let cli = Cli::try_parse_from([
            "rustrcx",
            "extract-gds",
            "dummy.gds",
            "--device",
            "auto",
            "--format",
            "json",
            "--threads",
            "0",
            "-v",
            "--h-min",
            "0.1",
            "--max-axis",
            "48",
            "--bem-max-panels",
            "1024",
            "--bem-max-panel-um",
            "0.25",
        ])
        .expect("extract-gds aliases should parse");
        assert_eq!(cli.device, Some(CliDevice::Auto));
        assert_eq!(cli.format, OutputFormat::Json);
        assert_eq!(cli.threads, Some(0));
        assert!(cli.verbose);
        match cli.command {
            Command::ExtractGds(args) => {
                assert!((args.fd_hmin - 0.1).abs() < 1e-12);
                assert_eq!(args.fd_max_axis, 48);
                assert_eq!(args.bem_max_panels, 1024);
                assert!((args.bem_max_panel_um - 0.25).abs() < 1e-12);
            }
            _ => panic!("expected ExtractGds"),
        }

        let cli2 = Cli::try_parse_from([
            "rustrcx",
            "solve3d",
            "dummy.gds",
            "--fd-hmin",
            "0.05",
            "--fd-max-axis",
            "72",
            "--bem-max-panels",
            "4096",
            "--bem-max-panel-um",
            "0.2",
            "--json",
            "-q",
        ])
        .expect("solve3d aliases should parse");
        assert!(cli2.json);
        assert!(cli2.quiet);
        match cli2.command {
            Command::Solve3d {
                h_min,
                max_axis,
                bem_max_panels,
                bem_max_panel_um,
                ..
            } => {
                assert!((h_min - 0.05).abs() < 1e-12);
                assert_eq!(max_axis, 72);
                assert_eq!(bem_max_panels, 4096);
                assert!((bem_max_panel_um - 0.2).abs() < 1e-12);
            }
            _ => panic!("expected Solve3d"),
        }
    }
}
