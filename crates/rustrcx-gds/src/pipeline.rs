//! End-to-end GDSII parasitic extraction pipeline producing connected layout,
//! recognized devices, 2.5D/FVM distributed RC network, SPICE, SPEF, and `RustLayout` overlay.

use crate::GdsError;
use crate::Result;
use crate::connectivity::{
    ConnectedLayout, ExclusionLayerRule, ExclusionMode, PortLabelMode, extract_connectivity,
};
use crate::devices::{DeviceTerminal, ExtractedDevices, extract_devices};
use crate::fvm_res::{ExtractedRcNetwork, build_distributed_rc_network};
use crate::gds_reader::{CutInstance, CutRule, FlattenedLayout, read_gds_file};
use crate::pex25d::{Cap25dResult, extract_cap_25d};
use crate::poly::subtract_rect_sets;
use crate::spatial::RectIndex;
use rustrcx_core::geom::Rect;
use rustrcx_formats::overlay::{OVERLAY_SCHEMA, OverlayNetSummary, ParasiticOverlay};
use rustrcx_formats::spef;
use rustrcx_formats::spice::{
    ExtractionMode, SpiceCapacitor, SpiceDevice, SpiceResistor, SpiceSubckt,
};
use rustrcx_profile::ProcessStack;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

/// Configuration for [`extract_gds_file`] and [`extract_flattened_layout`].
#[derive(Clone, Debug)]
pub struct GdsExtractConfig {
    pub cell: Option<String>,
    pub mode: ExtractionMode,
    pub port_labels: PortLabelMode,
    pub exclusion_mode: ExclusionMode,
    pub custom_exclusions: Vec<ExclusionLayerRule>,
    pub cut_rules: Vec<CutRule>,
    pub exclude_nets: Vec<String>,
    pub include_diagonal: bool,
    pub fvm_grid_max: usize,
    pub max_hotspots: usize,
    /// Minimum coupling capacitor (fF) to keep coupled; smaller ones ground at both nodes.
    pub min_coupling_ff: f64,
}

impl Default for GdsExtractConfig {
    fn default() -> Self {
        Self {
            cell: None,
            mode: ExtractionMode::RCC,
            port_labels: PortLabelMode::Auto,
            exclusion_mode: ExclusionMode::Ignore,
            custom_exclusions: Vec::new(),
            cut_rules: Vec::new(),
            exclude_nets: Vec::new(),
            include_diagonal: true,
            fvm_grid_max: 32,
            max_hotspots: 128,
            min_coupling_ff: 0.0,
        }
    }
}

/// One resolved boundary pin on a `--cut` blackboxed subcircuit instance.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CutPinReport {
    pub pin: String,
    pub net: String,
    pub layer: String,
}

/// Extracted conductors that run inside a cut cell on one of the cell's own layers.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CutOverlapReport {
    pub layer: String,
    pub shapes: usize,
    /// Overlapping area outside the cell's pin shapes, in square database units.
    pub area_dbu2: u64,
    pub bbox: Rect,
}

/// Summary of one blackboxed `--cut` child instance emitted as an `X` stub.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CutInstanceReport {
    pub instance: String,
    pub cell: String,
    pub excluded_shapes: usize,
    pub pins: Vec<CutPinReport>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub dangling_pins: Vec<String>,
    /// Extracted conductors on top of the cell's labelled pin shapes, in square database units.
    /// This contact metal is part of both the extracted layout and the cell.
    #[serde(default)]
    pub pin_contact_dbu2: u64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub overlaps: Vec<CutOverlapReport>,
}

/// Report of all `--cut` blackboxed cells excluded from flattening and emitted as `X` stubs.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct CutReport {
    pub cut_cells: Vec<String>,
    pub excluded_shapes: usize,
    /// Extracted conductor rectangles that overlap a cut cell with positive area: inside the
    /// bounds of the cell's conductors, on a layer the cell itself uses, and outside its labelled
    /// pin shapes. A rectangle counts once however many cut cells it crosses.
    pub overlapping_shapes: usize,
    pub instances: Vec<CutInstanceReport>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<String>,
}

/// Complete output of a full-GDS extraction pass.
#[derive(Clone, Debug)]
pub struct GdsExtractionResult {
    pub layout: ConnectedLayout,
    pub devices: ExtractedDevices,
    pub cap25d: Cap25dResult,
    pub network: ExtractedRcNetwork,
    pub pdk: String,
    pub corner: String,
    pub engine: String,
    pub cut_report: Option<CutReport>,
}

/// External ports of a strict netlist, and the label spellings the expected names replace.
pub(crate) struct StrictPorts {
    ports: Vec<String>,
    renamed: BTreeMap<String, String>,
}

impl StrictPorts {
    pub(crate) fn apply(self, sub: &mut SpiceSubckt) {
        sub.ports = self.ports;
        if self.renamed.is_empty() {
            return;
        }
        let devices = sub.devices.iter_mut().flat_map(SpiceDevice::nodes_mut);
        let resistors = sub.resistors.iter_mut();
        let capacitors = sub.capacitors.iter_mut();
        for node in devices
            .chain(resistors.flat_map(|r| [&mut r.node_a, &mut r.node_b]))
            .chain(capacitors.flat_map(|c| [&mut c.node_a, &mut c.node_b]))
        {
            if let Some(name) = self.renamed.get(node.as_str()) {
                node.clone_from(name);
            }
        }
    }
}

impl GdsExtractionResult {
    /// Convert the extracted design and RC network into a deterministic [`SpiceSubckt`].
    #[must_use]
    pub fn to_spice_subckt(&self, substrate_net: &str) -> SpiceSubckt {
        let mut ports: Vec<String> = self
            .layout
            .nets
            .iter()
            .filter(|n| n.is_port)
            .map(|n| n.name.clone())
            .collect();
        if ports.is_empty() {
            ports = self.layout.nets.iter().map(|n| n.name.clone()).collect();
        }

        let mut devices = self.devices.devices.clone();
        for &(dev_idx, pin_idx, node_id) in &self.network.device_pin_nodes {
            if let (Some(dev), Some(node)) = (
                devices.get_mut(dev_idx),
                self.network.nodes.get(node_id as usize),
            ) {
                if let Some(pin) = dev.nodes_mut().nth(usize::from(pin_idx)) {
                    *pin = node.name.clone();
                }
            }
        }

        let resistors: Vec<SpiceResistor> = self
            .network
            .resistors
            .iter()
            .enumerate()
            .map(|(i, r)| SpiceResistor {
                name: format!("Rp{i}"),
                node_a: self.network.nodes[r.node_a as usize].name.clone(),
                node_b: self.network.nodes[r.node_b as usize].name.clone(),
                ohm: r.ohm,
            })
            .collect();

        let capacitors: Vec<SpiceCapacitor> = self
            .network
            .capacitors
            .iter()
            .filter_map(|c| {
                let node_a = self.network.nodes[c.node_a as usize].name.clone();
                let node_b = match c.node_b {
                    Some(b) => self.network.nodes[b as usize].name.clone(),
                    None => substrate_net.to_owned(),
                };
                if node_a == node_b {
                    return None;
                }
                Some((node_a, node_b, c.ff))
            })
            .enumerate()
            .map(|(i, (node_a, node_b, ff))| SpiceCapacitor {
                name: format!("Cp{i}"),
                node_a,
                node_b,
                ff,
            })
            .collect();

        SpiceSubckt {
            name: self.layout.top_cell.clone(),
            ports,
            substrate_net: substrate_net.to_owned(),
            pdk: self.pdk.clone(),
            corner: self.corner.clone(),
            engine: self.engine.clone(),
            devices,
            resistors,
            capacitors,
        }
    }

    /// Convert the extracted design and RC network into a deterministic [`SpiceSubckt`] with
    /// strict external-port qualification (never falling back to dumping all internal nets when
    /// port labels are missing).
    ///
    /// When `expected_ports` is `Some`, every expected port must exist among the labeled external
    /// ports of the extracted layout, and the emitted `.SUBCKT` header preserves `expected_ports`
    /// in exact canonical order.
    ///
    /// # Errors
    /// Returns [`GdsError::Invalid`] if the layout has no labeled port, lacks an expected one, or
    /// the expected list is empty or repeats a name.
    pub fn to_spice_subckt_strict(
        &self,
        substrate_net: &str,
        expected_ports: Option<&[String]>,
    ) -> Result<SpiceSubckt> {
        let ports = self.strict_ports(expected_ports)?;
        let mut sub = self.to_spice_subckt(substrate_net);
        ports.apply(&mut sub);
        Ok(sub)
    }

    pub(crate) fn strict_ports(&self, expected_ports: Option<&[String]>) -> Result<StrictPorts> {
        let labeled_ports: Vec<String> = self
            .layout
            .nets
            .iter()
            .filter(|n| n.is_port)
            .map(|n| n.name.clone())
            .collect();
        if labeled_ports.is_empty() {
            return Err(GdsError::Invalid(format!(
                "strict port PEX rejected for cell '{}': extracted GDS has zero labeled external ports (refusing portless fallback)",
                self.layout.top_cell
            )));
        }

        let mut renamed: BTreeMap<String, String> = BTreeMap::new();
        let ports: Vec<String> = if let Some(expected) = expected_ports {
            if expected.is_empty() {
                return Err(GdsError::Invalid(
                    "strict port PEX rejected: expected_ports list must not be empty".into(),
                ));
            }
            let mut seen = BTreeSet::new();
            let mut missing = Vec::new();
            let mut ordered = Vec::with_capacity(expected.len());
            for want in expected {
                let key = want.to_ascii_lowercase();
                if !seen.insert(key) {
                    return Err(GdsError::Invalid(format!(
                        "strict port PEX rejected: duplicate expected port '{want}'"
                    )));
                }
                let matched = labeled_ports
                    .iter()
                    .find(|p| *p == want)
                    .or_else(|| labeled_ports.iter().find(|p| p.eq_ignore_ascii_case(want)));
                match matched {
                    Some(found) => {
                        if found != want {
                            renamed.insert(found.clone(), want.clone());
                        }
                        ordered.push(want.clone());
                    }
                    None => missing.push(want.clone()),
                }
            }
            if !missing.is_empty() {
                return Err(GdsError::Invalid(format!(
                    "strict port PEX rejected for cell '{}': missing labeled external port(s) [{}] (found: [{}])",
                    self.layout.top_cell,
                    missing.join(", "),
                    labeled_ports.join(", ")
                )));
            }
            ordered
        } else {
            let mut sorted = labeled_ports;
            sorted.sort();
            sorted
        };
        Ok(StrictPorts { ports, renamed })
    }

    /// Build a [`ParasiticOverlay`] consumed by `RustLayout` for interactive inspection.
    #[must_use]
    pub fn to_overlay(&self) -> ParasiticOverlay {
        let net_totals = self.cap25d.net_totals_ff();
        let mut shapes_per_net = vec![0usize; self.layout.nets.len()];
        for s in &self.layout.shapes {
            shapes_per_net[s.net as usize] += 1;
        }
        let mut dev_pins_per_net = vec![0usize; self.layout.nets.len()];
        for dt in &self.devices.terminals {
            dev_pins_per_net[dt.net as usize] += 1;
        }
        let mut r_per_net = vec![0.0f64; self.layout.nets.len()];
        for r in &self.network.resistors {
            let n = self.network.nodes[r.node_a as usize].net as usize;
            r_per_net[n] += r.ohm;
        }

        let mut nets = Vec::with_capacity(self.layout.nets.len());
        for net in &self.layout.nets {
            let idx = net.id as usize;
            let ground = self.cap25d.ground_ff[idx];
            let total = net_totals[idx];
            nets.push(OverlayNetSummary {
                net_id: net.id,
                name: net.name.clone(),
                bbox: net.bbox.unwrap_or_default(),
                ground_ff: ground,
                coupling_ff: (total - ground).max(0.0),
                total_ff: total,
                resistance_ohm: r_per_net[idx],
                device_pins: dev_pins_per_net[idx],
                shapes: shapes_per_net[idx],
            });
        }
        nets.sort_by(|a, b| {
            b.total_ff
                .total_cmp(&a.total_ff)
                .then_with(|| a.name.cmp(&b.name))
        });

        ParasiticOverlay {
            schema: OVERLAY_SCHEMA.into(),
            cell: self.layout.top_cell.clone(),
            pdk: self.pdk.clone(),
            corner: self.corner.clone(),
            engine: self.engine.clone(),
            dbu_per_um: self.layout.dbu_per_um,
            total_ground_ff: self.network.total_ground_ff,
            total_coupling_ff: self.network.total_coupling_ff,
            total_resistance_ohm: self.network.total_resistance_ohm,
            device_count: self.devices.devices.len(),
            nets,
            hotspots: self.cap25d.hotspots.clone(),
        }
    }

    /// Serialize the extracted RC network into deterministic IEEE 1481 SPEF (`pF`, `OHM`).
    ///
    /// # Errors
    /// Returns [`spef::SpefError`] on invalid values or I/O failure.
    pub fn write_spef<W: std::io::Write>(
        &self,
        mut out: W,
    ) -> std::result::Result<(), spef::SpefError> {
        let header = spef::Header {
            design: self.layout.top_cell.clone(),
            vendor: "RustRCX".into(),
            program: "rustrcx extract-gds".into(),
            version: env!("CARGO_PKG_VERSION").into(),
            date: "1970-01-01 00:00:00 (fixed for byte reproducibility)".into(),
        };
        let ports: Vec<(String, spef::Direction)> = self
            .layout
            .nets
            .iter()
            .filter(|n| n.is_port)
            .map(|n| (n.name.clone(), spef::Direction::Bidirectional))
            .collect();
        let net_names: Vec<&str> = self.layout.nets.iter().map(|n| n.name.as_str()).collect();

        // Group nodes, resistors, and capacitors by net.
        let n_nets = self.layout.nets.len();
        let mut net_nodes: Vec<Vec<u32>> = vec![Vec::new(); n_nets];
        let mut node_local_idx = vec![0u32; self.network.nodes.len()];
        for n in &self.network.nodes {
            let local = net_nodes[n.net as usize].len() as u32;
            node_local_idx[n.id as usize] = local;
            net_nodes[n.net as usize].push(n.id);
        }

        let mut net_res: Vec<Vec<(u32, u32, f64)>> = vec![Vec::new(); n_nets];
        for r in &self.network.resistors {
            let net = self.network.nodes[r.node_a as usize].net as usize;
            net_res[net].push((
                node_local_idx[r.node_a as usize],
                node_local_idx[r.node_b as usize],
                r.ohm,
            ));
        }

        let mut net_gnd: Vec<Vec<f64>> = net_nodes
            .iter()
            .map(|v| vec![0.0; v.len().max(1)])
            .collect();
        let mut net_coup: Vec<Vec<(u32, usize, u32, f64)>> = vec![Vec::new(); n_nets];
        for c in &self.network.capacitors {
            let pf = c.ff * 1e-3;
            if pf <= 0.0 {
                continue;
            }
            let na = &self.network.nodes[c.node_a as usize];
            let la = node_local_idx[c.node_a as usize];
            match c.node_b {
                None => {
                    net_gnd[na.net as usize][la as usize] += pf;
                }
                Some(b_id) => {
                    let nb = &self.network.nodes[b_id as usize];
                    let lb = node_local_idx[b_id as usize];
                    if na.net != nb.net {
                        net_coup[na.net as usize].push((la, nb.net as usize, lb, pf));
                        net_coup[nb.net as usize].push((lb, na.net as usize, la, pf));
                    }
                }
            }
        }

        let to_node = |net_id: usize, local: u32| -> spef::Node {
            if local == 0 && self.layout.nets[net_id].is_port {
                spef::Node::Port(self.layout.nets[net_id].name.clone())
            } else {
                spef::Node::Internal(local + 1)
            }
        };

        spef::write_streamed(
            &header,
            &ports,
            &net_names,
            std::iter::empty::<&str>(),
            |i| {
                let count = net_nodes[i].len().max(1);
                let nodes: Vec<spef::Node> = (0..count as u32).map(|k| to_node(i, k)).collect();
                let mut connections = Vec::new();
                if self.layout.nets[i].is_port {
                    connections.push(spef::Connection {
                        node: 0,
                        direction: spef::Direction::Bidirectional,
                        cell: None,
                    });
                }
                Ok(spef::Net {
                    name: self.layout.nets[i].name.clone(),
                    nodes,
                    connections,
                    ground: net_gnd[i].clone(),
                    couplings: net_coup[i].clone(),
                    resistors: net_res[i].clone(),
                })
            },
            |net_i, local| Ok(to_node(net_i, local)),
            &mut out,
        )
    }
}

/// Extract a GDSII (or `.gds.gz`) file end-to-end using [`ProcessStack`] and [`GdsExtractConfig`].
///
/// # Errors
/// Returns [`crate::GdsError`] on I/O, malformed GDS, cycle, missing cell, or budget error.
pub fn extract_gds_file(
    path: &Path,
    stack: &ProcessStack,
    config: &GdsExtractConfig,
) -> Result<GdsExtractionResult> {
    let lib = read_gds_file(path)?;
    let flat = lib.flatten(config.cell.as_deref(), &config.cut_rules)?;
    Ok(extract_flattened_layout(&flat, stack, config))
}

/// Run connectivity, device recognition, 2.5D capacitance, and 2D FVM resistance
/// on an already-flattened layout.
#[must_use]
pub fn extract_flattened_layout(
    flat: &FlattenedLayout,
    stack: &ProcessStack,
    config: &GdsExtractConfig,
) -> GdsExtractionResult {
    let layout = extract_connectivity(
        flat,
        stack,
        config.port_labels,
        config.exclusion_mode,
        &config.custom_exclusions,
        &config.exclude_nets,
    );
    let mut devices = extract_devices(&layout, stack);
    let cut_report = if flat.cut_instances.is_empty() {
        None
    } else {
        Some(attach_cut_subcircuits(
            &flat.cut_instances,
            &layout,
            stack,
            &mut devices,
        ))
    };
    let mut res = finish_extraction(layout, devices, stack, config);
    res.cut_report = cut_report;
    res
}

fn natural_pin_key(name: &str) -> (&str, Option<u64>, &str) {
    let split = name
        .rfind(|c: char| !c.is_ascii_digit())
        .map_or(0, |i| i + 1);
    let prefix = &name[..split];
    let num = name[split..].parse::<u64>().ok();
    (prefix, num, name)
}

/// How the extracted layout meets one cut cell.
#[derive(Default)]
struct CutOverlap {
    /// Shapes on the cell's own layers that reach beyond its pins.
    shapes: Vec<u32>,
    layers: Vec<CutOverlapReport>,
    pin_contact: u128,
    /// Shapes over the cell on layers it does not use, by layer name.
    crossing: Vec<(String, usize)>,
}

fn cut_overlap(
    cut: &CutInstance,
    layout: &ConnectedLayout,
    stack: &ProcessStack,
    grids: &[RectIndex],
) -> CutOverlap {
    let mut found = CutOverlap::default();
    let conductor_bounds = |li: usize| {
        let c = &stack.conductors[li];
        let bounds = c.gds_drawing.iter().chain(&c.gds_pin);
        bounds
            .filter_map(|pair| cut.layer_bounds.get(pair))
            .copied()
    };
    // Marker and fill-exclusion layers may reach far beyond the metal, so they do not count.
    let Some(area) = (0..grids.len())
        .flat_map(conductor_bounds)
        .reduce(Rect::union)
    else {
        return found;
    };
    let mut hits = Vec::new();
    for (li, grid) in grids.iter().enumerate() {
        let c = &stack.conductors[li];
        grid.query(area, &mut hits);
        let inside = hits.iter().filter_map(|&id| {
            let shape = layout.shapes[id as usize].rect;
            shape.intersection(area).map(|part| (id, part))
        });
        if conductor_bounds(li).next().is_none() {
            let count = inside.count();
            if count > 0 {
                found.crossing.push((c.name.clone(), count));
            }
            continue;
        }
        let labels: Vec<_> = cut
            .pin_labels
            .iter()
            .filter(|l| !l.text.trim().is_empty() && stack.conductor_for_label(l.layer) == Some(li))
            .collect();
        let pins: Vec<Rect> = cut
            .pin_shapes
            .iter()
            .filter(|(pair, _)| c.gds_pin.contains(pair) || c.gds_label.contains(pair))
            .map(|&(_, rect)| rect)
            .filter(|rect| labels.iter().any(|l| rect.contains_point(l.at)))
            .collect();
        let mut layer: Option<CutOverlapReport> = None;
        for (id, part) in inside {
            let near: Vec<Rect> = pins.iter().copied().filter(|p| p.overlaps(part)).collect();
            let mut beyond = 0u128;
            for rect in subtract_rect_sets(&[part], &near) {
                beyond += rect.area_u128();
                let entry = layer.get_or_insert_with(|| CutOverlapReport {
                    layer: c.name.clone(),
                    shapes: 0,
                    area_dbu2: 0,
                    bbox: rect,
                });
                entry.bbox = entry.bbox.union(rect);
            }
            found.pin_contact += part.area_u128() - beyond;
            if let Some(entry) = layer.as_mut().filter(|_| beyond > 0) {
                entry.shapes += 1;
                entry.area_dbu2 = entry.area_dbu2.saturating_add(clamp_area(beyond));
                found.shapes.push(id);
            }
        }
        found.layers.extend(layer);
    }
    found
}

fn clamp_area(area: u128) -> u64 {
    u64::try_from(area).unwrap_or(u64::MAX)
}

fn attach_cut_subcircuits(
    cut_instances: &[CutInstance],
    layout: &ConnectedLayout,
    stack: &ProcessStack,
    devices: &mut ExtractedDevices,
) -> CutReport {
    let grids: Vec<RectIndex> = layout
        .shapes_by_layer
        .iter()
        .map(|ids| RectIndex::new(ids.iter().map(|&id| (id, layout.shapes[id as usize].rect))))
        .collect();
    let mut ordered: Vec<&CutInstance> = cut_instances.iter().collect();
    ordered.sort_by(|a, b| {
        a.prefix
            .cmp(&b.prefix)
            .then_with(|| a.cell_name.cmp(&b.cell_name))
    });

    let mut cut_cells = BTreeSet::new();
    let mut overlapping = BTreeSet::new();
    let mut total_excluded = 0usize;
    let mut instances = Vec::with_capacity(ordered.len());
    let mut warnings = Vec::new();
    let mut hits = Vec::new();

    for cut in ordered {
        cut_cells.insert(cut.cell_name.clone());
        total_excluded = total_excluded.saturating_add(cut.excluded_shapes);

        let mut labels: Vec<_> = cut
            .pin_labels
            .iter()
            .filter(|l| !l.text.trim().is_empty())
            .collect();
        labels.sort_by(|a, b| {
            let ta = a.text.trim();
            let tb = b.text.trim();
            natural_pin_key(ta)
                .cmp(&natural_pin_key(tb))
                .then_with(|| a.layer.layer.cmp(&b.layer.layer))
                .then_with(|| a.layer.datatype.cmp(&b.layer.datatype))
                .then_with(|| a.at.cmp(&b.at))
        });

        let mut seen_pins = BTreeSet::new();
        let mut pin_nets = Vec::new();
        let mut pin_reports = Vec::new();
        let mut dangling_pins = Vec::new();
        let device_idx = devices.devices.len();

        for lbl in labels {
            let pin_name = lbl.text.trim();
            if !seen_pins.insert(pin_name.to_owned()) {
                continue;
            }
            let pin_slot = pin_nets.len();
            let mut matched: Option<(usize, u32, u32, Rect)> = None;
            if let Some(li) = stack.conductor_for_label(lbl.layer)
                && li < grids.len()
            {
                let pt = Rect::new(lbl.at[0], lbl.at[1], lbl.at[0], lbl.at[1]);
                grids[li].query(pt, &mut hits);
                if let Some(&sid) = hits.iter().min() {
                    matched = Some((li, sid, layout.shapes[sid as usize].net, pt));
                }
            }
            if let Some((li, sid, net, pt)) = matched {
                let net_name = layout.nets[net as usize].name.clone();
                let layer_name = stack.conductors.get(li).map_or_else(
                    || format!("{}/{}", lbl.layer.layer, lbl.layer.datatype),
                    |c| c.name.clone(),
                );
                if let Ok(pin_idx) = u8::try_from(pin_slot) {
                    devices.terminals.push(DeviceTerminal {
                        device_idx,
                        pin_idx,
                        layer: li,
                        shape_id: sid,
                        net,
                        rect: pt,
                    });
                }
                pin_nets.push(net_name.clone());
                pin_reports.push(CutPinReport {
                    pin: pin_name.to_owned(),
                    net: net_name,
                    layer: layer_name,
                });
            } else {
                let stub_net = format!("__unconnected_{}_{}", cut.prefix, pin_name);
                warnings.push(format!(
                    "cut instance '{}' (cell '{}') pin '{}' does not touch any extracted conductor",
                    cut.prefix, cut.cell_name, pin_name
                ));
                dangling_pins.push(pin_name.to_owned());
                pin_nets.push(stub_net.clone());
                pin_reports.push(CutPinReport {
                    pin: pin_name.to_owned(),
                    net: stub_net,
                    layer: format!("{}/{}", lbl.layer.layer, lbl.layer.datatype),
                });
            }
        }

        if pin_reports.is_empty() {
            warnings.push(format!(
                "cut instance '{}' (cell '{}') has no pin labels",
                cut.prefix, cut.cell_name
            ));
        }

        devices.devices.push(SpiceDevice::Subckt {
            name: cut.prefix.clone(),
            pins: pin_nets,
            cell: cut.cell_name.clone(),
        });
        devices.bounds.push(cut.bbox);

        let overlap = cut_overlap(cut, layout, stack, &grids);
        for part in &overlap.layers {
            warnings.push(format!(
                "cut instance '{}' (cell '{}') overlaps {} extracted {} shape(s) outside its pins",
                cut.prefix, cut.cell_name, part.shapes, part.layer
            ));
        }
        for (layer, count) in &overlap.crossing {
            warnings.push(format!(
                "cut instance '{}' (cell '{}') has {count} extracted {layer} shape(s) above or below it; their coupling to the cell is not extracted",
                cut.prefix, cut.cell_name
            ));
        }
        overlapping.extend(overlap.shapes);

        instances.push(CutInstanceReport {
            instance: format!("X{}", cut.prefix),
            cell: cut.cell_name.clone(),
            excluded_shapes: cut.excluded_shapes,
            pins: pin_reports,
            dangling_pins,
            pin_contact_dbu2: clamp_area(overlap.pin_contact),
            overlaps: overlap.layers,
        });
    }

    CutReport {
        cut_cells: cut_cells.into_iter().collect(),
        excluded_shapes: total_excluded,
        overlapping_shapes: overlapping.len(),
        instances,
        warnings,
    }
}

pub(crate) fn finish_extraction(
    layout: ConnectedLayout,
    devices: ExtractedDevices,
    stack: &ProcessStack,
    config: &GdsExtractConfig,
) -> GdsExtractionResult {
    let mut cap25d = if config.mode.has_capacitance() {
        extract_cap_25d(&layout, stack, config.include_diagonal, config.max_hotspots)
    } else {
        Cap25dResult {
            ground_ff: vec![0.0; layout.nets.len()],
            shape_ground_ff: vec![0.0; layout.shapes.len()],
            ..Cap25dResult::default()
        }
    };

    // Ground couplings below `min_coupling_ff` on both nets.
    if config.min_coupling_ff > 0.0 {
        let mut kept = BTreeMap::new();
        for ((a, b), c) in cap25d.coupling_ff {
            if c < config.min_coupling_ff {
                cap25d.ground_ff[a as usize] += c;
                cap25d.ground_ff[b as usize] += c;
            } else {
                kept.insert((a, b), c);
            }
        }
        cap25d.coupling_ff = kept;
    }

    let network = if config.mode == ExtractionMode::Devices {
        ExtractedRcNetwork::default()
    } else {
        build_distributed_rc_network(
            &layout,
            stack,
            &devices,
            &cap25d,
            config.mode.has_resistance(),
            config.mode.keep_coupling(),
            config.fvm_grid_max,
        )
    };

    GdsExtractionResult {
        layout,
        devices,
        cap25d,
        network,
        pdk: stack.pdk.clone(),
        corner: stack.corner.as_str().into(),
        engine: "rustrcx-2.5d+fvm".into(),
        cut_report: None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gds_reader::{GdsCell, GdsLabel, encode_gds_bytes, parse_gds_bytes};
    use rustrcx_core::geom::Rect;
    use rustrcx_profile::{Corner, GdsLayerPair, PdkKind, builtin_stack};

    #[test]
    fn extracts_cmos_inverter_devices_and_rc_parasitics_from_gds() {
        // Synthetic IHP SG13G2 CMOS inverter:
        // NMOS on p-substrate, PMOS in NWell, shared GatPoly gate A, Metal1 output Y, VDD & VSS rails.
        let mut cell = GdsCell {
            name: "inv_x1".into(),
            ..GdsCell::default()
        };
        // NWell covering top half (PMOS)
        cell.shapes
            .entry(GdsLayerPair::new(31, 0))
            .or_default()
            .push(Rect::new(0, 1200, 2000, 2600));
        // NMOS Activ (bottom) & PMOS Activ (top)
        cell.shapes
            .entry(GdsLayerPair::new(1, 0))
            .or_default()
            .extend([
                Rect::new(200, 200, 1800, 800),   // NMOS active: W=0.6um
                Rect::new(200, 1400, 1800, 2400), // PMOS active: W=1.0um
            ]);
        // Shared vertical GatPoly crossing both actives (L=0.13um -> 130 DBU)
        cell.shapes
            .entry(GdsLayerPair::new(5, 0))
            .or_default()
            .push(Rect::new(935, 100, 1065, 2500));
        // Contacts on S/D and Gate
        cell.shapes
            .entry(GdsLayerPair::new(6, 0))
            .or_default()
            .extend([
                Rect::new(400, 420, 560, 580),     // NMOS S -> VSS
                Rect::new(1400, 420, 1560, 580),   // NMOS D -> Y
                Rect::new(400, 1820, 560, 1980),   // PMOS S -> VDD
                Rect::new(1400, 1820, 1560, 1980), // PMOS D -> Y
                Rect::new(920, 1020, 1080, 1180),  // Gate -> A
            ]);
        // Metal1 routing: VSS, VDD, A, and Y connecting NMOS D to PMOS D
        cell.shapes
            .entry(GdsLayerPair::new(8, 0))
            .or_default()
            .extend([
                Rect::new(0, 0, 2000, 620),       // VSS rail (touches NMOS S contact)
                Rect::new(0, 1780, 2000, 2600),   // VDD rail (touches PMOS S contact)
                Rect::new(880, 980, 1120, 1220),  // A pin pad
                Rect::new(1360, 380, 1600, 2020), // Y vertical output bar
            ]);
        // Metal2 strap crossing Y
        cell.shapes
            .entry(GdsLayerPair::new(10, 0))
            .or_default()
            .push(Rect::new(1200, 900, 1800, 1300));
        // Labels
        cell.labels.extend([
            GdsLabel {
                layer: GdsLayerPair::new(8, 1),
                at: [100, 100],
                text: "VSS".into(),
                is_top: true,
            },
            GdsLabel {
                layer: GdsLayerPair::new(8, 1),
                at: [100, 2200],
                text: "VDD".into(),
                is_top: true,
            },
            GdsLabel {
                layer: GdsLayerPair::new(8, 1),
                at: [1000, 1100],
                text: "A".into(),
                is_top: true,
            },
            GdsLabel {
                layer: GdsLayerPair::new(8, 1),
                at: [1480, 1100],
                text: "Y".into(),
                is_top: true,
            },
            GdsLabel {
                layer: GdsLayerPair::new(10, 1),
                at: [1500, 1100],
                text: "CLK".into(),
                is_top: true,
            },
        ]);

        let bytes = encode_gds_bytes(1000.0, &[cell]);
        let lib = parse_gds_bytes(&bytes).expect("parse");
        let flat = lib.flatten(None, &[]).expect("flatten");
        let stack = builtin_stack(PdkKind::IhpSg13g2, Corner::Nom);
        let res = extract_flattened_layout(&flat, &stack, &GdsExtractConfig::default());

        assert_eq!(
            res.devices.mosfet_count, 2,
            "must recognize 1 NMOS + 1 PMOS"
        );
        assert!(res.network.total_ground_ff > 0.0);
        assert!(res.network.total_coupling_ff > 0.0);
        assert!(res.network.total_resistance_ohm > 0.0);

        // Verify SPICE output
        let sub = res.to_spice_subckt("VSS");
        let mut spice_buf = Vec::new();
        rustrcx_formats::spice::write_spice_subckt(&sub, &mut spice_buf).expect("spice");
        let spice_text = String::from_utf8(spice_buf).expect("utf8");
        assert!(spice_text.contains("sg13_lv_nmos"), "{spice_text}");
        assert!(spice_text.contains("sg13_lv_pmos"), "{spice_text}");

        // Verify SPEF output
        let mut spef_buf = Vec::new();
        res.write_spef(&mut spef_buf).expect("spef");
        let spef_text = String::from_utf8(spef_buf).expect("utf8");
        assert!(spef_text.contains("*SPEF \"IEEE 1481-1999\""));
        assert!(spef_text.contains("*D_NET"));
    }

    #[test]
    fn capacitance_monotonicity_holds_when_adding_nearby_conductors() {
        // Adding a parallel neighbor or crossing conductor must never decrease total net C.
        let stack = builtin_stack(PdkKind::Sky130A, Corner::Nom);
        let make_wire = |with_crossing: bool| {
            let mut cell = GdsCell {
                name: "mono".into(),
                ..GdsCell::default()
            };
            // met2 wire (69/20): 20 um x 0.2 um
            cell.shapes
                .entry(GdsLayerPair::new(69, 20))
                .or_default()
                .push(Rect::new(0, 0, 20_000, 200));
            cell.labels.push(GdsLabel {
                layer: GdsLayerPair::new(69, 5),
                at: [1000, 100],
                text: "VICTIM".into(),
                is_top: true,
            });
            if with_crossing {
                // met1 crossing (68/20) underneath
                cell.shapes
                    .entry(GdsLayerPair::new(68, 20))
                    .or_default()
                    .push(Rect::new(5000, -2000, 6000, 2200));
                cell.labels.push(GdsLabel {
                    layer: GdsLayerPair::new(68, 5),
                    at: [5500, -1000],
                    text: "AGG".into(),
                    is_top: true,
                });
            }
            let lib = parse_gds_bytes(&encode_gds_bytes(1000.0, &[cell])).expect("parse");
            let flat = lib.flatten(None, &[]).expect("flatten");
            let res = extract_flattened_layout(&flat, &stack, &GdsExtractConfig::default());
            let vid = res
                .layout
                .nets
                .iter()
                .find(|n| n.name == "VICTIM")
                .expect("victim")
                .id as usize;
            res.cap25d.net_totals_ff()[vid]
        };
        let c_iso = make_wire(false);
        let c_cross = make_wire(true);
        assert!(
            c_cross > c_iso,
            "monotonicity violated: isolated={c_iso} fF, crossed={c_cross} fF"
        );
    }

    #[test]
    fn strict_spice_subckt_rejects_portless_layout_and_enforces_port_order() {
        let stack = builtin_stack(PdkKind::Sky130A, Corner::Nom);

        // 1. Portless GDS (no text labels) must be rejected by strict mode.
        let mut unlabeled = GdsCell {
            name: "unlabeled_blk".into(),
            ..GdsCell::default()
        };
        unlabeled
            .shapes
            .entry(GdsLayerPair::new(68, 20))
            .or_default()
            .push(Rect::new(0, 0, 2000, 400));
        let lib_u = parse_gds_bytes(&encode_gds_bytes(1000.0, &[unlabeled])).expect("parse");
        let flat_u = lib_u.flatten(None, &[]).expect("flatten");
        let res_u = extract_flattened_layout(&flat_u, &stack, &GdsExtractConfig::default());
        let err = res_u
            .to_spice_subckt_strict("VSS", None)
            .expect_err("portless layout must fail strict port PEX");
        assert!(
            err.to_string().contains("zero labeled external ports"),
            "unexpected error: {err}"
        );

        // 2. Labeled GDS must preserve exact canonical port order and catch missing ports.
        let mut labeled = GdsCell {
            name: "labeled_blk".into(),
            ..GdsCell::default()
        };
        labeled
            .shapes
            .entry(GdsLayerPair::new(68, 20))
            .or_default()
            .push(Rect::new(0, 0, 2000, 400));
        labeled
            .shapes
            .entry(GdsLayerPair::new(69, 20))
            .or_default()
            .push(Rect::new(0, 2000, 2000, 2400));
        labeled.labels.push(GdsLabel {
            layer: GdsLayerPair::new(68, 5),
            at: [500, 200],
            text: "out_p".into(),
            is_top: true,
        });
        labeled.labels.push(GdsLabel {
            layer: GdsLayerPair::new(69, 5),
            at: [500, 2200],
            text: "IN_A".into(),
            is_top: true,
        });
        let lib_l = parse_gds_bytes(&encode_gds_bytes(1000.0, &[labeled])).expect("parse");
        let flat_l = lib_l.flatten(None, &[]).expect("flatten");
        let res_l = extract_flattened_layout(&flat_l, &stack, &GdsExtractConfig::default());

        let expected = vec!["OUT_P".to_string(), "IN_A".to_string()];
        let sub = res_l
            .to_spice_subckt_strict("VSS", Some(&expected))
            .expect("strict port order");
        assert_eq!(sub.ports, expected);

        let missing = vec!["IN_A".to_string(), "CLK".to_string()];
        let miss_err = res_l
            .to_spice_subckt_strict("VSS", Some(&missing))
            .expect_err("missing expected port must fail");
        assert!(
            miss_err.to_string().contains("CLK"),
            "unexpected missing-port error: {miss_err}"
        );
    }

    #[test]
    fn cut_cell_emits_subckt_stub_and_zero_overlap_report() {
        use crate::gds_reader::{CutRule, GdsRef};
        let stack = builtin_stack(PdkKind::IhpSg13g2, Corner::Nom);
        // Cut cell `L_D` on TopMetal2 (134/0 drawing, 134/25 label)
        let mut ind = GdsCell {
            name: "L_D".into(),
            ..GdsCell::default()
        };
        ind.shapes
            .entry(GdsLayerPair::new(134, 0))
            .or_default()
            .extend([
                Rect::new(0, 0, 10_000, 2_000),
                Rect::new(0, 2_000, 2_000, 10_000),
                Rect::new(8_000, 2_000, 10_000, 10_000),
            ]);
        ind.labels.extend([
            GdsLabel {
                layer: GdsLayerPair::new(134, 25),
                at: [1_000, 0],
                text: "P2".into(),
                is_top: false,
            },
            GdsLabel {
                layer: GdsLayerPair::new(134, 25),
                at: [9_000, 0],
                text: "P1".into(),
                is_top: false,
            },
        ]);

        let mut top = GdsCell {
            name: "PA_TOP".into(),
            ..GdsCell::default()
        };
        top.shapes
            .entry(GdsLayerPair::new(134, 0))
            .or_default()
            .extend([
                Rect::new(8_000, -10_000, 10_000, 0),
                Rect::new(0, -10_000, 2_000, 0),
            ]);
        top.labels.extend([
            GdsLabel {
                layer: GdsLayerPair::new(134, 25),
                at: [9_000, -5_000],
                text: "RF_IN".into(),
                is_top: true,
            },
            GdsLabel {
                layer: GdsLayerPair::new(134, 25),
                at: [1_000, -5_000],
                text: "RF_OUT".into(),
                is_top: true,
            },
        ]);
        top.refs.push(GdsRef {
            cell_name: "L_D".into(),
            reflect_x: false,
            angle_deg: 0.0,
            origin: [0, 0],
            array: None,
        });

        let lib = parse_gds_bytes(&encode_gds_bytes(1000.0, &[ind, top])).expect("parse");
        let rules = vec![CutRule {
            pattern: "L_D".into(),
            prefix: Some("L_D".into()),
        }];
        let flat = lib.flatten(Some("PA_TOP"), &rules).expect("flatten");
        let res = extract_flattened_layout(&flat, &stack, &GdsExtractConfig::default());
        let report = res.cut_report.as_ref().expect("cut_report present");
        assert_eq!(report.cut_cells, vec!["L_D".to_string()]);
        assert_eq!(report.excluded_shapes, 3);
        assert_eq!(report.overlapping_shapes, 0);
        assert_eq!(report.instances.len(), 1);
        assert_eq!(report.instances[0].instance, "XL_D");
        assert!(report.warnings.is_empty());
        assert_eq!(report.instances[0].pins[0].pin, "P1");
        assert_eq!(report.instances[0].pins[0].net, "RF_IN");
        assert_eq!(report.instances[0].pins[1].pin, "P2");
        assert_eq!(report.instances[0].pins[1].net, "RF_OUT");
        // Verify internal cut shapes did not leak into extracted layout.
        assert_eq!(res.layout.shapes.len(), 2);
        let sub = res.to_spice_subckt("VSS");
        let stub = sub
            .devices
            .iter()
            .find(|d| matches!(d, SpiceDevice::Subckt { cell, .. } if cell == "L_D"))
            .expect("Subckt stub emitted");
        if let SpiceDevice::Subckt { name, pins, .. } = stub {
            assert_eq!(name, "L_D");
            assert_eq!(pins.len(), 2);
            assert!(pins[0].starts_with("RF_IN"), "got {}", pins[0]);
            assert!(pins[1].starts_with("RF_OUT"), "got {}", pins[1]);
        }
    }

    const TM2: GdsLayerPair = GdsLayerPair::new(134, 0);

    fn shapes_on(name: &str, shapes: &[(GdsLayerPair, [i64; 4])]) -> GdsCell {
        let mut cell = GdsCell {
            name: name.into(),
            ..GdsCell::default()
        };
        for &(layer, [lx, ly, ux, uy]) in shapes {
            let rects = cell.shapes.entry(layer).or_default();
            rects.push(Rect::new(lx, ly, ux, uy));
        }
        cell
    }

    fn place(cell: &str, origin: [i64; 2], angle_deg: f64) -> crate::gds_reader::GdsRef {
        crate::gds_reader::GdsRef {
            cell_name: cell.into(),
            reflect_x: false,
            angle_deg,
            origin,
            array: None,
        }
    }

    /// U-shaped TopMetal2 winding, 10 um square, with drawn pins on its two upper ends and a
    /// fill-exclusion marker that reaches 5 um beyond the metal.
    fn winding() -> GdsCell {
        let pin = GdsLayerPair::new(134, 2);
        let mut cell = shapes_on(
            "L_D",
            &[
                (TM2, [0, 0, 10_000, 2_000]),
                (TM2, [0, 2_000, 2_000, 10_000]),
                (TM2, [8_000, 2_000, 10_000, 10_000]),
                (pin, [0, 8_000, 2_000, 10_000]),
                (pin, [8_000, 8_000, 10_000, 10_000]),
                (GdsLayerPair::new(134, 23), [-5_000, -5_000, 15_000, 15_000]),
            ],
        );
        for (text, x) in [("P1", 1_000), ("P2", 9_000)] {
            cell.labels.push(GdsLabel {
                layer: pin,
                at: [x, 9_000],
                text: text.into(),
                is_top: false,
            });
        }
        cell
    }

    fn cut_report(top: GdsCell, cut: GdsCell, others: Vec<GdsCell>) -> CutReport {
        let rules = [CutRule {
            pattern: cut.name.clone(),
            prefix: None,
        }];
        let name = top.name.clone();
        let cells = others.into_iter().chain([top, cut]);
        let lib = crate::gds_reader::GdsLibrary {
            dbu_per_um: 1000.0,
            cells: cells.map(|c| (c.name.clone(), c)).collect(),
        };
        let stack = builtin_stack(PdkKind::IhpSg13g2, Corner::Nom);
        let flat = lib.flatten(Some(&name), &rules).expect("flatten");
        extract_flattened_layout(&flat, &stack, &GdsExtractConfig::default())
            .cut_report
            .expect("cut report")
    }

    #[test]
    fn leads_that_stay_on_the_pins_of_a_cut_cell_do_not_overlap_it() {
        // Each lead covers its 2 x 2 um pin and leaves upwards, also under rotation. TopMetal2
        // over the marker margin is outside the metal of the cell.
        let mut top = shapes_on(
            "PA_TOP",
            &[
                (TM2, [0, 8_000, 2_000, 20_000]),
                (TM2, [8_000, 8_000, 10_000, 20_000]),
                (TM2, [11_000, 0, 14_000, 7_000]),
                (TM2, [80_000, 0, 92_000, 2_000]),
                (TM2, [80_000, 8_000, 92_000, 10_000]),
            ],
        );
        top.refs.push(place("L_D", [0, 0], 0.0));
        top.refs.push(place("L_D", [100_000, 0], 90.0));
        let report = cut_report(top, winding(), Vec::new());
        assert_eq!(report.overlapping_shapes, 0);
        assert_eq!(report.warnings, Vec::<String>::new());
        assert_eq!(report.instances.len(), 2);
        for instance in &report.instances {
            assert_eq!(instance.overlaps, Vec::new());
            assert_eq!(instance.pin_contact_dbu2, 2 * 2_000 * 2_000);
        }
    }

    #[test]
    fn extracted_metal_inside_a_cut_cell_is_counted_once_per_shape() {
        let leads = [
            (TM2, [0, 8_000, 2_000, 20_000]),
            (TM2, [8_000, 8_000, 10_000, 20_000]),
        ];
        let one = |shapes: &[(GdsLayerPair, [i64; 4])]| {
            let mut top = shapes_on("PA_TOP", shapes);
            top.refs.push(place("L_D", [0, 0], 0.0));
            cut_report(top, winding(), Vec::new())
        };

        // A lead that runs 500 nm past its pin.
        let report = one(&[(TM2, [0, 7_500, 2_000, 20_000]), leads[1]]);
        assert_eq!(report.overlapping_shapes, 1);
        let expected = CutOverlapReport {
            layer: "TopMetal2".into(),
            shapes: 1,
            area_dbu2: 2_000 * 500,
            bbox: Rect::new(0, 7_500, 2_000, 8_000),
        };
        assert_eq!(report.instances[0].overlaps, [expected]);
        assert_eq!(report.instances[0].pin_contact_dbu2, 2 * 2_000 * 2_000);
        assert!(report.warnings[0].contains("overlaps 1 extracted TopMetal2 shape(s)"));

        // Without its label a pin shape is ordinary metal: the netlist has no such pin.
        let mut unlabelled = winding();
        unlabelled.labels.pop();
        let mut top = shapes_on("PA_TOP", &leads);
        top.refs.push(place("L_D", [0, 0], 0.0));
        assert_eq!(
            cut_report(top, unlabelled, Vec::new()).overlapping_shapes,
            1
        );

        // Fill in the open centre touches no metal of the cell, but the cell's model lacks it.
        let fill = (TM2, [4_000, 4_000, 6_000, 6_000]);
        assert_eq!(one(&[leads[0], leads[1], fill]).overlapping_shapes, 1);

        // Metal1 below belongs to a layer the cell does not use: reported, not counted.
        let below = (GdsLayerPair::new(8, 0), [-2_000, 4_000, 12_000, 4_400]);
        let report = one(&[leads[0], leads[1], below]);
        assert_eq!(report.overlapping_shapes, 0);
        assert!(report.warnings[0].contains("1 extracted Metal1 shape(s) above or below it"));

        // One bar across two cells is one shape that overlaps both.
        let mut top = shapes_on("PA_TOP", &[(TM2, [4_000, 4_000, 26_000, 5_000])]);
        top.refs.push(place("L_D", [0, 0], 0.0));
        top.refs.push(place("L_D", [20_000, 0], 0.0));
        let report = cut_report(top, winding(), Vec::new());
        assert_eq!(report.overlapping_shapes, 1);
        assert!(report.instances.iter().all(|i| i.overlaps.len() == 1));
    }

    #[test]
    fn a_cut_cell_extends_over_every_element_of_its_arrays() {
        let metal3 = GdsLayerPair::new(30, 0);
        let mut cap = shapes_on("CAP", &[]);
        let mut fingers = place("FINGER", [0, 0], 0.0);
        fingers.array = Some((5, 1, [2_000, 0], [0, 0]));
        cap.refs.push(fingers);
        // The last finger spans x = 8..9 um.
        let mut top = shapes_on("PA_TOP", &[(metal3, [8_200, 200, 8_400, 400])]);
        top.refs.push(place("CAP", [0, 0], 0.0));
        let finger = shapes_on("FINGER", &[(metal3, [0, 0, 1_000, 1_000])]);
        let report = cut_report(top, cap, vec![finger]);
        assert_eq!(report.excluded_shapes, 5);
        assert_eq!(report.overlapping_shapes, 1);
    }
}
