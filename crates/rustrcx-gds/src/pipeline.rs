//! End-to-end GDSII parasitic extraction pipeline producing connected layout,
//! recognized devices, 2.5D/FVM distributed RC network, SPICE, SPEF, and `RustLayout` overlay.

use crate::Result;
use crate::connectivity::{
    ConnectedLayout, ExclusionLayerRule, ExclusionMode, PortLabelMode, extract_connectivity,
};
use crate::devices::{ExtractedDevices, extract_devices};
use crate::fvm_res::{ExtractedRcNetwork, build_distributed_rc_network};
use crate::gds_reader::{CutRule, FlattenedLayout, read_gds_file};
use crate::pex25d::{Cap25dResult, extract_cap_25d};
use rustrcx_formats::overlay::{OVERLAY_SCHEMA, OverlayNetSummary, ParasiticOverlay};
use rustrcx_formats::spef;
use rustrcx_formats::spice::{ExtractionMode, SpiceCapacitor, SpiceResistor, SpiceSubckt};
use rustrcx_profile::ProcessStack;
use std::collections::BTreeMap;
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
                match dev {
                    rustrcx_formats::spice::SpiceDevice::Mosfet {
                        drain,
                        gate,
                        source,
                        ..
                    } => match pin_idx {
                        0 => *drain = node.name.clone(),
                        1 => *gate = node.name.clone(),
                        2 => *source = node.name.clone(),
                        _ => {}
                    },
                    rustrcx_formats::spice::SpiceDevice::Capacitor { pos, neg, .. }
                    | rustrcx_formats::spice::SpiceDevice::Resistor { pos, neg, .. } => {
                        match pin_idx {
                            0 => *pos = node.name.clone(),
                            1 => *neg = node.name.clone(),
                            _ => {}
                        }
                    }
                    rustrcx_formats::spice::SpiceDevice::Subckt { .. } => {}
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
    let devices = extract_devices(&layout, stack);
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

    let network = build_distributed_rc_network(
        &layout,
        stack,
        &devices,
        &cap25d,
        config.mode.has_resistance(),
        config.mode.keep_coupling(),
        config.fvm_grid_max,
    );

    GdsExtractionResult {
        layout,
        devices,
        cap25d,
        network,
        pdk: stack.pdk.clone(),
        corner: stack.corner.as_str().into(),
        engine: "rustrcx-2.5d+fvm".into(),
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
}
