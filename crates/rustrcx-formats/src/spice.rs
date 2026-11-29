//! Deterministic SPICE / PEX subcircuit writer (`C`, `CC`, `R`, `RC`, `RCC` modes)
//! compatible with `RustSpice` and `ngspice`.

use serde::{Deserialize, Serialize};
use std::io::{self, Write};

/// Parasitic extraction netlist mode (superset of Magic & KPEX modes).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum ExtractionMode {
    /// Lumped grounded capacitances only (`C` to substrate/ground).
    C,
    /// Lumped capacitances including net-to-net couplings (`CC`).
    CC,
    /// Distributed resistances only (`R`, no capacitances).
    R,
    /// Distributed resistances + grounded capacitances (`RC`).
    RC,
    /// Full distributed resistances + grounded & coupled capacitances (`RCC`).
    #[default]
    RCC,
}

impl ExtractionMode {
    /// Parse a mode string (`c`, `cc`, `r`, `rc`, `rcc`).
    #[must_use]
    pub fn parse(s: &str) -> Option<Self> {
        match s.to_ascii_lowercase().as_str() {
            "c" => Some(Self::C),
            "cc" => Some(Self::CC),
            "r" => Some(Self::R),
            "rc" => Some(Self::RC),
            "rcc" => Some(Self::RCC),
            _ => None,
        }
    }

    /// Canonical uppercase mode string (`"C"`, `"CC"`, `"R"`, `"RC"`, `"RCC"`).
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::C => "C",
            Self::CC => "CC",
            Self::R => "R",
            Self::RC => "RC",
            Self::RCC => "RCC",
        }
    }

    /// Returns `true` if parasitic resistors should be emitted.
    #[must_use]
    pub const fn has_resistance(self) -> bool {
        matches!(self, Self::R | Self::RC | Self::RCC)
    }

    /// Returns `true` if parasitic capacitances should be emitted.
    #[must_use]
    pub const fn has_capacitance(self) -> bool {
        matches!(self, Self::C | Self::CC | Self::RC | Self::RCC)
    }

    /// Returns `true` if cross-net coupling capacitors should stay coupled rather than grounded.
    #[must_use]
    pub const fn keep_coupling(self) -> bool {
        matches!(self, Self::CC | Self::RCC)
    }
}

/// Extracted active/passive device instance to emit inside the SPICE subcircuit.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum SpiceDevice {
    /// MOSFET instance (`M<name> <d> <g> <s> <b> <model> W=... L=... AS=... AD=... PS=... PD=...`).
    Mosfet {
        name: String,
        drain: String,
        gate: String,
        source: String,
        bulk: String,
        model: String,
        w_um: f64,
        l_um: f64,
        as_um2: f64,
        ad_um2: f64,
        ps_um: f64,
        pd_um: f64,
        nf: u32,
        m: u32,
    },
    /// MIM or MOM capacitor (`XC<name>` or `C<name>`).
    Capacitor {
        name: String,
        pos: String,
        neg: String,
        model: Option<String>,
        cap_f: f64,
        w_um: f64,
        l_um: f64,
    },
    /// Drawn poly/diff/metal resistor (`XR<name>` or `R<name>`).
    Resistor {
        name: String,
        pos: String,
        neg: String,
        model: Option<String>,
        res_ohm: f64,
        w_um: f64,
        l_um: f64,
    },
    /// Blackboxed child subcircuit (`X<name> <pins...> <subckt>`).
    Subckt {
        name: String,
        pins: Vec<String>,
        cell: String,
    },
}

/// Parasitic resistor element in ohm.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SpiceResistor {
    pub name: String,
    pub node_a: String,
    pub node_b: String,
    pub ohm: f64,
}

/// Parasitic capacitor element in femtofarads (`fF`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SpiceCapacitor {
    pub name: String,
    pub node_a: String,
    pub node_b: String,
    pub ff: f64,
}

/// Complete extracted SPICE subcircuit ready for serialization.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct SpiceSubckt {
    pub name: String,
    pub ports: Vec<String>,
    pub substrate_net: String,
    pub pdk: String,
    pub corner: String,
    pub engine: String,
    pub devices: Vec<SpiceDevice>,
    pub resistors: Vec<SpiceResistor>,
    pub capacitors: Vec<SpiceCapacitor>,
}

/// Write a deterministic, ngspice/RustSpice-compatible SPICE PEX subcircuit.
///
/// # Errors
/// Returns any underlying I/O error from `writer`.
pub fn write_spice_subckt<W: Write>(subckt: &SpiceSubckt, mut writer: W) -> io::Result<()> {
    writeln!(writer, "* RustRCX Parasitic Extraction SPICE Netlist")?;
    writeln!(
        writer,
        "* Cell: {} | PDK: {} | Corner: {} | Engine: {}",
        subckt.name, subckt.pdk, subckt.corner, subckt.engine
    )?;
    writeln!(writer, "*")?;

    write!(writer, ".subckt {}", subckt.name)?;
    for port in &subckt.ports {
        write!(writer, " {port}")?;
    }
    writeln!(writer)?;

    if !subckt.devices.is_empty() {
        writeln!(writer, "* Extracted Devices")?;
        for dev in &subckt.devices {
            match dev {
                SpiceDevice::Mosfet {
                    name,
                    drain,
                    gate,
                    source,
                    bulk,
                    model,
                    w_um,
                    l_um,
                    as_um2,
                    ad_um2,
                    ps_um,
                    pd_um,
                    nf,
                    m,
                } => {
                    writeln!(
                        writer,
                        "X{name} {drain} {gate} {source} {bulk} {model} w={w_um:.6}u l={l_um:.6}u as={as_um2:.6}p ad={ad_um2:.6}p ps={ps_um:.6}u pd={pd_um:.6}u nf={nf} m={m}"
                    )?;
                }
                SpiceDevice::Capacitor {
                    name,
                    pos,
                    neg,
                    model,
                    cap_f,
                    w_um,
                    l_um,
                } => {
                    if let Some(mname) = model {
                        writeln!(
                            writer,
                            "X{name} {pos} {neg} {mname} w={w_um:.6}u l={l_um:.6}u"
                        )?;
                    } else {
                        writeln!(writer, "C{name} {pos} {neg} {:.6e}", cap_f)?;
                    }
                }
                SpiceDevice::Resistor {
                    name,
                    pos,
                    neg,
                    model,
                    res_ohm,
                    w_um,
                    l_um,
                } => {
                    if let Some(mname) = model {
                        writeln!(
                            writer,
                            "X{name} {pos} {neg} {mname} w={w_um:.6}u l={l_um:.6}u"
                        )?;
                    } else {
                        writeln!(writer, "R{name} {pos} {neg} {:.6}", res_ohm)?;
                    }
                }
                SpiceDevice::Subckt { name, pins, cell } => {
                    write!(writer, "X{name}")?;
                    for p in pins {
                        write!(writer, " {p}")?;
                    }
                    writeln!(writer, " {cell}")?;
                }
            }
        }
    }

    if !subckt.resistors.is_empty() {
        writeln!(writer, "* Parasitic Resistors")?;
        for r in &subckt.resistors {
            writeln!(writer, "{} {} {} {:.6}", r.name, r.node_a, r.node_b, r.ohm)?;
        }
    }

    if !subckt.capacitors.is_empty() {
        writeln!(writer, "* Parasitic Capacitors")?;
        for c in &subckt.capacitors {
            writeln!(writer, "{} {} {} {:.6}f", c.name, c.node_a, c.node_b, c.ff)?;
        }
    }

    writeln!(writer, ".ends {}", subckt.name)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn emits_deterministic_spice_subcircuit() {
        let sub = SpiceSubckt {
            name: "inv_1".into(),
            ports: vec!["A".into(), "Y".into(), "VDD".into(), "VSS".into()],
            substrate_net: "VSS".into(),
            pdk: "ihp-sg13g2".into(),
            corner: "nom".into(),
            engine: "2.5d+fvm".into(),
            devices: vec![SpiceDevice::Mosfet {
                name: "M0".into(),
                drain: "Y".into(),
                gate: "A".into(),
                source: "VSS".into(),
                bulk: "VSS".into(),
                model: "sg13_lv_nmos".into(),
                w_um: 0.42,
                l_um: 0.13,
                as_um2: 0.12,
                ad_um2: 0.12,
                ps_um: 1.4,
                pd_um: 1.4,
                nf: 1,
                m: 1,
            }],
            resistors: vec![SpiceResistor {
                name: "Rp0".into(),
                node_a: "Y".into(),
                node_b: "Y_1".into(),
                ohm: 1.25,
            }],
            capacitors: vec![SpiceCapacitor {
                name: "Cp0".into(),
                node_a: "Y".into(),
                node_b: "VSS".into(),
                ff: 0.423,
            }],
        };
        let mut buf = Vec::new();
        write_spice_subckt(&sub, &mut buf).expect("write spice");
        let text = String::from_utf8(buf).expect("utf8");
        assert!(text.contains(".subckt inv_1 A Y VDD VSS"));
        assert!(text.contains("XM0 Y A VSS VSS sg13_lv_nmos"));
        assert!(text.contains("Rp0 Y Y_1 1.250000"));
        assert!(text.contains("Cp0 Y VSS 0.423000f"));
        assert!(text.contains(".ends inv_1"));
    }
}
