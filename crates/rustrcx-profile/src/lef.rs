//! Clean-room parser for Technology LEF layer electrical properties.

use crate::{ProfileError, Result};
use serde::{Deserialize, Serialize};

/// Parsed LEF `LAYER` record.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct TechLefLayer {
    pub name: String,
    pub kind: Option<String>,
    pub width_um: Option<f64>,
    pub rpersq_ohm: Option<f64>,
    pub cut_resistance_ohm: Option<f64>,
    pub cpersqdist: Option<f64>,
    pub edgecap: Option<f64>,
}

/// Parsed Technology LEF electrical summary.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct TechLef {
    pub layers: Vec<TechLefLayer>,
    /// True when the LEF warns that its parasitic values are placeholders (e.g., GF180).
    pub placeholder_parasitics: bool,
}

fn parse_f64(tok: &str) -> Result<f64> {
    tok.parse::<f64>()
        .ok()
        .filter(|v| v.is_finite())
        .ok_or_else(|| ProfileError::Invalid(format!("invalid float in LEF: '{tok}'")))
}

/// Parse electrical layer properties from a Technology LEF string.
///
/// # Errors
/// Returns [`ProfileError::Invalid`] if a `LAYER` block is malformed or unterminated.
pub fn parse_tech_lef(text: &str) -> Result<TechLef> {
    let mut layers = Vec::new();
    let mut current: Option<TechLefLayer> = None;

    for raw in text.lines() {
        let line = raw.split('#').next().unwrap_or("").trim();
        if line.is_empty() {
            continue;
        }
        let tokens: Vec<&str> = line.split_whitespace().collect();
        if current.is_none() {
            if tokens.len() == 2 && tokens[0] == "LAYER" {
                current = Some(TechLefLayer {
                    name: tokens[1].to_owned(),
                    ..TechLefLayer::default()
                });
            }
            continue;
        }
        let layer = current.as_mut().expect("checked is_some");
        if line == format!("END {}", layer.name) {
            layers.extend(current.take());
            continue;
        }
        let trimmed = line.trim_end_matches(';');
        let tokens: Vec<&str> = trimmed.split_whitespace().collect();
        match tokens.as_slice() {
            ["TYPE", kind, ..] => layer.kind = Some((*kind).to_owned()),
            ["WIDTH", val] => layer.width_um = Some(parse_f64(val)?),
            ["RESISTANCE", "RPERSQ", val, ..] => layer.rpersq_ohm = Some(parse_f64(val)?),
            ["RESISTANCE", val] => layer.cut_resistance_ohm = Some(parse_f64(val)?),
            ["CAPACITANCE", "CPERSQDIST", val, ..] => layer.cpersqdist = Some(parse_f64(val)?),
            ["EDGECAPACITANCE", val, ..] => layer.edgecap = Some(parse_f64(val)?),
            _ => {}
        }
    }
    if current.is_some() {
        return Err(ProfileError::Invalid("unterminated LEF LAYER block".into()));
    }
    Ok(TechLef {
        layers,
        placeholder_parasitics: text.contains("not correct Parasitic Information"),
    })
}
