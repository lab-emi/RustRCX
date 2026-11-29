//! Clean-room parser for Magic `.tech` / `-extract.tech` extraction sections.

use crate::{ProfileError, Result};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Parsed Magic `extract` section for one corner variant (e.g., `()`, `(hrhc)`, `(lrlc)`).
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct MagicExtractRules {
    /// Plane stack ordering (`plane_name -> order`, bottom to top).
    pub plane_order: BTreeMap<String, i32>,
    /// Conductor heights `(z_bottom_um, thickness_um)` keyed by Magic type/alias.
    pub heights_um: BTreeMap<String, (f64, f64)>,
    /// Sheet resistance in milliohms per square (`type -> mOhm/sq`).
    pub resist_mohm_per_sq: BTreeMap<String, f64>,
    /// Contact/via resistance in milliohms per cut (`contact_type -> mOhm/cut`).
    pub contact_mohm_per_cut: BTreeMap<String, f64>,
    /// Substrate area capacitance in `aF/um^2`.
    pub area_cap_af_per_um2: BTreeMap<String, f64>,
    /// Substrate perimeter/fringe capacitance in `aF/um`.
    pub perimeter_cap_af_per_um: BTreeMap<String, f64>,
    /// Lateral sidewall coupling `(K_af, offset_um)` in `C_sw = K / (d + offset)`.
    pub sidewall_af: BTreeMap<String, (f64, f64)>,
    /// Inter-layer overlap area capacitance `(upper, lower) -> aF/um^2`.
    pub overlap_af_per_um2: BTreeMap<(String, String), f64>,
    /// Inter-layer side-overlap fringe capacitance `(edge_type, plate_type) -> aF/um`.
    pub sideoverlap_af_per_um: BTreeMap<(String, String), f64>,
    /// Sidewall coupling search halo in microns (`sidehalo`).
    pub sidehalo_um: Option<f64>,
    /// Fringe shielding halo in microns (`fringeshieldhalo`).
    pub fringe_shield_halo_um: Option<f64>,
}

fn parse_f64(tok: &str) -> Result<f64> {
    tok.parse::<f64>()
        .ok()
        .filter(|v| v.is_finite())
        .ok_or_else(|| ProfileError::Invalid(format!("invalid float in magic tech: '{tok}'")))
}

/// Parse the `extract` section of a Magic technology file for one corner `variant`.
///
/// Typical variants are `"()"` (nominal), `"(hrhc)"` (high-R high-C / max),
/// `"(lrlc)"` (low-R low-C / min), `"(hrlc)"`, `"(lrhc)"`.
///
/// # Errors
/// Returns [`ProfileError::Invalid`] if the `extract` section is absent or malformed.
pub fn parse_magic_extract(text: &str, variant: &str) -> Result<MagicExtractRules> {
    let lines: Vec<&str> = text.lines().collect();
    let start = lines
        .iter()
        .position(|line| line.split('#').next().unwrap_or("").trim() == "extract")
        .ok_or_else(|| ProfileError::Invalid("magic extract section missing".into()))?;

    let mut rules = MagicExtractRules::default();
    let mut active: Vec<&str> = vec!["*"];

    for raw in &lines[start + 1..] {
        let stripped = raw.split('#').next().unwrap_or("").trim();
        if stripped == "end" {
            break;
        }
        if stripped.is_empty() || stripped.starts_with("style") {
            continue;
        }
        let tokens: Vec<&str> = stripped.split_whitespace().collect();
        if tokens.is_empty() {
            continue;
        }
        if tokens[0] == "variants" {
            let names = tokens
                .get(1)
                .ok_or_else(|| ProfileError::Invalid("magic variants line without names".into()))?;
            active = if *names == "*" {
                vec!["*"]
            } else {
                names.split(',').collect()
            };
            continue;
        }
        if !active.contains(&variant) && !active.contains(&"*") {
            continue;
        }
        match tokens[0] {
            "planeorder" if tokens.len() >= 3 => {
                if let Ok(ord) = tokens[2].parse::<i32>() {
                    rules.plane_order.insert(tokens[1].to_owned(), ord);
                }
            }
            "sidehalo" if tokens.len() >= 2 => {
                rules.sidehalo_um = Some(parse_f64(tokens[1])?);
            }
            "fringeshieldhalo" if tokens.len() >= 2 => {
                rules.fringe_shield_halo_um = Some(parse_f64(tokens[1])?);
            }
            "height" if tokens.len() >= 4 => {
                let z = parse_f64(tokens[2])?;
                let thick = parse_f64(tokens[3])?;
                for name in tokens[1].split(',') {
                    rules.heights_um.insert(name.to_owned(), (z, thick));
                }
            }
            "resist" if tokens.len() >= 3 && tokens[2] != "None" => {
                let val = parse_f64(tokens[2])?;
                let target = tokens[1];
                if let Some(inner) = target
                    .strip_prefix('(')
                    .and_then(|rest| rest.split_once(')').map(|(i, _)| i))
                {
                    rules.resist_mohm_per_sq.insert(inner.to_owned(), val);
                    for item in inner.split(',') {
                        rules.resist_mohm_per_sq.insert(item.to_owned(), val);
                    }
                } else {
                    let key = target.split('/').next().unwrap_or(target);
                    rules.resist_mohm_per_sq.insert(key.to_owned(), val);
                }
            }
            "contact" if tokens.len() >= 3 => {
                let val = parse_f64(tokens[2])?;
                for name in tokens[1].split(',') {
                    rules.contact_mohm_per_cut.insert(name.to_owned(), val);
                }
            }
            "defaultareacap" if tokens.len() >= 4 => {
                let val = parse_f64(tokens[3])?;
                for name in tokens[1].split(',') {
                    rules.area_cap_af_per_um2.insert(name.to_owned(), val);
                }
            }
            "defaultperimeter" if tokens.len() >= 4 => {
                let val = parse_f64(tokens[3])?;
                for name in tokens[1].split(',') {
                    rules.perimeter_cap_af_per_um.insert(name.to_owned(), val);
                }
            }
            "defaultsidewall" if tokens.len() >= 4 => {
                let k = parse_f64(tokens[3])?;
                let offset = if tokens.len() >= 5 {
                    parse_f64(tokens[4])?
                } else {
                    0.0
                };
                for name in tokens[1].split(',') {
                    rules.sidewall_af.insert(name.to_owned(), (k, offset));
                }
            }
            "defaultoverlap" if tokens.len() >= 6 => {
                let val = parse_f64(tokens[5])?;
                for upper in tokens[1].split(',') {
                    for lower in tokens[3].split(',') {
                        rules
                            .overlap_af_per_um2
                            .insert((upper.to_owned(), lower.to_owned()), val);
                    }
                }
            }
            "defaultsideoverlap" if tokens.len() >= 6 => {
                let val = parse_f64(tokens[5])?;
                for edge in tokens[1].split(',') {
                    for plate in tokens[3].split(',') {
                        rules
                            .sideoverlap_af_per_um
                            .insert((edge.to_owned(), plate.to_owned()), val);
                    }
                }
            }
            _ => {}
        }
    }
    Ok(rules)
}

/// Detect blanket placeholder contact blocks (e.g., GF180 `(hrhc)` giving 15 ohm
/// to every single contact type while nominal distinguishes them).
#[must_use]
pub fn has_blanket_placeholder_contacts(
    corner: &MagicExtractRules,
    nominal: &MagicExtractRules,
) -> bool {
    if corner.contact_mohm_per_cut.len() < 3 {
        return false;
    }
    let vals: Vec<f64> = corner.contact_mohm_per_cut.values().copied().collect();
    let all_zero = vals.iter().all(|&v| v == 0.0);
    if all_zero {
        return true;
    }
    let all_same = vals.iter().all(|&v| v == vals[0]);
    if !all_same {
        return false;
    }
    let mut nom_bits: Vec<u64> = nominal
        .contact_mohm_per_cut
        .values()
        .map(|&v| (v + 0.0).to_bits())
        .collect();
    nom_bits.sort_unstable();
    nom_bits.dedup();
    nom_bits.len() > 1
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_magic_extract_variants_and_sideoverlap() {
        let sample = "\
extract
 style ngspice variants (),(hrhc),(lrlc)
 sidehalo 8
 height allm1 1.04 0.42
variants ()
 resist (allm1)/metal1 110
 contact via1 9000
 defaultareacap allm1 metal1 35.015
 defaultperimeter allm1 metal1 39.585
 defaultsidewall allm1 metal1 28.735 -0.057
 defaultoverlap allm2 metal2 allm1 metal1 67.225
 defaultsideoverlap allm2 metal2 allm1 metal1 49.543
variants (hrhc)
 resist (allm1)/metal1 135
 contact via1 20000
end
";
        let nom = parse_magic_extract(sample, "()").expect("parse nominal");
        assert_eq!(nom.sidehalo_um, Some(8.0));
        assert_eq!(nom.heights_um.get("allm1"), Some(&(1.04, 0.42)));
        assert_eq!(nom.resist_mohm_per_sq.get("allm1"), Some(&110.0));
        assert_eq!(nom.contact_mohm_per_cut.get("via1"), Some(&9000.0));
        assert_eq!(nom.sidewall_af.get("allm1"), Some(&(28.735, -0.057)));
        assert_eq!(
            nom.overlap_af_per_um2
                .get(&("allm2".into(), "allm1".into())),
            Some(&67.225)
        );
        assert_eq!(
            nom.sideoverlap_af_per_um
                .get(&("allm2".into(), "allm1".into())),
            Some(&49.543)
        );
        let max = parse_magic_extract(sample, "(hrhc)").expect("parse max");
        assert_eq!(max.resist_mohm_per_sq.get("allm1"), Some(&135.0));
        assert_eq!(max.contact_mohm_per_cut.get("via1"), Some(&20000.0));
    }
}
