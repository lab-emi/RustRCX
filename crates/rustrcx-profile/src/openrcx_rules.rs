//! Clean-room parser for OpenRCX calibration rule files, supporting single-width
//! and multi-width `WIDTH Table`, `OVER`, `UNDER`, `OVERUNDER`, `DIAGUNDER`, and `RESOVER`.

use crate::{ProfileError, Result};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Key `(metal, over, under)` identifying a vertical capacitance context.
pub type ContextKey = (u32, u32, Option<u32>);

/// Parsed OpenRCX rule deck.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct OpenRcxRules {
    /// Declared `LayerCount` in the rule deck.
    pub layer_count: u32,
    /// Calibrated widths in microns for each 1-based metal index (ascending).
    pub widths_um: BTreeMap<u32, Vec<f64>>,
    /// Per `(metal, width_um_bits, over, under)` rows `[spacing_um, cc_pf_per_um, cg_pf_per_um]`.
    pub cap_tables: BTreeMap<(u32, u64, u32, Option<u32>), Vec<[f64; 3]>>,
    /// Per `(metal, width_um_bits, diag_under_metal)` rows `[spacing_um, diag_cc_pf_per_um]`.
    pub diag_under: BTreeMap<(u32, u64, u32), Vec<[f64; 2]>>,
    /// Per `(metal, over)` resistance-per-um rows from `RESOVER` (`ohm/um`).
    pub res_over: BTreeMap<(u32, u32), Vec<f64>>,
}

impl OpenRcxRules {
    /// Default (minimum) calibrated width in microns for `metal`.
    #[must_use]
    pub fn default_width(&self, metal: u32) -> Option<f64> {
        self.widths_um.get(&metal).and_then(|v| v.first().copied())
    }

    /// Lookup capacitance rows at the default width for `(metal, over, under)`.
    #[must_use]
    pub fn default_context(
        &self,
        metal: u32,
        over: u32,
        under: Option<u32>,
    ) -> Option<&[[f64; 3]]> {
        let w = self.default_width(metal)?;
        self.cap_tables
            .get(&(metal, (w + 0.0).to_bits(), over, under))
            .map(Vec::as_slice)
    }

    /// Lookup isolated-side ground capacitance (`last_row[2]`) for `(metal, over, None)`.
    #[must_use]
    pub fn isolated_side_cap(&self, metal: u32, over: u32) -> Option<f64> {
        self.default_context(metal, over, None)?
            .last()
            .map(|r| r[2])
    }
}

fn parse_u32(tok: &str) -> Result<u32> {
    tok.parse::<u32>()
        .map_err(|_| ProfileError::Invalid(format!("invalid integer in OpenRCX rules: '{tok}'")))
}

fn parse_f64(tok: &str) -> Result<f64> {
    tok.parse::<f64>()
        .ok()
        .filter(|v| v.is_finite())
        .ok_or_else(|| ProfileError::Invalid(format!("invalid float in OpenRCX rules: '{tok}'")))
}

/// Parse an OpenRCX calibration table text into [`OpenRcxRules`].
///
/// # Errors
/// Returns [`ProfileError::Invalid`] if the header, `LayerCount`, or any `DIST` block is malformed.
pub fn parse_openrcx_rules(text: &str) -> Result<OpenRcxRules> {
    let lines: Vec<&str> = text.lines().collect();
    if lines.first().map(|l| l.trim()) != Some("Extraction Rules for OpenRCX") {
        return Err(ProfileError::Invalid(
            "unexpected OpenRCX calibration-table header".into(),
        ));
    }

    let at = |idx: usize| -> Result<&str> {
        lines
            .get(idx)
            .copied()
            .ok_or_else(|| ProfileError::Invalid("OpenRCX rules truncated inside block".into()))
    };

    let mut rules = OpenRcxRules::default();
    let mut layer_count: Option<u32> = None;
    let mut i = 0usize;

    while i < lines.len() {
        let line = lines[i].trim();
        let tokens: Vec<&str> = line.split_whitespace().collect();
        if let ["LayerCount", val] = tokens.as_slice() {
            layer_count = Some(parse_u32(val)?);
            i += 1;
            continue;
        }
        let is_metal = tokens.len() >= 3
            && tokens[0] == "Metal"
            && tokens[1].bytes().all(|b| b.is_ascii_digit());

        // `Metal <m> <KIND>` followed by `WIDTH Table <n> entries: <w1> ...`
        if is_metal
            && tokens.len() == 3
            && matches!(
                tokens[2],
                "RESOVER" | "OVER" | "UNDER" | "DIAGUNDER" | "OVERUNDER"
            )
        {
            let metal = parse_u32(tokens[1])?;
            let next = at(i + 1)?.trim();
            if let Some(rest) = next.strip_prefix("WIDTH Table ") {
                if let Some((_, vals)) = rest.split_once("entries:") {
                    let widths: Vec<f64> = vals
                        .split_whitespace()
                        .map(parse_f64)
                        .collect::<Result<_>>()?;
                    if !widths.is_empty() {
                        let entry = rules.widths_um.entry(metal).or_default();
                        for w in widths {
                            if !entry.iter().any(|&e| (e - w).abs() < 1e-12) {
                                entry.push(w);
                            }
                        }
                        entry.sort_by(f64::total_cmp);
                    }
                }
            }
            i += 2;
            continue;
        }

        // `Metal <m> OVER <a> [UNDER <b>]` / `UNDER <a>` / `DIAGUNDER <a>` / `RESOVER <a>`
        let is_ctx = is_metal
            && matches!(tokens[2], "RESOVER" | "OVER" | "UNDER" | "DIAGUNDER")
            && match tokens.len() {
                4 => tokens[3].bytes().all(|b| b.is_ascii_digit()),
                6 => {
                    tokens[3].bytes().all(|b| b.is_ascii_digit())
                        && tokens[4] == "UNDER"
                        && tokens[5].bytes().all(|b| b.is_ascii_digit())
                }
                _ => false,
            };
        if is_ctx {
            let metal = parse_u32(tokens[1])?;
            let kind = tokens[2];
            let a = parse_u32(tokens[3])?;
            let b = if tokens.len() == 6 {
                Some(parse_u32(tokens[5])?)
            } else {
                None
            };
            let head: Vec<&str> = at(i + 1)?.split_whitespace().collect();
            let (n, width_um) = match head.as_slice() {
                ["DIST", "count", count_s, "width", width_s] => {
                    (parse_u32(count_s)? as usize, parse_f64(width_s)?)
                }
                _ => {
                    return Err(ProfileError::Invalid(format!(
                        "missing DIST header after '{line}'"
                    )));
                }
            };
            let mut rows = Vec::with_capacity(n.min(4096));
            for k in 0..n {
                let fields: Vec<&str> = at(i + 2 + k)?.split_whitespace().collect();
                if fields.len() != 4 {
                    return Err(ProfileError::Invalid(format!(
                        "calibration row must have 4 fields in '{line}'"
                    )));
                }
                rows.push([
                    parse_f64(fields[0])?,
                    parse_f64(fields[1])?,
                    parse_f64(fields[2])?,
                    parse_f64(fields[3])?,
                ]);
            }
            if at(i + 2 + n)?.trim() != "END DIST" {
                return Err(ProfileError::Invalid(format!(
                    "unterminated DIST block '{line}'"
                )));
            }
            i += 3 + n;
            if n == 0 {
                continue;
            }
            let width_bits = (width_um + 0.0).to_bits();
            let entry = rules.widths_um.entry(metal).or_default();
            if !entry.iter().any(|&e| (e - width_um).abs() < 1e-12) {
                entry.push(width_um);
                entry.sort_by(f64::total_cmp);
            }
            match kind {
                "RESOVER" => {
                    rules
                        .res_over
                        .insert((metal, a), rows.iter().map(|r| r[3]).collect());
                }
                "DIAGUNDER" => {
                    let diag: Vec<[f64; 2]> = rows.iter().map(|r| [r[0], r[1]]).collect();
                    rules.diag_under.insert((metal, width_bits, a), diag);
                }
                "OVER" => {
                    let cap: Vec<[f64; 3]> = rows.iter().map(|r| [r[0], r[1], r[2]]).collect();
                    rules.cap_tables.insert((metal, width_bits, a, b), cap);
                }
                "UNDER" => {
                    let cap: Vec<[f64; 3]> = rows.iter().map(|r| [r[0], r[1], r[2]]).collect();
                    rules
                        .cap_tables
                        .insert((metal, width_bits, 0, Some(a)), cap);
                }
                _ => {}
            }
            continue;
        }
        i += 1;
    }

    rules.layer_count =
        layer_count.ok_or_else(|| ProfileError::Invalid("LayerCount missing".into()))?;
    Ok(rules)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_openrcx_over_under_diag_and_resover() {
        let sample = "\
Extraction Rules for OpenRCX
LayerCount 2
Metal 1 OVER
WIDTH Table 1 entries: 0.16
Metal 1 OVER 0
DIST count 2 width 0.16
0.16 0.000040 0.000025 0.0
1.00 0.000005 0.000045 0.0
END DIST
Metal 1 RESOVER 0
DIST count 1 width 0.16
0.16 0.0 0.0 0.6875
END DIST
Metal 2 DIAGUNDER 1
DIST count 1 width 0.20
0.20 0.000009 0.0 0.0
END DIST
";
        let rules = parse_openrcx_rules(sample).expect("parse openrcx rules");
        assert_eq!(rules.layer_count, 2);
        assert_eq!(rules.default_width(1), Some(0.16));
        assert_eq!(rules.isolated_side_cap(1, 0), Some(0.000045));
        assert_eq!(rules.res_over.get(&(1, 0)), Some(&vec![0.6875]));
        assert_eq!(
            rules.diag_under.get(&(2, 0.20f64.to_bits(), 1)),
            Some(&vec![[0.20, 0.000009]])
        );
    }
}
