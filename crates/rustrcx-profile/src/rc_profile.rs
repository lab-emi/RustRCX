//! `rustroad.rc-profile.v1` JSON profile loader and converter to [`RcTech`] / [`LocalTech`].

use crate::{ProfileError, Result};
use rustrcx_core::extract::{RcContext, RcLayer, RcTech};
use rustrcx_core::ir::{RouteLayer, RouteVia};
use rustrcx_core::local::{LocalLayerModel, LocalLayerPair, LocalTech};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

/// Schema identifier shared with `RustROAD`.
pub const RC_PROFILE_SCHEMA: &str = "rustroad.rc-profile.v1";
const MAX_PROFILE_BYTES: u64 = 16 * 1024 * 1024;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProfileUnits {
    pub length: String,
    pub capacitance: String,
    pub resistance: String,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProfileSource {
    pub role: String,
    pub path: PathBuf,
    pub sha256: String,
    pub bytes: u64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProfileContext {
    pub over: u32,
    pub under: Option<u32>,
    pub rows: Vec<[f64; 3]>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProfileOverlap {
    pub over: u32,
    pub pf_per_um2: f64,
    pub magic_nominal_af_per_um2: f64,
    pub table_corner_ratio: f64,
    pub table_corner_ratio_source: String,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProfileLayer {
    pub name: String,
    pub rules_metal: u32,
    pub width_um: f64,
    pub sheet_resistance_ohm_per_square: f64,
    pub contexts: Vec<ProfileContext>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub area_cap_pf_per_um2: Option<f64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub overlap_area: Vec<ProfileOverlap>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProfileCut {
    pub name: String,
    pub lower: String,
    pub upper: String,
    pub resistance_ohm_per_cut: f64,
    pub source: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lef_resistance_ohm_nominal: Option<f64>,
}

/// Complete `rustroad.rc-profile.v1` JSON profile.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RcProfile {
    pub schema: String,
    pub pdk: String,
    pub library: String,
    pub corner: String,
    pub pdk_version: String,
    pub technology_lef_sha256: String,
    pub units: ProfileUnits,
    pub magic_variant: String,
    pub lef_parasitics: String,
    pub sources: Vec<ProfileSource>,
    pub model: serde_json::Value,
    pub layers: Vec<ProfileLayer>,
    pub cuts: Vec<ProfileCut>,
    pub cross_checks: serde_json::Value,
    pub diagnostics: Vec<String>,
    pub generator: String,
}

/// File provenance hash pin.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ProfilePin {
    pub path: PathBuf,
    pub sha256: String,
    pub bytes: u64,
}

impl RcProfile {
    /// Load and validate a `rustroad.rc-profile.v1` JSON file from disk.
    ///
    /// # Errors
    /// Returns [`ProfileError`] on I/O error, byte cap, JSON error, or schema/unit mismatch.
    pub fn load(path: &Path) -> Result<(Self, ProfilePin)> {
        let meta = fs::metadata(path)?;
        if meta.len() > MAX_PROFILE_BYTES {
            return Err(ProfileError::Budget(format!(
                "rc_profile exceeds {MAX_PROFILE_BYTES} bytes"
            )));
        }
        let bytes = fs::read(path)?;
        let sha256 = format!("{:x}", Sha256::digest(&bytes));
        let profile: Self = serde_json::from_slice(&bytes)?;
        if profile.schema != RC_PROFILE_SCHEMA
            || profile.units.length != "um"
            || profile.units.capacitance != "pF"
            || profile.units.resistance != "ohm"
        {
            return Err(ProfileError::Invalid(
                "unsupported RC profile schema or units".into(),
            ));
        }
        Ok((
            profile,
            ProfilePin {
                path: path.to_path_buf(),
                sha256,
                bytes: bytes.len() as u64,
            },
        ))
    }

    /// Bind this profile to a concrete routing layer & via stack for `rustrcx-core`.
    ///
    /// # Errors
    /// Returns [`ProfileError::Invalid`] if any routing or cut layer is missing or mismatched.
    pub fn bind_rc_tech(
        &self,
        route_layers: &[RouteLayer],
        route_vias: &[RouteVia],
        dbu_per_um: f64,
    ) -> Result<RcTech> {
        let by_name: HashMap<&str, &ProfileLayer> =
            self.layers.iter().map(|l| (l.name.as_str(), l)).collect();
        let cuts: HashMap<&str, &ProfileCut> =
            self.cuts.iter().map(|c| (c.name.as_str(), c)).collect();

        let mut layers = Vec::with_capacity(route_layers.len());
        for l in route_layers {
            if l.vertical.is_none() {
                layers.push(None);
                continue;
            }
            let p = by_name.get(l.name.as_str()).ok_or_else(|| {
                ProfileError::Invalid(format!("routing layer {} absent from profile", l.name))
            })?;
            let width = p.width_um * dbu_per_um;
            if (width - width.round()).abs() > 1e-6 {
                return Err(ProfileError::Invalid(
                    "calibrated width is not an integer DBU".into(),
                ));
            }
            layers.push(Some(RcLayer {
                metal: p.rules_metal,
                width: width.round() as i64,
                sheet_ohm: p.sheet_resistance_ohm_per_square,
                contexts: p
                    .contexts
                    .iter()
                    .map(|c| RcContext {
                        over: c.over,
                        under: c.under,
                        rows: c.rows.clone(),
                    })
                    .collect(),
                area_cap: p.area_cap_pf_per_um2,
                overlap: p
                    .overlap_area
                    .iter()
                    .map(|o| (o.over, o.pf_per_um2))
                    .collect(),
            }));
        }

        let mut via_ohm = Vec::with_capacity(route_vias.len());
        for v in route_vias {
            let cut_layers: Vec<_> = v
                .shapes
                .iter()
                .filter(|s| route_layers[s.layer as usize].vertical.is_none())
                .collect();
            let first = cut_layers
                .first()
                .ok_or_else(|| ProfileError::Invalid("via without a cut shape".into()))?;
            if cut_layers.iter().any(|s| s.layer != first.layer) {
                return Err(ProfileError::Invalid(
                    "multi-layer cut vias are unsupported".into(),
                ));
            }
            let name = &route_layers[first.layer as usize].name;
            let cut = cuts.get(name.as_str()).ok_or_else(|| {
                ProfileError::Invalid(format!("cut layer {name} absent from profile"))
            })?;
            let lower = &route_layers[v.lower as usize].name;
            let upper = &route_layers[v.upper as usize].name;
            if &cut.lower != lower || &cut.upper != upper {
                return Err(ProfileError::Invalid(format!(
                    "cut {name} joins {}/{} but via {} joins {lower}/{upper}",
                    cut.lower, cut.upper, v.name
                )));
            }
            if !(cut.resistance_ohm_per_cut.is_finite() && cut.resistance_ohm_per_cut >= 0.0) {
                return Err(ProfileError::Invalid("invalid via resistance".into()));
            }
            via_ohm.push(cut.resistance_ohm_per_cut / cut_layers.len() as f64);
        }

        Ok(RcTech {
            dbu_per_um,
            layers,
            via_ohm,
        })
    }

    /// Derive a [`LocalTech`] for quick arbitrary-rectangle region inspection.
    #[must_use]
    pub fn to_local_tech(&self, dbu_per_um: f64) -> LocalTech {
        let mut layers = Vec::with_capacity(self.layers.len());
        let mut pairs = Vec::new();
        for (idx, l) in self.layers.iter().enumerate() {
            let sub = l.contexts.iter().find(|c| c.over == 0 && c.under.is_none());
            let (sidewall_k, halo, perim) = if let Some(ctx) = sub {
                let first = ctx.rows.first().copied().unwrap_or([0.2, 0.0, 0.0]);
                let last = ctx.rows.last().copied().unwrap_or([5.0, 0.0, 0.0]);
                // first[1] is pF/um at spacing first[0]; convert to aF: * 1e6.
                let k_af = first[1] * 1e6 * first[0];
                // Total isolated cap per um = 2 * last[2] pF/um; subtract area*width for perimeter.
                let area_af = l.area_cap_pf_per_um2.unwrap_or(0.0) * 1e6;
                let iso_af_per_um = 2.0 * last[2] * 1e6;
                let perim_af = ((iso_af_per_um - area_af * l.width_um).max(0.0)) * 0.5;
                (k_af, last[0], perim_af)
            } else {
                (0.0, 5.0, 0.0)
            };
            layers.push(LocalLayerModel {
                name: l.name.clone(),
                sheet_ohm_per_sq: l.sheet_resistance_ohm_per_square,
                area_cap_af_per_um2: l.area_cap_pf_per_um2.unwrap_or(0.0) * 1e6,
                perimeter_cap_af_per_um: perim,
                sidewall_k_af: sidewall_k,
                sidewall_offset_um: 0.0,
                halo_um: halo,
            });
            for ov in &l.overlap_area {
                if ov.over >= 1 && ((ov.over - 1) as usize) < idx {
                    pairs.push(LocalLayerPair {
                        upper: idx as u32,
                        lower: ov.over - 1,
                        overlap_af_per_um2: ov.pf_per_um2 * 1e6,
                        sideoverlap_upper_af_per_um: perim,
                        sideoverlap_lower_af_per_um: perim * 0.6,
                    });
                }
            }
        }
        LocalTech {
            dbu_per_um,
            layers,
            pairs,
        }
    }
}
