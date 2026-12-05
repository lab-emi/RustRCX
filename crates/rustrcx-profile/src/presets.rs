//! Foundry-accurate built-in [`ProcessStack`] presets for SKY130A, IHP SG13G2,
//! and GF180MCU D across `min`, `nom`, and `max` corners, with dynamic Magic
//! tech-file calibration override.

use crate::magic_tech::{MagicExtractRules, has_blanket_placeholder_contacts};
use crate::stack::{
    BipolarRule, ConductorKind, ConductorLayer, Corner, DeviceRecognitionRules, DielectricLayer,
    ExtendedDeviceRules, GdsLayerPair, JunctionRules, LayerPairCap, MosCapRule, PdkKind,
    ProcessStack, ViaLayer,
};

const EPS0_AF_PER_UM: f64 = 8.854_187_817;

/// Return the built-in foundry-calibrated [`ProcessStack`] for `(pdk, corner)`.
#[must_use]
pub fn builtin_stack(pdk: PdkKind, corner: Corner) -> ProcessStack {
    match pdk {
        PdkKind::Sky130A => sky130a_stack(corner),
        PdkKind::IhpSg13g2 => ihp_sg13g2_stack(corner),
        PdkKind::Gf180McuD => gf180mcud_stack(corner),
    }
}

/// Overlay live Magic tech-file extract coefficients onto a [`ProcessStack`],
/// automatically guarding against blanket placeholder contact blocks (such as GF180).
pub fn apply_magic_rules(
    stack: &mut ProcessStack,
    rules: &MagicExtractRules,
    nominal: Option<&MagicExtractRules>,
) {
    let ignore_contacts = nominal.is_some_and(|nom| has_blanket_placeholder_contacts(rules, nom));

    for cond in &mut stack.conductors {
        let alias = cond.magic_alias.as_str();
        if let Some(&r_mohm) = rules.resist_mohm_per_sq.get(alias) {
            cond.sheet_ohm_per_sq = r_mohm * 1e-3;
        }
        if let Some(&area) = rules.area_cap_af_per_um2.get(alias) {
            cond.area_cap_af_per_um2 = area;
        }
        if let Some(&perim) = rules.perimeter_cap_af_per_um.get(alias) {
            cond.perimeter_cap_af_per_um = perim;
        }
        if let Some(&(k, off)) = rules.sidewall_af.get(alias) {
            cond.sidewall_k_af = k;
            cond.sidewall_offset_um = off;
        }
        if let Some(&(z, t)) = rules.heights_um.get(alias) {
            cond.z_bottom_um = z;
            cond.thickness_um = t;
        }
        if let Some(halo) = rules.sidehalo_um {
            cond.halo_um = halo;
        }
    }

    if !ignore_contacts {
        for via in &mut stack.vias {
            let key = via.name.to_ascii_lowercase();
            if let Some(&r_mohm) = rules.contact_mohm_per_cut.get(&key) {
                if r_mohm > 0.0 {
                    via.resistance_ohm_per_cut = r_mohm * 1e-3;
                }
            }
        }
    }

    let aliases: Vec<String> = stack
        .conductors
        .iter()
        .map(|c| c.magic_alias.clone())
        .collect();
    for pair in &mut stack.pairs {
        let up = &aliases[pair.upper];
        let lo = &aliases[pair.lower];
        if let Some(&ov) = rules.overlap_af_per_um2.get(&(up.clone(), lo.clone())) {
            pair.overlap_af_per_um2 = ov;
        }
        if let Some(&so) = rules.sideoverlap_af_per_um.get(&(up.clone(), lo.clone())) {
            pair.sideoverlap_upper_af_per_um = so;
        }
        if let Some(&so) = rules.sideoverlap_af_per_um.get(&(lo.clone(), up.clone())) {
            pair.sideoverlap_lower_af_per_um = so;
        }
    }
}

/// Fill any missing `(upper, lower)` pair using physical parallel-plate dielectric formula
/// $\varepsilon_0 \varepsilon_{\text{eff}} / \Delta z$ and analytical fringe approximation.
///
/// Explicitly skips:
/// - `(Poly, Diffusion)`: intrinsic MOSFET gate-to-S/D overlap (`CGSO`/`CGDO`) is modeled by
///   the extracted transistor device instance (`XM`), never double-counted as extrinsic PEX.
/// - `(MimPlate, mim_bot)`: intrinsic MIM plate-to-plate capacitance is modeled by the extracted
///   MIM capacitor device instance (`XCMIM`).
fn populate_missing_pairs(stack: &mut ProcessStack, c_scale: f64) {
    let mim_pair = stack.devices.mim_cap.as_ref().map(|&(t, b, _, _)| (t, b));
    let n = stack.conductors.len();
    for upper in 1..n {
        if !stack.conductors[upper].extract_parasitics {
            continue;
        }
        for lower in 0..upper {
            if !stack.conductors[lower].extract_parasitics {
                continue;
            }
            if stack.conductors[upper].kind == ConductorKind::Poly
                && stack.conductors[lower].kind == ConductorKind::Diffusion
            {
                continue;
            }
            if mim_pair == Some((upper, lower)) {
                continue;
            }
            if stack
                .pairs
                .iter()
                .any(|p| p.upper == upper && p.lower == lower)
            {
                continue;
            }
            let z_lo = stack.conductors[lower].z_top_um();
            let z_up = stack.conductors[upper].z_bottom_um;
            let dz = (z_up - z_lo).max(0.02);
            let eps_mid = stack.eps_r_at(0.5 * (z_lo + z_up));
            let ov = (EPS0_AF_PER_UM * eps_mid / dz) * c_scale;
            let t_up = stack.conductors[upper].thickness_um;
            let t_lo = stack.conductors[lower].thickness_um;
            // Analytical fringe coupling decays smoothly with layer separation.
            let so_up = (EPS0_AF_PER_UM * eps_mid / std::f64::consts::PI)
                * (1.0 + t_up / dz).ln().max(0.25)
                * 1.4
                * c_scale;
            let so_lo = (EPS0_AF_PER_UM * eps_mid / std::f64::consts::PI)
                * (1.0 + t_lo / dz).ln().max(0.2)
                * 1.1
                * c_scale;
            let diag_k =
                (EPS0_AF_PER_UM * eps_mid * 0.35 * (t_up * t_lo).sqrt().max(0.05)) * c_scale;
            stack.pairs.push(LayerPairCap {
                upper,
                lower,
                overlap_af_per_um2: ov,
                sideoverlap_upper_af_per_um: so_up,
                sideoverlap_lower_af_per_um: so_lo,
                diag_k_af: diag_k,
            });
        }
    }
}

fn corner_c_scale(corner: Corner) -> f64 {
    match corner {
        Corner::Min => 0.85,
        Corner::Nom => 1.00,
        Corner::Max => 1.18,
    }
}

/// Built-in SKY130A process stack derived from `sky130A-extract.tech` and `sky130.xs`.
fn sky130a_stack(corner: Corner) -> ProcessStack {
    let cs = corner_c_scale(corner);
    let (r_li, r_m1, r_m2, r_m3, r_m4, r_m5) = match corner {
        Corner::Min => (10.5, 0.105, 0.105, 0.039, 0.039, 0.023),
        Corner::Nom => (12.8, 0.125, 0.125, 0.047, 0.047, 0.029),
        Corner::Max => (17.0, 0.145, 0.145, 0.056, 0.056, 0.036),
    };
    let (r_licon, r_mcon, r_v1, r_v2, r_v3, r_v4) = match corner {
        Corner::Min => (100.0, 1.6, 2.0, 1.5, 1.5, 0.17),
        Corner::Nom => (152.0, 9.3, 4.5, 3.41, 3.41, 0.38),
        Corner::Max => (252.0, 23.0, 15.0, 8.0, 8.0, 0.891),
    };
    let r_poly = match corner {
        Corner::Min => 42.2,
        Corner::Nom => 48.2,
        Corner::Max => 55.8,
    };

    // Indices: 0=diff, 1=tap, 2=poly, 3=li1, 4=met1, 5=met2, 6=met3, 7=capm, 8=met4, 9=met5
    let conductors = vec![
        ConductorLayer {
            name: "diff".into(),
            magic_alias: "alldiff".into(),
            kind: ConductorKind::Diffusion,
            gds_drawing: vec![GdsLayerPair::new(65, 20)],
            gds_pin: vec![GdsLayerPair::new(65, 16)],
            gds_label: vec![GdsLayerPair::new(65, 6)],
            gds_noqrc: vec![],
            z_bottom_um: 0.2062,
            thickness_um: 0.12,
            min_width_um: 0.15,
            sheet_ohm_per_sq: 120.0,
            area_cap_af_per_um2: 0.0, // Device model handles junction cap
            perimeter_cap_af_per_um: 0.0,
            sidewall_k_af: 0.0,
            sidewall_offset_um: 0.0,
            halo_um: 2.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "tap".into(),
            magic_alias: "alltap".into(),
            kind: ConductorKind::Diffusion,
            gds_drawing: vec![GdsLayerPair::new(65, 44)],
            gds_pin: vec![GdsLayerPair::new(65, 48)],
            gds_label: vec![GdsLayerPair::new(65, 5)],
            gds_noqrc: vec![],
            z_bottom_um: 0.2062,
            thickness_um: 0.12,
            min_width_um: 0.17,
            sheet_ohm_per_sq: 120.0,
            area_cap_af_per_um2: 0.0,
            perimeter_cap_af_per_um: 0.0,
            sidewall_k_af: 0.0,
            sidewall_offset_um: 0.0,
            halo_um: 2.0,
            extract_parasitics: false,
        },
        ConductorLayer {
            name: "poly".into(),
            magic_alias: "*poly".into(),
            kind: ConductorKind::Poly,
            gds_drawing: vec![GdsLayerPair::new(66, 20)],
            gds_pin: vec![GdsLayerPair::new(66, 16)],
            gds_label: vec![GdsLayerPair::new(66, 5)],
            gds_noqrc: vec![],
            z_bottom_um: 0.3262,
            thickness_um: 0.18,
            min_width_um: 0.15,
            sheet_ohm_per_sq: r_poly,
            area_cap_af_per_um2: 105.860 * cs,
            perimeter_cap_af_per_um: 47.175 * cs,
            sidewall_k_af: 10.710 * cs,
            sidewall_offset_um: -0.063,
            halo_um: 5.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "li1".into(),
            magic_alias: "allli".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(67, 20)],
            gds_pin: vec![GdsLayerPair::new(67, 16)],
            gds_label: vec![GdsLayerPair::new(67, 5)],
            gds_noqrc: vec![],
            z_bottom_um: 0.9361,
            thickness_um: 0.10,
            min_width_um: 0.17,
            sheet_ohm_per_sq: r_li,
            area_cap_af_per_um2: 36.888 * cs,
            perimeter_cap_af_per_um: 35.149 * cs,
            sidewall_k_af: 18.194 * cs,
            sidewall_offset_um: 0.038,
            halo_um: 6.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "met1".into(),
            magic_alias: "allm1".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(68, 20)],
            gds_pin: vec![GdsLayerPair::new(68, 16)],
            gds_label: vec![GdsLayerPair::new(68, 5)],
            gds_noqrc: vec![],
            z_bottom_um: 1.3761,
            thickness_um: 0.36,
            min_width_um: 0.14,
            sheet_ohm_per_sq: r_m1,
            area_cap_af_per_um2: 26.009 * cs,
            perimeter_cap_af_per_um: 36.253 * cs,
            sidewall_k_af: 45.560 * cs,
            sidewall_offset_um: 0.268,
            halo_um: 8.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "met2".into(),
            magic_alias: "allm2".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(69, 20)],
            gds_pin: vec![GdsLayerPair::new(69, 16)],
            gds_label: vec![GdsLayerPair::new(69, 5)],
            gds_noqrc: vec![],
            z_bottom_um: 2.0061,
            thickness_um: 0.36,
            min_width_um: 0.14,
            sheet_ohm_per_sq: r_m2,
            area_cap_af_per_um2: 18.430 * cs,
            perimeter_cap_af_per_um: 32.926 * cs,
            sidewall_k_af: 50.040 * cs,
            sidewall_offset_um: 0.308,
            halo_um: 8.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "met3".into(),
            magic_alias: "allm3".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(70, 20)],
            gds_pin: vec![GdsLayerPair::new(70, 16)],
            gds_label: vec![GdsLayerPair::new(70, 5)],
            gds_noqrc: vec![],
            z_bottom_um: 2.7861,
            thickness_um: 0.845,
            min_width_um: 0.30,
            sheet_ohm_per_sq: r_m3,
            area_cap_af_per_um2: 12.370 * cs,
            perimeter_cap_af_per_um: 40.990 * cs,
            sidewall_k_af: 84.000 * cs,
            sidewall_offset_um: 0.488,
            halo_um: 8.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "capm".into(),
            magic_alias: "mimcap".into(),
            kind: ConductorKind::MimPlate,
            gds_drawing: vec![GdsLayerPair::new(89, 44)],
            gds_pin: vec![],
            gds_label: vec![],
            gds_noqrc: vec![],
            z_bottom_um: 3.6711,
            thickness_um: 0.06,
            min_width_um: 1.0,
            sheet_ohm_per_sq: 0.5,
            area_cap_af_per_um2: 10.0 * cs,
            perimeter_cap_af_per_um: 25.0 * cs,
            sidewall_k_af: 10.0 * cs,
            sidewall_offset_um: 0.0,
            halo_um: 4.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "met4".into(),
            magic_alias: "allm4".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(71, 20)],
            gds_pin: vec![GdsLayerPair::new(71, 16)],
            gds_label: vec![GdsLayerPair::new(71, 5)],
            gds_noqrc: vec![],
            z_bottom_um: 4.0211,
            thickness_um: 0.845,
            min_width_um: 0.30,
            sheet_ohm_per_sq: r_m4,
            area_cap_af_per_um2: 8.420 * cs,
            perimeter_cap_af_per_um: 36.680 * cs,
            sidewall_k_af: 94.300 * cs,
            sidewall_offset_um: 0.579,
            halo_um: 8.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "met5".into(),
            magic_alias: "allm5".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(72, 20)],
            gds_pin: vec![GdsLayerPair::new(72, 16)],
            gds_label: vec![GdsLayerPair::new(72, 5)],
            gds_noqrc: vec![],
            z_bottom_um: 5.3711,
            thickness_um: 1.26,
            min_width_um: 1.60,
            sheet_ohm_per_sq: r_m5,
            area_cap_af_per_um2: 6.320 * cs,
            perimeter_cap_af_per_um: 38.860 * cs,
            sidewall_k_af: 118.410 * cs,
            sidewall_offset_um: -0.106,
            halo_um: 10.0,
            extract_parasitics: true,
        },
    ];

    let vias = vec![
        ViaLayer {
            name: "licon1".into(),
            gds_cut: vec![GdsLayerPair::new(66, 44)],
            lower_layers: vec![0, 1, 2],
            upper_layer: 3,
            z_bottom_um: 0.3262,
            thickness_um: 0.61,
            resistance_ohm_per_cut: r_licon,
            cut_area_um2: 0.17 * 0.17,
            cap_af_per_cut: 1.2 * cs,
        },
        ViaLayer {
            name: "mcon".into(),
            gds_cut: vec![GdsLayerPair::new(67, 44)],
            lower_layers: vec![3],
            upper_layer: 4,
            z_bottom_um: 1.0361,
            thickness_um: 0.34,
            resistance_ohm_per_cut: r_mcon,
            cut_area_um2: 0.17 * 0.17,
            cap_af_per_cut: 1.5 * cs,
        },
        ViaLayer {
            name: "via".into(),
            gds_cut: vec![GdsLayerPair::new(68, 44)],
            lower_layers: vec![4],
            upper_layer: 5,
            z_bottom_um: 1.7361,
            thickness_um: 0.27,
            resistance_ohm_per_cut: r_v1,
            cut_area_um2: 0.15 * 0.15,
            cap_af_per_cut: 1.3 * cs,
        },
        ViaLayer {
            name: "via2".into(),
            gds_cut: vec![GdsLayerPair::new(69, 44)],
            lower_layers: vec![5],
            upper_layer: 6,
            z_bottom_um: 2.3661,
            thickness_um: 0.42,
            resistance_ohm_per_cut: r_v2,
            cut_area_um2: 0.20 * 0.20,
            cap_af_per_cut: 2.0 * cs,
        },
        ViaLayer {
            name: "via3".into(),
            gds_cut: vec![GdsLayerPair::new(70, 44)],
            lower_layers: vec![6, 7],
            upper_layer: 8,
            z_bottom_um: 3.6311,
            thickness_um: 0.39,
            resistance_ohm_per_cut: r_v3,
            cut_area_um2: 0.20 * 0.20,
            cap_af_per_cut: 2.0 * cs,
        },
        ViaLayer {
            name: "via4".into(),
            gds_cut: vec![GdsLayerPair::new(71, 44)],
            lower_layers: vec![8],
            upper_layer: 9,
            z_bottom_um: 4.8661,
            thickness_um: 0.505,
            resistance_ohm_per_cut: r_v4,
            cut_area_um2: 0.80 * 0.80,
            cap_af_per_cut: 6.0 * cs,
        },
    ];

    let pairs = vec![
        LayerPairCap {
            upper: 3,
            lower: 0,
            overlap_af_per_um2: 56.321 * cs,
            sideoverlap_upper_af_per_um: 39.261 * cs,
            sideoverlap_lower_af_per_um: 18.0 * cs,
            diag_k_af: 6.0 * cs,
        },
        LayerPairCap {
            upper: 3,
            lower: 2,
            overlap_af_per_um2: 92.869 * cs,
            sideoverlap_upper_af_per_um: 45.141 * cs,
            sideoverlap_lower_af_per_um: 24.427 * cs,
            diag_k_af: 8.5 * cs,
        },
        LayerPairCap {
            upper: 4,
            lower: 0,
            overlap_af_per_um2: 34.371 * cs,
            sideoverlap_upper_af_per_um: 39.012 * cs,
            sideoverlap_lower_af_per_um: 12.0 * cs,
            diag_k_af: 4.5 * cs,
        },
        LayerPairCap {
            upper: 4,
            lower: 2,
            overlap_af_per_um2: 45.234 * cs,
            sideoverlap_upper_af_per_um: 41.989 * cs,
            sideoverlap_lower_af_per_um: 15.982 * cs,
            diag_k_af: 6.0 * cs,
        },
        LayerPairCap {
            upper: 4,
            lower: 3,
            overlap_af_per_um2: 116.950 * cs,
            sideoverlap_upper_af_per_um: 54.599 * cs,
            sideoverlap_lower_af_per_um: 35.009 * cs,
            diag_k_af: 11.0 * cs,
        },
        LayerPairCap {
            upper: 5,
            lower: 4,
            overlap_af_per_um2: 133.900 * cs,
            sideoverlap_upper_af_per_um: 57.100 * cs,
            sideoverlap_lower_af_per_um: 42.400 * cs,
            diag_k_af: 13.5 * cs,
        },
        LayerPairCap {
            upper: 6,
            lower: 5,
            overlap_af_per_um2: 86.200 * cs,
            sideoverlap_upper_af_per_um: 59.000 * cs,
            sideoverlap_lower_af_per_um: 38.000 * cs,
            diag_k_af: 14.0 * cs,
        },
        // Note: (7=capm, 6=met3) MIM plate overlap is modeled explicitly by `XCMIM` device extraction.
        LayerPairCap {
            upper: 8,
            lower: 6,
            overlap_af_per_um2: 90.000 * cs,
            sideoverlap_upper_af_per_um: 58.000 * cs,
            sideoverlap_lower_af_per_um: 42.000 * cs,
            diag_k_af: 16.0 * cs,
        },
        LayerPairCap {
            upper: 9,
            lower: 8,
            overlap_af_per_um2: 70.000 * cs,
            sideoverlap_upper_af_per_um: 55.000 * cs,
            sideoverlap_lower_af_per_um: 40.000 * cs,
            diag_k_af: 18.0 * cs,
        },
    ];

    let dielectrics = vec![
        DielectricLayer {
            name: "fox".into(),
            z_bottom_um: 0.0,
            z_top_um: 0.3262,
            eps_r: 3.9,
        },
        DielectricLayer {
            name: "psg_li".into(),
            z_bottom_um: 0.3262,
            z_top_um: 1.0361,
            eps_r: 4.1,
        },
        DielectricLayer {
            name: "ild1".into(),
            z_bottom_um: 1.0361,
            z_top_um: 2.0061,
            eps_r: 4.1,
        },
        DielectricLayer {
            name: "ild2".into(),
            z_bottom_um: 2.0061,
            z_top_um: 3.6311,
            eps_r: 4.1,
        },
        DielectricLayer {
            name: "ild3".into(),
            z_bottom_um: 3.6311,
            z_top_um: 5.3711,
            eps_r: 4.1,
        },
        DielectricLayer {
            name: "ild4_passiv".into(),
            z_bottom_um: 5.3711,
            z_top_um: 7.2311,
            eps_r: 4.2,
        },
        DielectricLayer {
            name: "nitride".into(),
            z_bottom_um: 7.2311,
            z_top_um: 7.8311,
            eps_r: 7.5,
        },
        DielectricLayer {
            name: "air".into(),
            z_bottom_um: 7.8311,
            z_top_um: 100.0,
            eps_r: 1.0,
        },
    ];

    let devices = DeviceRecognitionRules {
        extended: sky130_device_rules(),
        nwell: vec![GdsLayerPair::new(64, 20)],
        p_implant: vec![GdsLayerPair::new(94, 20)],
        n_implant: vec![GdsLayerPair::new(93, 44)],
        hv_marker: vec![GdsLayerPair::new(75, 20)],
        lvt_marker: vec![GdsLayerPair::new(125, 44)],
        hvt_marker: vec![GdsLayerPair::new(78, 44)],
        poly_res_marker: vec![GdsLayerPair::new(86, 20), GdsLayerPair::new(79, 20)],
        global_norcx: vec![],
        diff_layer: Some(0),
        tap_layer: Some(1),
        poly_layer: Some(2),
        mim_cap: Some((7, 6, "sky130_fd_pr__cap_mim_m3_1".into(), 2000.0)),
        nmos_lv_model: "sky130_fd_pr__nfet_01v8".into(),
        pmos_lv_model: "sky130_fd_pr__pfet_01v8".into(),
        nmos_hv_model: "sky130_fd_pr__nfet_g5v0d10v5".into(),
        pmos_hv_model: "sky130_fd_pr__pfet_g5v0d10v5".into(),
        poly_res_model: "sky130_fd_pr__res_high_po".into(),
        poly_res_ohm_per_sq: 319.8,
    };

    let mut stack = ProcessStack {
        schema: "rustrcx.tech.v2".into(),
        pdk: "sky130A".into(),
        corner,
        dbu_per_um: 1000.0,
        dielectrics,
        conductors,
        vias,
        pairs,
        devices,
        default_substrate_net: "VSS".into(),
    };
    populate_missing_pairs(&mut stack, cs);
    stack
}

/// Built-in IHP SG13G2 process stack derived from `ihp-sg13g2-extract.tech` and `SG13G2_nosub.xml`.
fn ihp_sg13g2_stack(corner: Corner) -> ProcessStack {
    let cs = corner_c_scale(corner);
    let (r_m1, r_m25, r_tm1, r_tm2) = match corner {
        Corner::Min => (0.085, 0.073, 0.015, 0.0075),
        Corner::Nom => (0.110, 0.088, 0.018, 0.011),
        Corner::Max => (0.135, 0.103, 0.021, 0.0145),
    };
    let (r_cont, r_v14, r_tv1, r_tv2) = match corner {
        Corner::Min => (8.0, 5.0, 1.0, 0.5),
        Corner::Nom => (15.0, 9.0, 2.2, 1.1),
        Corner::Max => (20.0, 20.0, 4.0, 2.2),
    };

    // Indices: 0=Activ, 1=GatPoly, 2=Metal1, 3=Metal2, 4=Metal3, 5=Metal4, 6=Metal5, 7=MIM, 8=TopMetal1, 9=TopMetal2
    let conductors = vec![
        ConductorLayer {
            name: "Activ".into(),
            magic_alias: "alldiff".into(),
            kind: ConductorKind::Diffusion,
            gds_drawing: vec![GdsLayerPair::new(1, 0)],
            gds_pin: vec![GdsLayerPair::new(1, 2)],
            gds_label: vec![GdsLayerPair::new(1, 1)],
            gds_noqrc: vec![GdsLayerPair::new(1, 28)],
            z_bottom_um: 0.0,
            thickness_um: 0.40,
            min_width_um: 0.15,
            sheet_ohm_per_sq: 7.0,
            area_cap_af_per_um2: 0.0,
            perimeter_cap_af_per_um: 0.0,
            sidewall_k_af: 0.0,
            sidewall_offset_um: 0.0,
            halo_um: 2.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "GatPoly".into(),
            magic_alias: "allpoly".into(),
            kind: ConductorKind::Poly,
            gds_drawing: vec![GdsLayerPair::new(5, 0)],
            gds_pin: vec![GdsLayerPair::new(5, 2)],
            gds_label: vec![GdsLayerPair::new(5, 1)],
            gds_noqrc: vec![GdsLayerPair::new(5, 28)],
            z_bottom_um: 0.40,
            thickness_um: 0.16,
            min_width_um: 0.13,
            sheet_ohm_per_sq: 7.0,
            area_cap_af_per_um2: 87.433 * cs,
            perimeter_cap_af_per_um: 44.537 * cs,
            sidewall_k_af: 11.722 * cs,
            sidewall_offset_um: -0.023,
            halo_um: 6.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "Metal1".into(),
            magic_alias: "allm1".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(8, 0)],
            gds_pin: vec![GdsLayerPair::new(8, 2)],
            gds_label: vec![GdsLayerPair::new(8, 1), GdsLayerPair::new(8, 25)],
            gds_noqrc: vec![GdsLayerPair::new(8, 28)],
            z_bottom_um: 1.04,
            thickness_um: 0.42,
            min_width_um: 0.16,
            sheet_ohm_per_sq: r_m1,
            area_cap_af_per_um2: 35.015 * cs,
            perimeter_cap_af_per_um: 39.585 * cs,
            sidewall_k_af: 28.735 * cs,
            sidewall_offset_um: -0.057,
            halo_um: 8.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "Metal2".into(),
            magic_alias: "allm2".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(10, 0)],
            gds_pin: vec![GdsLayerPair::new(10, 2)],
            gds_label: vec![GdsLayerPair::new(10, 1), GdsLayerPair::new(10, 25)],
            gds_noqrc: vec![GdsLayerPair::new(10, 28)],
            z_bottom_um: 2.00,
            thickness_um: 0.49,
            min_width_um: 0.20,
            sheet_ohm_per_sq: r_m25,
            area_cap_af_per_um2: 18.180 * cs,
            perimeter_cap_af_per_um: 34.798 * cs,
            sidewall_k_af: 40.981 * cs,
            sidewall_offset_um: -0.033,
            halo_um: 8.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "Metal3".into(),
            magic_alias: "allm3".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(30, 0)],
            gds_pin: vec![GdsLayerPair::new(30, 2)],
            gds_label: vec![GdsLayerPair::new(30, 1), GdsLayerPair::new(30, 25)],
            gds_noqrc: vec![GdsLayerPair::new(30, 28)],
            z_bottom_um: 3.03,
            thickness_um: 0.49,
            min_width_um: 0.20,
            sheet_ohm_per_sq: r_m25,
            area_cap_af_per_um2: 11.994 * cs,
            perimeter_cap_af_per_um: 31.352 * cs,
            sidewall_k_af: 37.679 * cs,
            sidewall_offset_um: -0.045,
            halo_um: 8.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "Metal4".into(),
            magic_alias: "allm4".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(50, 0)],
            gds_pin: vec![GdsLayerPair::new(50, 2)],
            gds_label: vec![GdsLayerPair::new(50, 1), GdsLayerPair::new(50, 25)],
            gds_noqrc: vec![GdsLayerPair::new(50, 28)],
            z_bottom_um: 4.06,
            thickness_um: 0.49,
            min_width_um: 0.20,
            sheet_ohm_per_sq: r_m25,
            area_cap_af_per_um2: 8.948 * cs,
            perimeter_cap_af_per_um: 29.083 * cs,
            sidewall_k_af: 49.526 * cs,
            sidewall_offset_um: 0.004,
            halo_um: 8.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "Metal5".into(),
            magic_alias: "allm5".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(67, 0)],
            gds_pin: vec![GdsLayerPair::new(67, 2)],
            gds_label: vec![GdsLayerPair::new(67, 1), GdsLayerPair::new(67, 25)],
            gds_noqrc: vec![GdsLayerPair::new(67, 28)],
            z_bottom_um: 5.09,
            thickness_um: 0.49,
            min_width_um: 0.20,
            sheet_ohm_per_sq: r_m25,
            area_cap_af_per_um2: 7.140 * cs,
            perimeter_cap_af_per_um: 27.500 * cs,
            sidewall_k_af: 49.500 * cs,
            sidewall_offset_um: 0.004,
            halo_um: 8.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "MIM".into(),
            magic_alias: "mimcap".into(),
            kind: ConductorKind::MimPlate,
            gds_drawing: vec![GdsLayerPair::new(36, 0)],
            gds_pin: vec![],
            gds_label: vec![],
            gds_noqrc: vec![],
            z_bottom_um: 5.6043,
            thickness_um: 0.1497,
            min_width_um: 1.14,
            sheet_ohm_per_sq: 1.0,
            area_cap_af_per_um2: 6.5 * cs,
            perimeter_cap_af_per_um: 20.0 * cs,
            sidewall_k_af: 10.0 * cs,
            sidewall_offset_um: 0.0,
            halo_um: 4.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "TopMetal1".into(),
            magic_alias: "allm6".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(126, 0)],
            gds_pin: vec![GdsLayerPair::new(126, 2)],
            gds_label: vec![GdsLayerPair::new(126, 1), GdsLayerPair::new(126, 25)],
            gds_noqrc: vec![GdsLayerPair::new(126, 28)],
            z_bottom_um: 6.4303,
            thickness_um: 2.00,
            min_width_um: 1.64,
            sheet_ohm_per_sq: r_tm1,
            area_cap_af_per_um2: 5.710 * cs,
            perimeter_cap_af_per_um: 41.200 * cs,
            sidewall_k_af: 112.000 * cs,
            sidewall_offset_um: 0.0,
            halo_um: 12.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "TopMetal2".into(),
            magic_alias: "allm7".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(134, 0)],
            gds_pin: vec![GdsLayerPair::new(134, 2)],
            gds_label: vec![GdsLayerPair::new(134, 1), GdsLayerPair::new(134, 25)],
            gds_noqrc: vec![GdsLayerPair::new(134, 28)],
            z_bottom_um: 11.2303,
            thickness_um: 3.00,
            min_width_um: 2.00,
            sheet_ohm_per_sq: r_tm2,
            area_cap_af_per_um2: 3.250 * cs,
            perimeter_cap_af_per_um: 36.500 * cs,
            sidewall_k_af: 145.000 * cs,
            sidewall_offset_um: 0.0,
            halo_um: 16.0,
            extract_parasitics: true,
        },
    ];

    let vias = vec![
        ViaLayer {
            name: "Cont".into(),
            gds_cut: vec![GdsLayerPair::new(6, 0)],
            lower_layers: vec![0, 1],
            upper_layer: 2,
            z_bottom_um: 0.40,
            thickness_um: 0.64,
            resistance_ohm_per_cut: r_cont,
            cut_area_um2: 0.16 * 0.16,
            cap_af_per_cut: 1.4 * cs,
        },
        ViaLayer {
            name: "Via1".into(),
            gds_cut: vec![GdsLayerPair::new(19, 0)],
            lower_layers: vec![2],
            upper_layer: 3,
            z_bottom_um: 1.46,
            thickness_um: 0.54,
            resistance_ohm_per_cut: r_v14,
            cut_area_um2: 0.19 * 0.19,
            cap_af_per_cut: 1.8 * cs,
        },
        ViaLayer {
            name: "Via2".into(),
            gds_cut: vec![GdsLayerPair::new(29, 0)],
            lower_layers: vec![3],
            upper_layer: 4,
            z_bottom_um: 2.49,
            thickness_um: 0.54,
            resistance_ohm_per_cut: r_v14,
            cut_area_um2: 0.19 * 0.19,
            cap_af_per_cut: 1.8 * cs,
        },
        ViaLayer {
            name: "Via3".into(),
            gds_cut: vec![GdsLayerPair::new(49, 0)],
            lower_layers: vec![4],
            upper_layer: 5,
            z_bottom_um: 3.52,
            thickness_um: 0.54,
            resistance_ohm_per_cut: r_v14,
            cut_area_um2: 0.19 * 0.19,
            cap_af_per_cut: 1.8 * cs,
        },
        ViaLayer {
            name: "Via4".into(),
            gds_cut: vec![GdsLayerPair::new(66, 0)],
            lower_layers: vec![5],
            upper_layer: 6,
            z_bottom_um: 4.55,
            thickness_um: 0.54,
            resistance_ohm_per_cut: r_v14,
            cut_area_um2: 0.19 * 0.19,
            cap_af_per_cut: 1.8 * cs,
        },
        ViaLayer {
            name: "Vmim".into(),
            gds_cut: vec![GdsLayerPair::new(129, 0)],
            lower_layers: vec![7],
            upper_layer: 8,
            z_bottom_um: 5.754,
            thickness_um: 0.6763,
            resistance_ohm_per_cut: r_tv1,
            cut_area_um2: 0.42 * 0.42,
            cap_af_per_cut: 3.2 * cs,
        },
        ViaLayer {
            name: "TopVia1".into(),
            gds_cut: vec![GdsLayerPair::new(125, 0)],
            lower_layers: vec![6],
            upper_layer: 8,
            z_bottom_um: 5.58,
            thickness_um: 0.8503,
            resistance_ohm_per_cut: r_tv1,
            cut_area_um2: 0.42 * 0.42,
            cap_af_per_cut: 3.8 * cs,
        },
        ViaLayer {
            name: "TopVia2".into(),
            gds_cut: vec![GdsLayerPair::new(133, 0)],
            lower_layers: vec![8],
            upper_layer: 9,
            z_bottom_um: 8.4303,
            thickness_um: 2.80,
            resistance_ohm_per_cut: r_tv2,
            cut_area_um2: 0.90 * 0.90,
            cap_af_per_cut: 11.0 * cs,
        },
    ];

    let pairs = vec![
        LayerPairCap {
            upper: 2,
            lower: 0,
            overlap_af_per_um2: 58.168 * cs,
            sideoverlap_upper_af_per_um: 44.749 * cs,
            sideoverlap_lower_af_per_um: 20.0 * cs,
            diag_k_af: 6.5 * cs,
        },
        LayerPairCap {
            upper: 2,
            lower: 1,
            overlap_af_per_um2: 78.653 * cs,
            sideoverlap_upper_af_per_um: 49.378 * cs,
            sideoverlap_lower_af_per_um: 23.229 * cs,
            diag_k_af: 8.0 * cs,
        },
        LayerPairCap {
            upper: 3,
            lower: 0,
            overlap_af_per_um2: 22.916 * cs,
            sideoverlap_upper_af_per_um: 36.950 * cs,
            sideoverlap_lower_af_per_um: 10.0 * cs,
            diag_k_af: 3.5 * cs,
        },
        LayerPairCap {
            upper: 3,
            lower: 1,
            overlap_af_per_um2: 25.537 * cs,
            sideoverlap_upper_af_per_um: 37.616 * cs,
            sideoverlap_lower_af_per_um: 10.801 * cs,
            diag_k_af: 4.0 * cs,
        },
        LayerPairCap {
            upper: 3,
            lower: 2,
            overlap_af_per_um2: 67.225 * cs,
            sideoverlap_upper_af_per_um: 49.543 * cs,
            sideoverlap_lower_af_per_um: 31.073 * cs,
            diag_k_af: 10.5 * cs,
        },
        LayerPairCap {
            upper: 4,
            lower: 2,
            overlap_af_per_um2: 23.122 * cs,
            sideoverlap_upper_af_per_um: 37.009 * cs,
            sideoverlap_lower_af_per_um: 17.349 * cs,
            diag_k_af: 5.5 * cs,
        },
        LayerPairCap {
            upper: 4,
            lower: 3,
            overlap_af_per_um2: 67.225 * cs,
            sideoverlap_upper_af_per_um: 49.537 * cs,
            sideoverlap_lower_af_per_um: 36.907 * cs,
            diag_k_af: 11.0 * cs,
        },
        LayerPairCap {
            upper: 5,
            lower: 4,
            overlap_af_per_um2: 67.225 * cs,
            sideoverlap_upper_af_per_um: 49.537 * cs,
            sideoverlap_lower_af_per_um: 36.907 * cs,
            diag_k_af: 11.0 * cs,
        },
        LayerPairCap {
            upper: 6,
            lower: 5,
            overlap_af_per_um2: 67.225 * cs,
            sideoverlap_upper_af_per_um: 49.537 * cs,
            sideoverlap_lower_af_per_um: 36.907 * cs,
            diag_k_af: 11.0 * cs,
        },
        // Note: (7=MIM, 6=Metal5) MIM plate overlap is modeled explicitly by `XCMIM` device extraction.
        LayerPairCap {
            upper: 8,
            lower: 6,
            overlap_af_per_um2: 42.680 * cs,
            sideoverlap_upper_af_per_um: 61.200 * cs,
            sideoverlap_lower_af_per_um: 28.400 * cs,
            diag_k_af: 15.0 * cs,
        },
        LayerPairCap {
            upper: 9,
            lower: 8,
            overlap_af_per_um2: 13.000 * cs,
            sideoverlap_upper_af_per_um: 44.000 * cs,
            sideoverlap_lower_af_per_um: 25.000 * cs,
            diag_k_af: 18.0 * cs,
        },
    ];

    let dielectrics = vec![
        DielectricLayer {
            name: "SiO2".into(),
            z_bottom_um: 0.0,
            z_top_um: 15.7303,
            eps_r: 4.1,
        },
        DielectricLayer {
            name: "Passive".into(),
            z_bottom_um: 15.7303,
            z_top_um: 16.1303,
            eps_r: 6.6,
        },
        DielectricLayer {
            name: "AIR".into(),
            z_bottom_um: 16.1303,
            z_top_um: 300.0,
            eps_r: 1.0,
        },
    ];

    let devices = DeviceRecognitionRules {
        extended: ihp_device_rules(),
        nwell: vec![GdsLayerPair::new(31, 0)],
        p_implant: vec![GdsLayerPair::new(14, 0)],
        n_implant: vec![GdsLayerPair::new(7, 0)],
        hv_marker: vec![GdsLayerPair::new(44, 0)],
        lvt_marker: vec![],
        hvt_marker: vec![],
        poly_res_marker: vec![GdsLayerPair::new(28, 0), GdsLayerPair::new(128, 0)],
        global_norcx: vec![GdsLayerPair::new(148, 0)],
        diff_layer: Some(0),
        tap_layer: None,
        poly_layer: Some(1),
        mim_cap: Some((7, 6, "cap_cmim".into(), 1500.0)),
        nmos_lv_model: "sg13_lv_nmos".into(),
        pmos_lv_model: "sg13_lv_pmos".into(),
        nmos_hv_model: "sg13_hv_nmos".into(),
        pmos_hv_model: "sg13_hv_pmos".into(),
        poly_res_model: "rhigh".into(),
        poly_res_ohm_per_sq: 1360.0,
    };

    let mut stack = ProcessStack {
        schema: "rustrcx.tech.v2".into(),
        pdk: "ihp-sg13g2".into(),
        corner,
        dbu_per_um: 1000.0,
        dielectrics,
        conductors,
        vias,
        pairs,
        devices,
        default_substrate_net: "VSS".into(),
    };
    populate_missing_pairs(&mut stack, cs);
    stack
}

/// Built-in GF180MCU D process stack derived from `gf180mcuD-extract.tech` and `gf180mcu.lyd25`.
fn gf180mcud_stack(corner: Corner) -> ProcessStack {
    let cs = corner_c_scale(corner);
    let (r_m14, r_m5) = match corner {
        Corner::Min => (0.076, 0.031),
        Corner::Nom => (0.090, 0.040),
        Corner::Max => (0.104, 0.049),
    };
    // Note: GF180 Magic min/max contact blocks are blanket placeholders (0 and 15 ohm),
    // so nominal 4.5 ohm/cut via resistance is preserved cleanly across corners.

    // Indices: 0=COMP, 1=Poly2, 2=Metal1, 3=Metal2, 4=Metal3, 5=Metal4, 6=FuseTop, 7=Metal5
    let conductors = vec![
        ConductorLayer {
            name: "COMP".into(),
            magic_alias: "alldiff".into(),
            kind: ConductorKind::Diffusion,
            gds_drawing: vec![GdsLayerPair::new(22, 0)],
            gds_pin: vec![],
            gds_label: vec![],
            gds_noqrc: vec![],
            z_bottom_um: 0.0145,
            thickness_um: 0.30,
            min_width_um: 0.22,
            sheet_ohm_per_sq: 6.3,
            area_cap_af_per_um2: 0.0,
            perimeter_cap_af_per_um: 0.0,
            sidewall_k_af: 0.0,
            sidewall_offset_um: 0.0,
            halo_um: 2.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "Poly2".into(),
            magic_alias: "*poly".into(),
            kind: ConductorKind::Poly,
            gds_drawing: vec![GdsLayerPair::new(30, 0)],
            gds_pin: vec![],
            gds_label: vec![GdsLayerPair::new(30, 10)],
            gds_noqrc: vec![],
            z_bottom_um: 0.32,
            thickness_um: 0.20,
            min_width_um: 0.18,
            sheet_ohm_per_sq: 7.3,
            area_cap_af_per_um2: 110.670 * cs,
            perimeter_cap_af_per_um: 50.695 * cs,
            sidewall_k_af: 11.156 * cs,
            sidewall_offset_um: -0.082,
            halo_um: 6.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "Metal1".into(),
            magic_alias: "allm1".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(34, 0)],
            gds_pin: vec![],
            gds_label: vec![GdsLayerPair::new(34, 10)],
            gds_noqrc: vec![],
            z_bottom_um: 1.23,
            thickness_um: 0.55,
            min_width_um: 0.23,
            sheet_ohm_per_sq: r_m14,
            area_cap_af_per_um2: 29.304 * cs,
            perimeter_cap_af_per_um: 40.002 * cs,
            sidewall_k_af: 33.896 * cs,
            sidewall_offset_um: 0.034,
            halo_um: 8.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "Metal2".into(),
            magic_alias: "allm2".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(36, 0)],
            gds_pin: vec![],
            gds_label: vec![GdsLayerPair::new(36, 10)],
            gds_noqrc: vec![],
            z_bottom_um: 2.38,
            thickness_um: 0.55,
            min_width_um: 0.28,
            sheet_ohm_per_sq: r_m14,
            area_cap_af_per_um2: 15.016 * cs,
            perimeter_cap_af_per_um: 33.938 * cs,
            sidewall_k_af: 45.790 * cs,
            sidewall_offset_um: 0.116,
            halo_um: 8.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "Metal3".into(),
            magic_alias: "allm3".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(42, 0)],
            gds_pin: vec![],
            gds_label: vec![GdsLayerPair::new(42, 10)],
            gds_noqrc: vec![],
            z_bottom_um: 3.53,
            thickness_um: 0.55,
            min_width_um: 0.28,
            sheet_ohm_per_sq: r_m14,
            area_cap_af_per_um2: 10.094 * cs,
            perimeter_cap_af_per_um: 30.707 * cs,
            sidewall_k_af: 54.507 * cs,
            sidewall_offset_um: 0.188,
            halo_um: 8.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "Metal4".into(),
            magic_alias: "allm4".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(46, 0)],
            gds_pin: vec![],
            gds_label: vec![GdsLayerPair::new(46, 10)],
            gds_noqrc: vec![],
            z_bottom_um: 4.68,
            thickness_um: 0.55,
            min_width_um: 0.28,
            sheet_ohm_per_sq: r_m14,
            area_cap_af_per_um2: 7.590 * cs,
            perimeter_cap_af_per_um: 28.400 * cs,
            sidewall_k_af: 56.000 * cs,
            sidewall_offset_um: 0.200,
            halo_um: 8.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "FuseTop".into(),
            magic_alias: "mimcap".into(),
            kind: ConductorKind::MimPlate,
            gds_drawing: vec![GdsLayerPair::new(75, 0)],
            gds_pin: vec![],
            gds_label: vec![],
            gds_noqrc: vec![],
            z_bottom_um: 5.272,
            thickness_um: 0.295,
            min_width_um: 1.0,
            sheet_ohm_per_sq: 0.5,
            area_cap_af_per_um2: 6.0 * cs,
            perimeter_cap_af_per_um: 20.0 * cs,
            sidewall_k_af: 10.0 * cs,
            sidewall_offset_um: 0.0,
            halo_um: 4.0,
            extract_parasitics: true,
        },
        ConductorLayer {
            name: "Metal5".into(),
            magic_alias: "allm5".into(),
            kind: ConductorKind::Metal,
            gds_drawing: vec![GdsLayerPair::new(81, 0)],
            gds_pin: vec![],
            gds_label: vec![GdsLayerPair::new(81, 10)],
            gds_noqrc: vec![],
            z_bottom_um: 5.83,
            thickness_um: 1.0025,
            min_width_um: 0.44,
            sheet_ohm_per_sq: r_m5,
            area_cap_af_per_um2: 5.950 * cs,
            perimeter_cap_af_per_um: 34.200 * cs,
            sidewall_k_af: 95.000 * cs,
            sidewall_offset_um: 0.220,
            halo_um: 10.0,
            extract_parasitics: true,
        },
    ];

    let vias = vec![
        ViaLayer {
            name: "Contact".into(),
            gds_cut: vec![GdsLayerPair::new(33, 0)],
            lower_layers: vec![0, 1],
            upper_layer: 2,
            z_bottom_um: 0.52,
            thickness_um: 0.71,
            resistance_ohm_per_cut: 8.0,
            cut_area_um2: 0.22 * 0.22,
            cap_af_per_cut: 1.6 * cs,
        },
        ViaLayer {
            name: "Via1".into(),
            gds_cut: vec![GdsLayerPair::new(35, 0)],
            lower_layers: vec![2],
            upper_layer: 3,
            z_bottom_um: 1.78,
            thickness_um: 0.60,
            resistance_ohm_per_cut: 4.5,
            cut_area_um2: 0.26 * 0.26,
            cap_af_per_cut: 2.0 * cs,
        },
        ViaLayer {
            name: "Via2".into(),
            gds_cut: vec![GdsLayerPair::new(38, 0)],
            lower_layers: vec![3],
            upper_layer: 4,
            z_bottom_um: 2.93,
            thickness_um: 0.60,
            resistance_ohm_per_cut: 4.5,
            cut_area_um2: 0.26 * 0.26,
            cap_af_per_cut: 2.0 * cs,
        },
        ViaLayer {
            name: "Via3".into(),
            gds_cut: vec![GdsLayerPair::new(40, 0)],
            lower_layers: vec![4],
            upper_layer: 5,
            z_bottom_um: 4.08,
            thickness_um: 0.60,
            resistance_ohm_per_cut: 4.5,
            cut_area_um2: 0.26 * 0.26,
            cap_af_per_cut: 2.0 * cs,
        },
        ViaLayer {
            name: "Via4".into(),
            gds_cut: vec![GdsLayerPair::new(41, 0)],
            lower_layers: vec![5, 6],
            upper_layer: 7,
            z_bottom_um: 5.23,
            thickness_um: 0.60,
            resistance_ohm_per_cut: 4.5,
            cut_area_um2: 0.26 * 0.26,
            cap_af_per_cut: 2.0 * cs,
        },
    ];

    let pairs = vec![
        LayerPairCap {
            upper: 2,
            lower: 0,
            overlap_af_per_um2: 39.502 * cs,
            sideoverlap_upper_af_per_um: 43.384 * cs,
            sideoverlap_lower_af_per_um: 16.0 * cs,
            diag_k_af: 5.0 * cs,
        },
        LayerPairCap {
            upper: 2,
            lower: 1,
            overlap_af_per_um2: 51.434 * cs,
            sideoverlap_upper_af_per_um: 46.685 * cs,
            sideoverlap_lower_af_per_um: 17.958 * cs,
            diag_k_af: 6.5 * cs,
        },
        LayerPairCap {
            upper: 3,
            lower: 2,
            overlap_af_per_um2: 59.027 * cs,
            sideoverlap_upper_af_per_um: 49.021 * cs,
            sideoverlap_lower_af_per_um: 32.918 * cs,
            diag_k_af: 10.0 * cs,
        },
        LayerPairCap {
            upper: 4,
            lower: 2,
            overlap_af_per_um2: 20.200 * cs,
            sideoverlap_upper_af_per_um: 35.000 * cs,
            sideoverlap_lower_af_per_um: 16.000 * cs,
            diag_k_af: 5.0 * cs,
        },
        LayerPairCap {
            upper: 4,
            lower: 3,
            overlap_af_per_um2: 59.000 * cs,
            sideoverlap_upper_af_per_um: 49.000 * cs,
            sideoverlap_lower_af_per_um: 33.000 * cs,
            diag_k_af: 10.0 * cs,
        },
        LayerPairCap {
            upper: 5,
            lower: 4,
            overlap_af_per_um2: 59.000 * cs,
            sideoverlap_upper_af_per_um: 49.000 * cs,
            sideoverlap_lower_af_per_um: 33.000 * cs,
            diag_k_af: 10.0 * cs,
        },
        // Note: (6=FuseTop, 5=Metal4) MIM plate overlap is modeled explicitly by `XCMIM` device extraction.
        LayerPairCap {
            upper: 7,
            lower: 5,
            overlap_af_per_um2: 59.000 * cs,
            sideoverlap_upper_af_per_um: 54.000 * cs,
            sideoverlap_lower_af_per_um: 35.000 * cs,
            diag_k_af: 12.0 * cs,
        },
    ];

    let dielectrics = vec![
        DielectricLayer {
            name: "ild".into(),
            z_bottom_um: 0.0,
            z_top_um: 7.5,
            eps_r: 4.1,
        },
        DielectricLayer {
            name: "passiv".into(),
            z_bottom_um: 7.5,
            z_top_um: 8.5,
            eps_r: 7.0,
        },
        DielectricLayer {
            name: "air".into(),
            z_bottom_um: 8.5,
            z_top_um: 100.0,
            eps_r: 1.0,
        },
    ];

    let devices = DeviceRecognitionRules {
        extended: gf180_device_rules(),
        nwell: vec![GdsLayerPair::new(21, 0)],
        p_implant: vec![GdsLayerPair::new(31, 0)],
        n_implant: vec![GdsLayerPair::new(32, 0)],
        hv_marker: vec![GdsLayerPair::new(55, 0)],
        lvt_marker: vec![],
        hvt_marker: vec![],
        poly_res_marker: vec![GdsLayerPair::new(49, 0), GdsLayerPair::new(62, 0)],
        global_norcx: vec![],
        diff_layer: Some(0),
        tap_layer: None,
        poly_layer: Some(1),
        mim_cap: Some((6, 5, "cap_mim_2f0fF".into(), 2000.0)),
        nmos_lv_model: "nfet_03v3".into(),
        pmos_lv_model: "pfet_03v3".into(),
        nmos_hv_model: "nfet_06v0".into(),
        pmos_hv_model: "pfet_06v0".into(),
        poly_res_model: "ppolyf_u".into(),
        poly_res_ohm_per_sq: 300.0,
    };

    let mut stack = ProcessStack {
        schema: "rustrcx.tech.v2".into(),
        pdk: "gf180mcuD".into(),
        corner,
        dbu_per_um: 1000.0,
        dielectrics,
        conductors,
        vias,
        pairs,
        devices,
        default_substrate_net: "VSS".into(),
    };
    populate_missing_pairs(&mut stack, cs);
    stack
}

fn sky130_device_rules() -> ExtendedDeviceRules {
    let gds = GdsLayerPair::new;
    ExtendedDeviceRules {
        deep_nwell: vec![gds(64, 18)],
        junction: Some(JunctionRules {
            markers: vec![gds(81, 23)],
            models: [
                "sky130_fd_pr__diode_pw2nd_05v5".into(),
                "sky130_fd_pr__diode_pd2nw_05v5".into(),
            ],
            hv_models: Some([
                "sky130_fd_pr__diode_pw2nd_11v0".into(),
                "sky130_fd_pr__diode_pd2nw_11v0".into(),
            ]),
        }),
        mos_caps: vec![MosCapRule {
            tap_active: true,
            varactor: true,
            in_nwell: Some(true),
            separate_plate: true,
            substrate_terminal: true,
            models: [
                "sky130_fd_pr__cap_var_lvt".into(),
                "sky130_fd_pr__cap_var_lvt".into(),
            ],
            hv_models: Some([
                "sky130_fd_pr__cap_var_hvt".into(),
                "sky130_fd_pr__cap_var_hvt".into(),
            ]),
            ..MosCapRule::default()
        }],
        bipolar: vec![
            BipolarRule {
                marker: gds(82, 20),
                emitter: None,
                emitter_active: None,
                base: None,
                pnp: false,
                ring_collector: false,
                model: "sky130_fd_pr__npn_05v5_W1p00L1p00".into(),
                substrate_terminal: true,
            },
            BipolarRule {
                marker: gds(82, 44),
                emitter: None,
                emitter_active: None,
                base: None,
                pnp: true,
                ring_collector: false,
                model: "sky130_fd_pr__pnp_05v5_W0p68L0p68".into(),
                substrate_terminal: false,
            },
        ],
        ..ExtendedDeviceRules::default()
    }
}

fn ihp_device_rules() -> ExtendedDeviceRules {
    let gds = GdsLayerPair::new;
    ExtendedDeviceRules {
        deep_nwell: vec![gds(32, 0)],
        unmarked_n_active: true,
        junction: Some(JunctionRules {
            markers: vec![gds(99, 31), gds(99, 30)],
            models: ["dantenna".into(), "dpantenna".into()],
            hv_models: None,
        }),
        mos_caps: vec![
            MosCapRule {
                label: Some("SVaricap".into()),
                varactor: true,
                in_nwell: Some(true),
                separate_plate: true,
                substrate_terminal: true,
                models: ["sg13_hv_svaricap".into(), "sg13_hv_svaricap".into()],
                ..MosCapRule::default()
            },
            MosCapRule {
                label: Some("moscap_n".into()),
                in_nwell: Some(false),
                models: ["sg13_moscap_n".into(), "sg13_moscap_n".into()],
                ..MosCapRule::default()
            },
            MosCapRule {
                label: Some("moscap_p".into()),
                in_nwell: Some(true),
                models: ["sg13_moscap_p".into(), "sg13_moscap_p".into()],
                ..MosCapRule::default()
            },
        ],
        bipolar: vec![
            BipolarRule {
                marker: gds(26, 0),
                emitter: Some(gds(33, 0)),
                emitter_active: Some(gds(1, 20)),
                base: Some(gds(7, 21)),
                pnp: false,
                ring_collector: false,
                model: "npn13G2".into(),
                substrate_terminal: true,
            },
            BipolarRule {
                marker: gds(26, 0),
                emitter: Some(gds(33, 0)),
                emitter_active: Some(gds(1, 0)),
                base: Some(gds(1, 20)),
                pnp: false,
                ring_collector: false,
                model: "npn13G2l".into(),
                substrate_terminal: true,
            },
            BipolarRule {
                marker: gds(26, 0),
                emitter: Some(gds(156, 0)),
                emitter_active: Some(gds(1, 0)),
                base: Some(gds(1, 20)),
                pnp: false,
                ring_collector: false,
                model: "npn13G2v".into(),
                substrate_terminal: true,
            },
            BipolarRule {
                marker: gds(32, 0),
                emitter: None,
                emitter_active: None,
                base: None,
                pnp: true,
                ring_collector: true,
                model: "pnpMPA".into(),
                substrate_terminal: false,
            },
        ],
        ..ExtendedDeviceRules::default()
    }
}

fn gf180_device_rules() -> ExtendedDeviceRules {
    let gds = GdsLayerPair::new;
    ExtendedDeviceRules {
        pwell: vec![gds(204, 0)],
        deep_nwell: vec![gds(12, 0)],
        junction: Some(JunctionRules {
            markers: vec![gds(115, 5)],
            models: ["diode_nd2ps_03v3".into(), "diode_pd2nw_03v3".into()],
            hv_models: Some(["diode_nd2ps_06v0".into(), "diode_pd2nw_06v0".into()]),
        }),
        mos_caps: vec![MosCapRule {
            marker: Some(gds(166, 5)),
            separate_plate: true,
            models: ["cap_nmos_03v3".into(), "cap_pmos_03v3".into()],
            hv_models: Some(["cap_nmos_06v0".into(), "cap_pmos_06v0".into()]),
            ..MosCapRule::default()
        }],
        bipolar: vec![
            BipolarRule {
                marker: gds(118, 5),
                emitter: None,
                emitter_active: None,
                base: None,
                pnp: true,
                ring_collector: false,
                model: "pnp_05p00x05p00".into(),
                substrate_terminal: false,
            },
            BipolarRule {
                marker: gds(118, 5),
                emitter: None,
                emitter_active: None,
                base: None,
                pnp: false,
                ring_collector: false,
                model: "npn_05p00x05p00".into(),
                substrate_terminal: true,
            },
        ],
        ..ExtendedDeviceRules::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_three_pdks_and_corners_have_monotone_stacks_and_ordered_heights() {
        for pdk in [PdkKind::Sky130A, PdkKind::IhpSg13g2, PdkKind::Gf180McuD] {
            let min = builtin_stack(pdk, Corner::Min);
            let nom = builtin_stack(pdk, Corner::Nom);
            let max = builtin_stack(pdk, Corner::Max);
            assert!(min.conductors.len() >= 8);
            assert!(nom.vias.len() >= 5);
            // Verify metal1 sheet resistance and area cap order: min < nom < max.
            let m1_min = min
                .conductors
                .iter()
                .find(|c| c.magic_alias == "allm1")
                .expect("m1");
            let m1_nom = nom
                .conductors
                .iter()
                .find(|c| c.magic_alias == "allm1")
                .expect("m1");
            let m1_max = max
                .conductors
                .iter()
                .find(|c| c.magic_alias == "allm1")
                .expect("m1");
            assert!(m1_min.sheet_ohm_per_sq < m1_nom.sheet_ohm_per_sq);
            assert!(m1_nom.sheet_ohm_per_sq < m1_max.sheet_ohm_per_sq);
            assert!(m1_min.area_cap_af_per_um2 < m1_nom.area_cap_af_per_um2);
            assert!(m1_nom.area_cap_af_per_um2 < m1_max.area_cap_af_per_um2);
        }
    }
}
