use rustrcx_core::geom::Rect;
use rustrcx_formats::spice::{ExtractionMode, SpiceDevice};
use rustrcx_gds::{
    BulkCheckKind, GdsCell, GdsError, GdsLabel, GdsLibrary, GdsRef, HierarchicalConfig,
    extract_flattened_layout, extract_gds_hierarchical,
};
use rustrcx_profile::{Corner, GdsLayerPair, PdkKind, builtin_stack};

fn cell(name: &str) -> GdsCell {
    GdsCell {
        name: name.into(),
        ..GdsCell::default()
    }
}

fn draw(cell: &mut GdsCell, layer: i16, datatype: i16, r: [i64; 4]) {
    cell.shapes
        .entry(GdsLayerPair::new(layer, datatype))
        .or_default()
        .push(Rect::new(r[0], r[1], r[2], r[3]));
}

fn label(cell: &mut GdsCell, layer: i16, datatype: i16, at: [i64; 2], text: &str) {
    cell.labels.push(GdsLabel {
        layer: GdsLayerPair::new(layer, datatype),
        at,
        text: text.into(),
        is_top: true,
    });
}

fn place(name: &str, origin: [i64; 2]) -> GdsRef {
    GdsRef {
        cell_name: name.into(),
        origin,
        angle_deg: 0.0,
        reflect_x: false,
        array: None,
    }
}

fn library(cells: Vec<GdsCell>) -> GdsLibrary {
    GdsLibrary {
        dbu_per_um: 1000.0,
        cells: cells.into_iter().map(|c| (c.name.clone(), c)).collect(),
    }
}

fn transistor(name: &str) -> GdsCell {
    let mut c = cell(name);
    draw(&mut c, 1, 0, [100, 100, 900, 320]);
    draw(&mut c, 5, 0, [470, 50, 570, 420]);
    for (x, y, name) in [(180, 190, "L"), (830, 190, "R"), (520, 380, "G")] {
        draw(&mut c, 8, 0, [x - 60, y - 50, x + 60, y + 50]);
        draw(&mut c, 6, 0, [x - 30, y - 30, x + 30, y + 30]);
        label(&mut c, 8, 25, [x, y], name);
    }
    c
}

#[test]
fn stitches_unlabeled_metal_and_reuses_array_master() {
    let mut top = cell("top");
    let mut p = place("unit", [0, 0]);
    p.array = Some((2, 1, [1400, 0], [0, 0]));
    top.refs.push(p);
    draw(&mut top, 8, 0, [850, 180, 1540, 200]);
    label(&mut top, 8, 25, [1100, 190], "JUNCTION");
    let stack = builtin_stack(PdkKind::IhpSg13g2, Corner::Nom);
    let config = HierarchicalConfig::default();
    let lib = library(vec![top.clone(), transistor("unit")]);
    let result = extract_gds_hierarchical(&lib, &stack, &config).unwrap();
    let plain = extract_flattened_layout(
        &lib.flatten(Some("top"), &[]).unwrap(),
        &stack,
        &config.extraction,
    );
    assert_eq!(result.flattened_device_count(), 2);
    assert_eq!(result.flattened.devices, plain.devices);
    assert_eq!(result.flattened.layout.nets, plain.layout.nets);
    assert_eq!(result.stats.cached_channels, 2);
    assert_eq!(result.stats.templates, 2);
    let root = &result.templates.last().unwrap().subckt;
    assert_eq!(root.ports, ["JUNCTION"]);
    let child_calls: Vec<_> = root
        .devices
        .iter()
        .filter_map(|d| {
            if let SpiceDevice::Subckt { pins, cell, .. } = d {
                Some((pins, cell))
            } else {
                None
            }
        })
        .collect();
    assert_eq!(child_calls.len(), 2);
    assert_eq!(child_calls[0].1, child_calls[1].1);
    assert!(
        child_calls
            .iter()
            .all(|(pins, _)| pins.iter().any(|p| p == "JUNCTION"))
    );
    assert_eq!(result.flattened.devices.at_dbu(0), Some([520, 210]));
    assert_eq!(result.flattened.devices.at_dbu(1), Some([1920, 210]));

    // Strict ports take the expected order and spelling, also in the calls below the top.
    let names = |list: &[&str]| list.iter().map(|n| (*n).to_owned()).collect::<Vec<_>>();
    let mut strict = result.clone();
    strict.require_ports(Some(&names(&["junction"]))).unwrap();
    let root = &strict.templates.last().unwrap().subckt;
    assert_eq!(root.ports, ["junction"]);
    let pins: Vec<_> = root.devices.iter().flat_map(SpiceDevice::nodes).collect();
    assert_eq!(pins.iter().filter(|p| **p == "junction").count(), 2);
    assert!(!pins.contains(&"JUNCTION"));
    let missing = strict.require_ports(Some(&names(&["JUNCTION", "VDD"])));
    assert!(matches!(missing, Err(GdsError::Invalid(m)) if m.contains("port(s) [VDD]")));

    let mut bare = transistor("unit");
    bare.labels.clear();
    let mut portless = extract_gds_hierarchical(&library(vec![bare]), &stack, &config).unwrap();
    let refused = portless.require_ports(None);
    assert!(matches!(refused, Err(GdsError::Invalid(m)) if m.contains("zero labeled")));

    top.shapes.clear();
    top.labels.clear();
    let open =
        extract_gds_hierarchical(&library(vec![top, transistor("unit")]), &stack, &config).unwrap();
    assert_eq!(open.flattened_net_count(), result.flattened_net_count() + 1);
}

#[test]
fn promotes_a_gate_formed_between_parent_and_rotated_child() {
    let mut parent = cell("top");
    let mut child = cell("poly");
    draw(&mut child, 5, 0, [0, -50, 420, 50]);
    let mut r = place("poly", [510, 0]);
    r.angle_deg = 90.0;
    parent.refs.push(r);
    draw(&mut parent, 1, 0, [100, 100, 900, 320]);
    let lib = library(vec![parent, child]);
    let stack = builtin_stack(PdkKind::IhpSg13g2, Corner::Nom);
    let config = HierarchicalConfig::default();
    let result = extract_gds_hierarchical(&lib, &stack, &config).unwrap();
    assert_eq!(result.flattened_device_count(), 1);
    assert_eq!(result.stats.promoted_channels, 1);
    assert_eq!(result.flattened.devices.at_dbu(0), Some([510, 210]));
    let root = &result.templates.last().unwrap().subckt;
    assert!(matches!(
        root.devices.first(),
        Some(SpiceDevice::Mosfet { .. })
    ));
}

#[test]
fn plugs_child_ports_into_assembled_parasitics() {
    let mut top = cell("top");
    top.refs.push(place("unit", [0, 0]));
    draw(&mut top, 10, 0, [90, 150, 500, 300]);
    label(&mut top, 10, 25, [300, 225], "UPPER");
    let mut config = HierarchicalConfig::default();
    config.extraction.mode = ExtractionMode::CC;
    let result = extract_gds_hierarchical(
        &library(vec![top, transistor("unit")]),
        &builtin_stack(PdkKind::IhpSg13g2, Corner::Nom),
        &config,
    )
    .unwrap();
    let root = &result.templates.last().unwrap().subckt;
    assert!(
        root.capacitors
            .iter()
            .any(|c| c.node_a == "UPPER" || c.node_b == "UPPER")
    );
    assert!(
        root.devices
            .iter()
            .any(|d| matches!(d, SpiceDevice::Subckt { .. }))
    );
}

#[test]
fn rejects_cycles_missing_cells_and_oversized_arrays() {
    let stack = builtin_stack(PdkKind::IhpSg13g2, Corner::Nom);
    let config = HierarchicalConfig::default();
    let mut a = cell("a");
    a.refs.push(place("a", [0, 0]));
    assert!(matches!(
        extract_gds_hierarchical(&library(vec![a.clone()]), &stack, &config),
        Err(GdsError::HierarchyCycle(_))
    ));
    a.refs[0].cell_name = "b".into();
    assert!(matches!(
        extract_gds_hierarchical(&library(vec![a.clone()]), &stack, &config),
        Err(GdsError::CellNotFound(_))
    ));
    a.refs[0].array = Some((20_000, 20_000, [1, 0], [0, 1]));
    assert!(matches!(
        extract_gds_hierarchical(&library(vec![a, cell("b")]), &stack, &config),
        Err(GdsError::Budget(_))
    ));
}

#[test]
fn rejects_oversized_mask_work_before_connectivity() {
    let mut c = cell("dense");
    for _ in 0..10 {
        draw(&mut c, 8, 0, [0, 0, 100, 100]);
    }
    let mut config = HierarchicalConfig::default();
    config.limits.max_geometry_work = 25;
    let stack = builtin_stack(PdkKind::IhpSg13g2, Corner::Nom);
    assert!(
        matches!(extract_gds_hierarchical(&library(vec![c]), &stack, &config), Err(GdsError::Budget(message)) if message.contains("mask interaction"))
    );
}

#[test]
fn traces_bulk_and_detects_missing_taps_wrong_rail_and_well_short() {
    let stack = builtin_stack(PdkKind::IhpSg13g2, Corner::Nom);
    let config = HierarchicalConfig::default();
    let mut c = transistor("pmos");
    draw(&mut c, 31, 0, [0, 0, 1800, 700]);
    draw(&mut c, 14, 0, [90, 90, 910, 330]);
    let extract =
        |c: GdsCell| extract_gds_hierarchical(&library(vec![c]), &stack, &config).unwrap();
    let missing = extract(c.clone());
    let issues = &missing.flattened.devices.bulk_issues;
    assert_eq!(issues.len(), 1);
    assert_eq!(issues[0].kind, BulkCheckKind::FloatingWell);
    assert_eq!(issues[0].at_dbu, [520, 210]);
    assert!(issues[0].nwell);
    assert_ne!(
        missing.flattened.devices.devices[0].nodes().last().unwrap(),
        "VDD"
    );

    for (x, name) in [(1100, "VSS"), (1450, "VDD")] {
        draw(&mut c, 1, 0, [x, 240, x + 180, 420]);
        draw(&mut c, 6, 0, [x + 50, 290, x + 130, 370]);
        draw(&mut c, 8, 0, [x + 20, 260, x + 160, 400]);
        label(&mut c, 8, 25, [x + 90, 330], name);
        let result = extract(c.clone());
        let issues = &result.flattened.devices.bulk_issues;
        assert!(issues.iter().any(|i| i.kind == BulkCheckKind::WrongRail));
        if name == "VSS" {
            assert_eq!(
                result.flattened.devices.devices[0].nodes().last(),
                Some("VSS")
            );
            assert!(issues.iter().all(|i| i.kind != BulkCheckKind::WellShort));
        } else {
            assert!(
                issues
                    .iter()
                    .any(|i| i.kind == BulkCheckKind::WellShort && i.nets == ["VDD", "VSS"])
            );
        }
    }

    let mut nmos = transistor("nmos");
    draw(&mut nmos, 1, 0, [1100, 240, 1280, 420]);
    draw(&mut nmos, 14, 0, [1080, 220, 1300, 440]);
    draw(&mut nmos, 6, 0, [1150, 290, 1230, 370]);
    draw(&mut nmos, 8, 0, [1120, 260, 1260, 400]);
    label(&mut nmos, 8, 25, [1190, 330], "VDD");
    let result = extract(nmos);
    assert_eq!(
        result.flattened.devices.devices[0].nodes().last(),
        Some("VDD")
    );
    assert!(
        result
            .flattened
            .devices
            .bulk_issues
            .iter()
            .any(|i| i.kind == BulkCheckKind::WrongRail && !i.nwell)
    );
}

#[test]
fn recognizes_ihp_bipolar_varactor_and_antenna_junction_with_geometry() {
    let mut c = cell("analog");
    // HBT collector landing, separate base mask and emitter window.
    draw(&mut c, 26, 0, [0, 0, 900, 1200]);
    draw(&mut c, 7, 21, [50, 0, 300, 1200]);
    draw(&mut c, 1, 20, [100, 100, 170, 1000]);
    draw(&mut c, 33, 0, [100, 100, 170, 1000]);
    draw(&mut c, 1, 0, [600, 200, 850, 400]);
    for (x, y, pin) in [(135, 500, "E"), (250, 200, "B"), (750, 300, "C")] {
        draw(&mut c, 8, 0, [x - 60, y - 50, x + 60, y + 50]);
        draw(&mut c, 6, 0, [x - 25, y - 25, x + 25, y + 25]);
        label(&mut c, 8, 25, [x, y], pin);
    }
    // Label-selected accumulation capacitor with two gate banks.
    draw(&mut c, 31, 0, [9900, 0, 11200, 1000]);
    draw(&mut c, 1, 0, [10000, 200, 11000, 800]);
    draw(&mut c, 5, 0, [10200, 100, 10300, 900]);
    draw(&mut c, 5, 0, [10700, 100, 10800, 900]);
    label(&mut c, 63, 0, [10000, 300], "SVaricap");
    // N+ to substrate diode. Its junction contour is deliberately non-square.
    draw(&mut c, 99, 31, [19900, 0, 20700, 800]);
    draw(&mut c, 1, 0, [20000, 150, 20600, 550]);
    draw(&mut c, 6, 0, [20200, 270, 20300, 370]);
    draw(&mut c, 8, 0, [20150, 220, 20400, 420]);
    label(&mut c, 8, 25, [20250, 320], "ANTENNA");
    let result = extract_gds_hierarchical(
        &library(vec![c]),
        &builtin_stack(PdkKind::IhpSg13g2, Corner::Nom),
        &HierarchicalConfig::default(),
    )
    .unwrap();
    let dev = &result.flattened.devices;
    assert_eq!(
        (
            dev.mosfet_count,
            dev.bipolar_count,
            dev.varactor_count,
            dev.diode_count
        ),
        (0, 1, 1, 1)
    );
    assert!(dev.devices.iter().any(|d| matches!(d, SpiceDevice::Bipolar { model, collector, base, emitter, emitter_area_um2, emitter_count: 1, .. }
        if model == "npn13G2" && collector == "C" && base == "B" && emitter == "E" && (*emitter_area_um2 - 0.063).abs() < 1e-12)));
    assert!(dev.devices.iter().any(|d| matches!(d, SpiceDevice::MosCap { model, gate_2: Some(_), fingers: 1, .. } if model == "sg13_hv_svaricap")));
    assert!(dev.devices.iter().any(|d| matches!(d, SpiceDevice::Diode { model, cathode, area_um2, perimeter_um, .. }
        if model == "dantenna" && cathode == "ANTENNA" && (*area_um2 - 0.24).abs() < 1e-12 && (*perimeter_um - 2.0).abs() < 1e-12)));
}

#[test]
fn recognizes_sky130_and_gf180_marker_junctions() {
    for kind in [PdkKind::Sky130A, PdkKind::Gf180McuD] {
        let stack = builtin_stack(kind, Corner::Nom);
        let mut c = cell("junction");
        let pdk = &stack.devices;
        let active = stack.conductors[pdk.diff_layer.unwrap()].gds_drawing[0];
        let marker = pdk.extended.junction.as_ref().unwrap().markers[0];
        let implant = pdk.n_implant[0];
        for (pair, rect) in [
            (active, [100, 100, 700, 500]),
            (marker, [80, 80, 720, 520]),
            (implant, [80, 80, 720, 520]),
        ] {
            draw(&mut c, pair.layer, pair.datatype, rect);
        }
        let result =
            extract_gds_hierarchical(&library(vec![c]), &stack, &HierarchicalConfig::default())
                .unwrap();
        assert_eq!(result.flattened.devices.diode_count, 1);
        let model = &pdk.extended.junction.as_ref().unwrap().models[0];
        assert!(
            matches!(&result.flattened.devices.devices[0], SpiceDevice::Diode { model: found, .. } if found == model)
        );
    }
}

#[test]
fn recognizes_a_gf180_pnp_from_contacted_emitter_base_and_collector() {
    let stack = builtin_stack(PdkKind::Gf180McuD, Corner::Nom);
    let rules = &stack.devices;
    let diff = rules.diff_layer.unwrap();
    let active = stack.conductors[diff].gds_drawing[0];
    let via = stack
        .vias
        .iter()
        .find(|v| v.lower_layers.contains(&diff))
        .unwrap();
    let metal = &stack.conductors[via.upper_layer];
    let cut = via.gds_cut[0];
    let marker = rules
        .extended
        .bipolar
        .iter()
        .find(|r| r.pnp)
        .unwrap()
        .marker;
    let mut c = cell("pnp");
    for (pair, rect) in [
        (marker, [0, 0, 3000, 1000]),
        (rules.nwell[0], [0, 0, 2100, 1000]),
    ] {
        draw(&mut c, pair.layer, pair.datatype, rect);
    }
    for (x, p, pin) in [(500, true, "E"), (1400, false, "B"), (2500, true, "C")] {
        let implant = if p {
            rules.p_implant[0]
        } else {
            rules.n_implant[0]
        };
        let metal_shape = metal.gds_drawing[0];
        let metal_label = metal.gds_label[0];
        draw(
            &mut c,
            active.layer,
            active.datatype,
            [x - 190, 200, x + 190, 600],
        );
        draw(
            &mut c,
            implant.layer,
            implant.datatype,
            [x - 200, 190, x + 200, 610],
        );
        draw(&mut c, cut.layer, cut.datatype, [x - 50, 350, x + 50, 450]);
        draw(
            &mut c,
            metal_shape.layer,
            metal_shape.datatype,
            [x - 85, 315, x + 85, 485],
        );
        label(
            &mut c,
            metal_label.layer,
            metal_label.datatype,
            [x, 400],
            pin,
        );
    }
    let result =
        extract_gds_hierarchical(&library(vec![c]), &stack, &HierarchicalConfig::default())
            .unwrap();
    assert_eq!(result.flattened.devices.bipolar_count, 1);
    assert!(
        matches!(&result.flattened.devices.devices[0], SpiceDevice::Bipolar { model, collector, base, emitter, .. }
        if model.starts_with("pnp_") && collector == "C" && base == "B" && emitter == "E")
    );
}
