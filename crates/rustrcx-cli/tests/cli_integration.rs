use rustrcx_core::geom::Rect;
use rustrcx_gds::{GdsCell, GdsLabel, encode_gds_bytes};
use rustrcx_profile::GdsLayerPair;
use std::process::Command;

fn write_two_wire_gds(path: &std::path::Path) {
    let mut cell = GdsCell {
        name: "two_wires".into(),
        ..GdsCell::default()
    };
    // Two long parallel Metal1 strips (IHP SG13G2 Metal1 = 8/0, label = 8/1) so RC ladder exists.
    let m1 = GdsLayerPair::new(8, 0);
    let m1_lbl = GdsLayerPair::new(8, 1);
    cell.shapes
        .entry(m1)
        .or_default()
        .push(Rect::new(0, 0, 20_000, 200));
    cell.shapes
        .entry(m1)
        .or_default()
        .push(Rect::new(0, 400, 20_000, 600));
    cell.labels.push(GdsLabel {
        layer: m1_lbl,
        at: [100, 100],
        text: "NET_A".into(),
        is_top: true,
    });
    cell.labels.push(GdsLabel {
        layer: m1_lbl,
        at: [19_900, 100],
        text: "NET_A".into(),
        is_top: true,
    });
    cell.labels.push(GdsLabel {
        layer: m1_lbl,
        at: [100, 500],
        text: "NET_B".into(),
        is_top: true,
    });
    let bytes = encode_gds_bytes(1000.0, &[cell]);
    std::fs::write(path, bytes).expect("write test GDS");
}

#[test]
fn solve3d_rejects_unknown_engine_and_accepts_gpu_json() {
    let tmp = std::env::temp_dir().join(format!("rustrcx-cli-test-{}.gds", std::process::id()));
    write_two_wire_gds(&tmp);

    let bad = Command::new(env!("CARGO_BIN_EXE_rustrcx"))
        .args(["solve3d"])
        .arg(&tmp)
        .args(["--engine", "not-a-real-engine"])
        .output()
        .expect("run rustrcx solve3d");
    assert_eq!(bad.status.code(), Some(2));
    let stderr = String::from_utf8_lossy(&bad.stderr);
    assert!(
        stderr.contains("unsupported 3D engine"),
        "expected unsupported engine error, got: {stderr}"
    );

    #[cfg(target_os = "macos")]
    {
        let ok = Command::new(env!("CARGO_BIN_EXE_rustrcx"))
            .args(["solve3d"])
            .arg(&tmp)
            .args([
                "--engine",
                "3d-fd",
                "--device",
                "gpu",
                "--format",
                "json",
                "--threads",
                "0",
                "--fd-hmin",
                "0.2",
                "--fd-max-axis",
                "24",
                "--verbose",
            ])
            .output()
            .expect("run rustrcx solve3d gpu");
        assert_eq!(
            ok.status.code(),
            Some(0),
            "stderr: {}",
            String::from_utf8_lossy(&ok.stderr)
        );
        let json: serde_json::Value =
            serde_json::from_slice(&ok.stdout).expect("valid solve3d JSON");
        assert_eq!(json["engine"], "3d-fd");
        assert_eq!(json["device"]["selected"], "metal");
        assert!(
            String::from_utf8_lossy(&ok.stderr).contains("device=metal"),
            "expected verbose device summary on stderr"
        );
    }

    let _ = std::fs::remove_file(&tmp);
}

#[test]
fn extract_gds_admittance_failure_exits_with_code_1() {
    let tmp =
        std::env::temp_dir().join(format!("rustrcx-cli-admittance-{}.gds", std::process::id()));
    // Build a resistive serpentine-like multi-segment wire with two distinct taps so TICER alters Y(jw).
    let mut cell = GdsCell {
        name: "rc_wire".into(),
        ..GdsCell::default()
    };
    let m1 = GdsLayerPair::new(8, 0);
    let m1_lbl = GdsLayerPair::new(8, 1);
    let via1 = GdsLayerPair::new(19, 0);
    let m2 = GdsLayerPair::new(10, 0);
    cell.shapes
        .entry(m1)
        .or_default()
        .push(Rect::new(0, 0, 50_000, 160));
    cell.shapes
        .entry(via1)
        .or_default()
        .push(Rect::new(24_900, 0, 25_100, 160));
    cell.shapes
        .entry(m2)
        .or_default()
        .push(Rect::new(24_900, 0, 50_000, 160));
    cell.shapes
        .entry(m1)
        .or_default()
        .push(Rect::new(0, 320, 50_000, 480));
    cell.labels.push(GdsLabel {
        layer: m1_lbl,
        at: [50, 80],
        text: "SIG".into(),
        is_top: true,
    });
    cell.labels.push(GdsLabel {
        layer: m1_lbl,
        at: [50, 400],
        text: "SHIELD".into(),
        is_top: true,
    });
    std::fs::write(&tmp, encode_gds_bytes(1000.0, &[cell])).expect("write test GDS");

    // Aggressive TICER reduction across a 1 MHz..1 THz sweep with tight tolerance fails admittance check.
    let out = Command::new(env!("CARGO_BIN_EXE_rustrcx"))
        .args(["extract-gds"])
        .arg(&tmp)
        .args([
            "--reduce",
            "ticer",
            "--reduce-tau",
            "1.0",
            "--check-frequency-range",
            "1e6,1e12",
            "--check-max-relative-error",
            "1e-12",
            "--format",
            "json",
        ])
        .output()
        .expect("run rustrcx extract-gds");
    assert_eq!(
        out.status.code(),
        Some(1),
        "stdout={} stderr={}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    let json: serde_json::Value = serde_json::from_slice(&out.stdout).expect("valid JSON");
    assert_eq!(json["status"], "admittance_failed");

    let _ = std::fs::remove_file(&tmp);
}

#[test]
fn strict_and_expected_ports_hold_with_and_without_hierarchical() {
    let dir = std::env::temp_dir().join(format!("rustrcx-cli-ports-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("create test directory");
    let labeled = dir.join("labeled.gds");
    write_two_wire_gds(&labeled);
    let mut wire = GdsCell {
        name: "unlabeled".into(),
        ..GdsCell::default()
    };
    let metal1 = wire.shapes.entry(GdsLayerPair::new(8, 0)).or_default();
    metal1.push(Rect::new(0, 0, 20_000, 200));
    let unlabeled = dir.join("unlabeled.gds");
    std::fs::write(&unlabeled, encode_gds_bytes(1000.0, &[wire])).expect("write test GDS");

    for mode in [&[][..], &["--hierarchical"][..]] {
        // Exit code, exported header (if a file was written) and diagnostics.
        let export = |gds: &std::path::Path, ports: &[&str]| {
            let netlist = dir.join("out.sp");
            let _ = std::fs::remove_file(&netlist);
            let out = Command::new(env!("CARGO_BIN_EXE_rustrcx"))
                .arg("extract-gds")
                .arg(gds)
                .args(mode)
                .args(ports)
                .arg("--out-spice")
                .arg(&netlist)
                .output()
                .expect("run rustrcx extract-gds");
            let header = std::fs::read_to_string(&netlist).ok().map(|text| {
                let line = text.lines().find(|l| l.starts_with(".subckt"));
                line.expect("subcircuit header").to_owned()
            });
            let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
            (out.status.code(), header, stderr)
        };
        // The expected order and spelling win over the layout's.
        let (code, header, stderr) = export(&labeled, &["--expected-ports", "NET_B, net_a"]);
        assert_eq!(code, Some(0), "{mode:?}: {stderr}");
        assert_eq!(header.as_deref(), Some(".subckt two_wires NET_B net_a"));

        let (code, header, stderr) = export(&labeled, &["--expected-ports", "NET_A,NET_X"]);
        assert_eq!((code, header), (Some(2), None), "{mode:?}");
        assert!(stderr.contains("[NET_X]"), "{mode:?}: {stderr}");

        let (code, header, stderr) = export(&unlabeled, &["--strict-ports"]);
        assert_eq!((code, header), (Some(2), None), "{mode:?}");
        assert!(stderr.contains("zero labeled external ports"), "{stderr}");
        assert_eq!(export(&unlabeled, &[]).0, Some(0), "{mode:?}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
