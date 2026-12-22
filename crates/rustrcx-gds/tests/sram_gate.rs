//! Installed IHP SG13G2 parity and performance gate. Run this in release with
//! RUSTRCX_IHP_PDK set to the PDK root and `--ignored --exact real_ihp_sram_gate`.

use rustrcx_formats::spice::SpiceDevice;
use rustrcx_gds::{
    HierarchicalConfig, HierarchicalExtractionResult, extract_flattened_layout,
    extract_gds_hierarchical, read_gds_file,
};
use rustrcx_profile::{Corner, PdkKind, builtin_stack};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::io::{self, Write};
use std::path::PathBuf;
use std::process::Command;
use std::time::Instant;

const MACRO: &str = "RM_IHPSG13_2P_64x22_c2_bm_bist";

fn artifact(kind: &str) -> PathBuf {
    PathBuf::from(
        std::env::var_os("RUSTRCX_IHP_PDK")
            .expect("set RUSTRCX_IHP_PDK to the IHP SG13G2 PDK root"),
    )
    .join("libs.ref/sg13g2_sram")
    .join(kind)
    .join(format!("{MACRO}.{kind}"))
}

struct HashOutput(Sha256);
impl Write for HashOutput {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        self.0.update(data);
        Ok(data.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[test]
#[ignore = "isolated process for real foundry SRAM timing and RSS"]
fn real_sram_worker() {
    let threads: usize = std::env::var("RUSTRCX_SRAM_THREADS")
        .unwrap()
        .parse()
        .unwrap();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap();
    let stack = builtin_stack(PdkKind::IhpSg13g2, Corner::Nom);
    let config = HierarchicalConfig::default();
    let before = Instant::now();
    let library = read_gds_file(&artifact("gds")).unwrap();
    let result = pool
        .install(|| extract_gds_hierarchical(&library, &stack, &config))
        .unwrap();
    let mut sha = HashOutput(Sha256::new());
    result.write_spice(&mut sha).unwrap();
    let elapsed = before.elapsed().as_secs_f64();
    let hash = sha.0.finalize();
    let d = &result.flattened.devices;
    assert_eq!((d.nmos_count, d.pmos_count), (19632, 11132));
    assert!(result.stats.cached_channels > 10_000);
    assert!(result.stats.templates < result.stats.placements);
    println!(
        "SRAM {threads}T NMOS={} PMOS={} nets={} masters={} templates={} placements={} cached_channels={} promoted_channels={} seconds={elapsed:.9} SHA-256={hash:x}",
        d.nmos_count,
        d.pmos_count,
        result.flattened_net_count(),
        result.stats.masters,
        result.stats.templates,
        result.stats.placements,
        result.stats.cached_channels,
        result.stats.promoted_channels
    );
}

#[test]
#[ignore = "release host test requiring the pinned IHP SG13G2 PDK"]
fn real_ihp_sram_gate() {
    let mut hash = None;
    for threads in [1, 4] {
        let mut time = Command::new("/usr/bin/time");
        if cfg!(target_os = "macos") {
            time.arg("-lp");
        } else {
            time.args(["-f", "peak_rss_kib=%M wall_seconds=%e"]);
        }
        let out = time
            .arg(std::env::current_exe().unwrap())
            .args(["--ignored", "--exact", "real_sram_worker", "--nocapture"])
            .env("RUSTRCX_SRAM_THREADS", threads.to_string())
            .output()
            .unwrap();
        let stdout = String::from_utf8(out.stdout).unwrap();
        let stderr = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{stdout}\n{stderr}");
        let receipt = stdout
            .lines()
            .find(|line| line.starts_with("SRAM "))
            .unwrap();
        let (timing, digest) = receipt.split_once(" SHA-256=").unwrap();
        assert_eq!(*hash.get_or_insert_with(|| digest.to_owned()), digest);
        let elapsed: f64 = timing
            .split_whitespace()
            .find_map(|s| s.strip_prefix("seconds="))
            .unwrap()
            .parse()
            .unwrap();
        let rss = if cfg!(target_os = "macos") {
            stderr
                .lines()
                .find(|l| l.contains("maximum resident set size"))
                .unwrap()
                .split_whitespace()
                .next()
                .unwrap()
                .parse::<u64>()
                .unwrap()
        } else {
            stderr
                .split_whitespace()
                .find_map(|s| s.strip_prefix("peak_rss_kib="))
                .unwrap()
                .parse::<u64>()
                .unwrap()
                * 1024
        };
        println!("{receipt} peak_rss_bytes={rss}");
        assert!(elapsed < 2.0, "SRAM wall time {elapsed:.3}s");
        // Parallel hierarchical extraction halves runtime (~0.21 s vs 0.39 s) at ~160 MiB peak RSS.
        assert!(rss < 256 << 20, "SRAM peak RSS {rss}");
    }

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    pool.install(|| {
        let stack = builtin_stack(PdkKind::IhpSg13g2, Corner::Nom);
        let config = HierarchicalConfig::default();
        let library = read_gds_file(&artifact("gds")).unwrap();
        let result = extract_gds_hierarchical(&library, &stack, &config).unwrap();
        let flat = library.flatten(Some(MACRO), &[]).unwrap();
        let baseline = extract_flattened_layout(&flat, &stack, &config.extraction);
        assert_eq!(baseline.devices, result.flattened.devices);
        assert_eq!(baseline.layout.nets, result.flattened.layout.nets);
        let (expanded, signature) = expand_spice(&result);
        assert_eq!(expanded, result.flattened_device_count());
        assert_eq!(signature, flat_degrees(&baseline.devices.devices));
        let schematic = std::fs::read_to_string(artifact("cdl")).unwrap();
        let expected = cdl_mos_fingers(&schematic);
        assert_eq!(
            expected,
            [
                result.flattened.devices.nmos_count,
                result.flattened.devices.pmos_count,
            ]
        );
        println!(
            "SRAM flat/hierarchical devices and physical nets agree. \
             Emitted hierarchy expands to {expanded} devices. Reference CDL fingers {expected:?}"
        );
    });
}

fn cdl_mos_fingers(text: &str) -> [usize; 2] {
    let mut joined: Vec<String> = Vec::new();
    for line in text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('*'))
    {
        if let Some(continuation) = line.strip_prefix('+') {
            let prior = joined.last_mut().unwrap();
            prior.push(' ');
            prior.push_str(continuation);
        } else {
            joined.push(line.to_ascii_lowercase());
        }
    }
    let mut circuits: BTreeMap<String, Vec<Vec<String>>> = BTreeMap::new();
    let mut current = None;
    for line in &joined {
        let mut word = line.split_whitespace();
        match word.next().unwrap() {
            ".subckt" => current = Some(word.next().unwrap().to_ascii_lowercase()),
            ".ends" => current = None,
            _ => {
                if let Some(circuit) = &current {
                    circuits.entry(circuit.clone()).or_default().push(
                        line.split_whitespace()
                            .map(str::to_ascii_lowercase)
                            .collect(),
                    );
                }
            }
        }
        if let Some(circuit) = &current {
            circuits.entry(circuit.clone()).or_default();
        }
    }
    fn count(
        name: &str,
        circuits: &BTreeMap<String, Vec<Vec<String>>>,
        memo: &mut BTreeMap<String, [usize; 2]>,
    ) -> [usize; 2] {
        if let Some(&v) = memo.get(name) {
            return v;
        }
        let mut out = [0; 2];
        for tokens in &circuits[name] {
            if tokens[0].starts_with('m') {
                let m = tokens
                    .iter()
                    .find_map(|w| w.strip_prefix("m="))
                    .map_or(1, |v| v.parse::<usize>().unwrap());
                let ng = tokens
                    .iter()
                    .find_map(|w| w.strip_prefix("ng="))
                    .map_or(1, |v| v.parse::<usize>().unwrap());
                assert!(tokens[5].ends_with("nmos") || tokens[5].ends_with("pmos"));
                out[usize::from(tokens[5].ends_with("pmos"))] += m * ng;
            } else if tokens[0].starts_with('x') {
                let child = tokens
                    .iter()
                    .skip(1)
                    .find(|u| circuits.contains_key(*u))
                    .unwrap();
                let other = count(child, circuits, memo);
                for i in 0..2 {
                    out[i] += other[i];
                }
            }
        }
        memo.insert(name.to_owned(), out);
        out
    }
    count(&MACRO.to_ascii_lowercase(), &circuits, &mut BTreeMap::new())
}

fn flat_degrees(devices: &[SpiceDevice]) -> Vec<[u32; 4]> {
    let mut degrees = BTreeMap::<_, [u32; 4]>::new();
    for dev in devices {
        assert!(matches!(dev, SpiceDevice::Mosfet { .. }));
        for (i, net) in dev.nodes().enumerate() {
            degrees.entry(net).or_default()[i] += 1;
        }
    }
    let mut degrees: Vec<_> = degrees.into_values().collect();
    degrees.sort_unstable();
    degrees
}

fn expand_spice(result: &HierarchicalExtractionResult) -> (usize, Vec<[u32; 4]>) {
    let subckts = result
        .templates
        .iter()
        .map(|t| (t.subckt.name.as_str(), &t.subckt))
        .collect();
    let mut degrees = Vec::new();
    let count = walk(
        result.templates.last().unwrap().subckt.name.as_str(),
        &subckts,
        &[],
        &mut degrees,
    );
    degrees.retain(|d| *d != [0; 4]);
    degrees.sort_unstable();
    (count, degrees)
}

fn walk<'a>(
    name: &str,
    circuits: &BTreeMap<&str, &'a rustrcx_formats::spice::SpiceSubckt>,
    bindings: &[usize],
    degrees: &mut Vec<[u32; 4]>,
) -> usize {
    let sub = circuits[name];
    let mut mapping: BTreeMap<&'a str, usize> = sub
        .ports
        .iter()
        .map(String::as_str)
        .zip(bindings.iter().copied())
        .collect();
    let mut count = 0;
    for d in &sub.devices {
        fn net<'a>(
            name: &'a str,
            mapping: &mut BTreeMap<&'a str, usize>,
            degrees: &mut Vec<[u32; 4]>,
        ) -> usize {
            *mapping.entry(name).or_insert_with(|| {
                let id = degrees.len();
                degrees.push([0; 4]);
                id
            })
        }
        if let SpiceDevice::Subckt { pins, cell, .. } = d {
            assert_eq!(circuits[cell.as_str()].ports.len(), pins.len());
            let bound: Vec<_> = pins
                .iter()
                .map(|p| net(p.as_str(), &mut mapping, degrees))
                .collect();
            count += walk(cell, circuits, &bound, degrees);
        } else {
            assert!(matches!(d, SpiceDevice::Mosfet { .. }));
            for (i, name) in d.nodes().enumerate() {
                let id = net(name, &mut mapping, degrees);
                degrees[id][i] += 1;
            }
            count += 1;
        }
    }
    count
}

#[test]
#[ignore = "uses the installed IHP device layout fixtures"]
fn real_ihp_extended_devices() {
    let pdk = PathBuf::from(std::env::var_os("RUSTRCX_IHP_PDK").unwrap());
    let fixtures = pdk.join("libs.tech/klayout/tech/lvs/testing/testcases/unit");
    let stack = builtin_stack(PdkKind::IhpSg13g2, Corner::Nom);
    let config = HierarchicalConfig::default();
    for (device, kind, expected) in [
        ("npn13G2", "bjt", 7),
        ("pnpMPA", "bjt", 72),
        ("sg13_hv_svaricap", "cap", 27),
        ("sg13_moscap_n", "cap", 6),
        ("dantenna", "diode", 75),
        ("dpantenna", "diode", 71),
    ] {
        let path = fixtures.join(format!("{kind}_devices/layout/{device}.gds"));
        let lib = read_gds_file(&path).unwrap();
        let result = extract_gds_hierarchical(&lib, &stack, &config).unwrap();
        assert_eq!(
            result.flattened.devices.mosfet_count, 0,
            "{device} generated false MOSFETs"
        );
        assert_eq!(result.flattened_device_count(), expected, "{device}");
        assert!(result.flattened.devices.devices.iter().all(|d| match d {
            SpiceDevice::Bipolar { model, .. }
            | SpiceDevice::MosCap { model, .. }
            | SpiceDevice::Diode { model, .. } => model == device,
            _ => false,
        }));
    }
}
