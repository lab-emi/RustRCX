<p align="center">
  <img src="docs/assets/rustrcx-wordmark.svg" alt="RustRCX — 2.5D/3D RC extraction &amp; field solvers" width="360">
</p>

<p align="center">
  <strong>Clean-room, 100% pure-Rust 2.5D &amp; 3D parasitic extraction engine and electrostatic field solver suite (OpenRCX / Magic / KPEX alternative).</strong><br>
  18–229× faster stdcells · 41.2 ms 53k-wire DEF · 2.44–6.72 s full-chip 88k–190k-FET GDS LVS ext (6.6–9.9× vs KLayout deep+Netgen, 0% GPU) · Metal GPU 3D-FD (2.0×) &amp; 3D-BEM (1.42×)<br><br>
  <a href="https://lab-emi.github.io/RustEDA/modules/rustrcx/">Documentation</a> ·
  <a href="https://github.com/lab-emi/RustEDA">RustEDA Suite</a> ·
  <a href="docs/benchmarks.md">Benchmarks</a> ·
  <a href="docs/architecture.md">Architecture</a> ·
  <a href="docs/cli.md">CLI Guide</a> ·
  <a href="LICENSE">Apache-2.0</a>
</p>

<picture>
  <source media="(prefers-reduced-motion: reduce)" srcset="docs/assets/rustrcx-banner.svg">
  <img src="docs/assets/rustrcx-banner.gif" alt="RustRCX pipeline: GDSII layouts and multi-corner PDK stacks feed polygon booleans, device recognition, 2.5D shielded capacitance, 3D FD/BEM field solvers, 2D FVM sheet resistance, and TICER reduction to emit SPICE, IEEE 1481 SPEF, and RustLayout overlays" width="1200">
</picture>

## Why RustRCX

Legacy open-source parasitic extraction flows chain fragile Tcl/Python wrappers around Magic, KLayout LVS, and external C++ FasterCap binaries—taking seconds per standard cell, hundreds of megabytes of RAM, and timing out on multi-ten-thousand-transistor SRAM macros while shipping nominal-only tables. **RustRCX** rebuilds the entire extraction stack from scratch in **100% pure Rust** (`#![deny(unsafe_code)]`, zero external runtime binaries) around exact integer-DBU geometry, parallel 2.5D/2D-FVM physics, and native 3D electrostatic field solvers:

- **18–229× Faster & 6–67× Less RAM than Magic 8.3.703 & KPEX 0.10.0**: Extracts real foundry standard cells across `IHP SG13G2`, `SKY130A`, and `GF180MCU D` in **6–19 ms** (`5–15 MiB` peak RSS vs `248–979 ms` in Magic and `1,482–2,687 ms / 385–409 MiB` in KPEX). Extracts a full **30,764-MOSFET dual-port SRAM macro** (`RM_IHPSG13_2P_64x22_c2`) in **0.388 s** hierarchically at 4T (`118.5 MiB` RSS) or **7.61 s** flattened with 314,664 distributed FVM resistors (vs **44.58 s** in Magic and **> 90 s timeout** in KPEX).
- **Full-Chip 88k–190k-Transistor GDSII Device Extraction in `2.44–6.72 s` (`100% CPU / 0% GPU`)**: Spanning-rectangle-partitioned `RectIndex`, parallel BVH construction, and parallel Y-strip X-sweep `poly::union_rects` in `rustrcx-gds` drive in-process `RustLVS` full-chip GDSII signoff in **`2.44 s`** (`ihp_sha256_core`, `87.8k` FETs), **`5.33 s`** (`ihp_picorv32_top`, `152.8k` FETs), **`6.72 s`** (`ihp_aes_core`, `190.0k` FETs), and **`2.89 s`** (`sky130_sha256_core`, `89.1k` FETs) — **`6.6×–9.9×` faster end-to-end on IHP SG13G2** than live KLayout 0.30.13 `run_mode=deep` extraction + Netgen 1.5.330 on the exact same Apple M6 host (`24.09–54.55 s`). All 2.5D DEF/GDS extraction runs **100% CPU (`0% GPU`)**.
- **41.2 ms Track-Sweepline DEF Extraction & 3D-FD Calibration**: Extracts a **53,000-wire routed DEF** in **41.22 ms @ 4T** (`85.5 MiB` RSS, bit-exact SHA-256 across `1T / 2T / 4T`) with 3D-FD-calibrated capacitance tables (`≤ 1.43%` max total cap error across strict `min`/`nom`/`max` 48-net suites).
- **Native 3D Field Solvers Built In with Apple Metal GPU Acceleration (Zero External FasterCap)**: Includes a parallel **3D Layered-Dielectric Finite-Volume Laplace solver (`3d-fd`)** achieving `< 1e-6` analytical accuracy and `7.96e-8 fF` Maxwell symmetry, plus a **3D Boundary Element Method solver (`3d-bem`)** with Hess-Smith analytical rectangular panel integrals and method of images (`13–20 ms` on standard cells—**14–74× faster than Magic/KPEX 2.5D**). With unified `--device auto` (default, honoring `$RUSTEDA_DEVICE` with guaranteed CPU fallback when no GPU is present), Metal GPU multi-RHS PCG accelerates 16-net `3d-fd` (112k grid) by **2.0× vs 12T / 8.5× vs 1T CPU** (`266.2 ms` vs `522.0 ms`) and batched `3d-bem` matvec (2,016 panels) by **1.42× vs 12T CPU** (`133.3 ms` vs `189.9 ms`, `< 1e-5` parity).
- **Exact Device Physics & Arbitrary-Polygon 2D FVM Sheet Resistance**: Splits `diff \ poly` before connectivity (including stepped-diffusion opposite gate sides), recognizes LV/HV NMOS/PMOS, BJT/HBT, varactors, antenna/ESD diodes, MIM capacitors, and poly resistors while eliminating intrinsic gate-oxide (`Cox`/`CGSO`/`CGDO`) and MIM plate double-counting. Solves $\nabla \cdot (\sigma \nabla V) = 0$ via Schur complement with exact L/T/U corner rounding (`~0.559 sq`) and parallel multi-cut via array clustering.
- **$O(N)$ TICER RC Reduction & Multi-Frequency $Y(j\omega)$ Verification**: Degree-guarded Sheehan TICER reduction conserves DC conductance and total capacitance while verifying complex port admittance error $\le 1\%$ across `1 MHz–10 GHz`.
- **Three Open PDKs × Three Corners & Shared Across `RustEDA`**: Built-in `min`/`nom`/`max` foundry stacks for **SKY130A**, **IHP SG13G2**, and **GF180MCU D** plus live Magic `.tech`, OpenRCX `.rules`, and Tech LEF overlays. Supports strict port-ordered `.SUBCKT` SPICE PEX emission (`--strict-ports` / `--expected-ports`) and foundry `ng=` IHP `sg13_*` subcircuit parameters for post-layout mixed-signal co-simulation (verified on the 15-port `sar_analog` macro: `68` PSP103 MOS, `4` MIM, `76` `rhigh`, `1,447` R / `6,660` C). Powers **`RustROAD`** (post-route SPEF), **`RustLVS`** (in-process hierarchical GDS device extraction), **`RustSRAM`** (native characterization extraction), **`rusteda-ams`** (Tier 3 extracted PEX view), and **`RustLayout`** (`rustlayout pex` CLI + interactive `Parasitics` dock panel).

---

## Verified Performance vs. Magic 8.3.703 & KPEX 0.10.0

All measurements come from reproducible same-host black-box runs on real official foundry GDSII files on Apple M6 (12 cores, 32 GiB RAM) committed in [benchmarks/results.json](benchmarks/results.json) — see [Benchmark Report](docs/benchmarks.md) for full accuracy tables, per-net parity, and fairness notes. **GPU note**: All 2.5D DEF/GDS rows below run **100% CPU (`0% GPU`)**; large 3D-FD (`112k` grid, `2.0×`) and 3D-BEM (`2,016` panels, `1.42×`) solves engage the Apple M6 Metal GPU under `--device auto`.

| Benchmark (official foundry GDS) | RustRCX 2.5D+FVM (CPU, 0% GPU) | RustRCX 3D-BEM | Magic 8.3.703 (C-only) | KPEX 0.10.0 (2.5D RC) | Speedup vs Magic / KPEX | Peak RAM (RCX / Magic / KPEX) |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| **IHP SG13G2 `sg13g2_inv_1`** | **7.9 ms**¹ (3.4 ms int.) | **13.1 ms** | 280.5 ms | 1,814.0 ms | **35× / 229×** | **6.1** / 62.5 / 408.3 MiB |
| **IHP SG13G2 `sg13g2_nand2_1`** | **8.8 ms** (2.6 ms int.) | **17.5 ms** | 247.5 ms | 1,724.5 ms | **28× / 196×** | **6.3** / 62.6 / 407.6 MiB |
| **IHP SG13G2 `sg13g2_dfrbp_1`** (34 FETs) | **13.7 ms** (7.6 ms int.) | — | 248.5 ms | 2,687.2 ms | **18× / 196×** | **7.9** / 62.6 / 408.8 MiB |
| **SKY130A `sky130_fd_sc_hd__inv_1`** | **14.2 ms** (8.7 ms int.) | **20.1 ms** | 979.3 ms | 1,481.8 ms | **69× / 104×** | **13.8** / 94.3 / 385.0 MiB |
| **SKY130A `sky130_fd_sc_hd__dfxtp_1`** (24 FETs) | **19.3 ms** (13.0 ms int.) | — | 977.4 ms | 2,208.2 ms | **51× / 114×** | **15.4** / 94.1 / 386.0 MiB |
| **GF180MCU D `gf180mcu_fd_sc_mcu7t5v0__inv_1`** | **12.4 ms** (6.4 ms int.) | **16.8 ms** | 514.1 ms | *LVS error* (1,131 ms) | **41× / —** | **8.2** / 76.0 / 343.5 MiB |
| **IHP SG13G2 `rfcmim_30x15x10_full`** | **6.2 ms** (1.5 ms int.) | — | 465.8 ms | — | **75× / —** | **5.0** / 60.0 / — MiB |
| **IHP SG13G2 `RM_IHPSG13_2P_64x22_c2`** (30,764 FETs) | **7.61 s** (314.7k R) | — | 44.58 s (hier. C) | **> 90 s timeout** | **5.9× / > 12×** | 1,099 / 186 / N/A MiB |
| **Full-chip `ihp_aes_core` GDS LVS ext** (190,032 FETs) | **6.72 s** (incl. LVS) | — | — | KLayout deep ext + Netgen `54.55 s` | **8.1× vs KL deep+Netgen** | Native in-process |

¹ Warmed 5-run median (`5.66–10.79 ms`, median `7.92 ms`); first uncached binary launch in `results.json` recorded `228.0 ms` wall (`3.44 ms` internal) due to macOS initial code-signature verification.

---

## Architecture & Crate Graph

| Crate | Responsibility |
| --- | --- |
| `rustrcx-core` | Exact `i64` DBU geometry, post-route 2.5D strip RC engine (`PassiveInstanceSource` zero-copy trait for `RustROAD`), and fast local bounding-box coupling hotspot inspector. |
| `rustrcx-profile` | Foundry-calibrated `min`/`nom`/`max` `ProcessStack` presets (`SKY130A`, `IHP SG13G2`, `GF180MCU D`), Magic `.tech` parser (with GF180 placeholder guard), OpenRCX `.rules` parser, Tech LEF & `rustroad.rc-profile.v1` binder. |
| `rustrcx-formats` | Deterministic parallel streamed IEEE 1481 SPEF writer, SPICE PEX subcircuit writer (`C`/`CC`/`R`/`RC`/`RCC`), and `rustrcx.overlay.v1` / `rustrcx.extract.v1` JSON schemas. |
| `rustrcx-gds` | Clean-room GDSII/`.gds.gz` reader & flattener (`--cut`), hierarchical device extraction, polygon booleans, bulk connectivity diagnostics, shielded 2.5D capacitance, and 2D FVM sheet resistance. |
| `rustrcx-solver` | Native 3D layered-dielectric finite-volume Laplace solver (`fd3d`), 3D Hess-Smith BEM solver (`bem3d`), hybrid 2.5D/3D orchestrator, $O(N)$ degree-guarded TICER reduction, and $Y(j\omega)$ admittance verifier. |
| `rustrcx-cli` | Unified `rustrcx` single binary (`extract-gds`, `solve3d`, `inspect-region`, `list-cells`) with global `--device <auto|cpu|gpu|metal|cuda>` (default `auto`), `--threads 0`, `--format <text|json>`, and strict exit codes. |

See [Architecture](docs/architecture.md), [Solvers & PDKs](docs/solvers.md), and [CLI & Integration Guide](docs/cli.md) for full details.

---

## Quick Start

```sh
# Build optimized release binary (Rust 1.100+, zero external runtime deps)
cargo build --release -p rustrcx-cli

# Full GDSII extraction -> SPICE + IEEE 1481 SPEF + RustLayout overlay JSON
./target/release/rustrcx extract-gds chip.gds \
  --cell sg13g2_inv_1 --pdk ihp-sg13g2 --corner nom \
  --engine 2.5d --mode rcc \
  --out-spice out.spice --out-spef out.spef --out-overlay overlay.json

# Hierarchical device and interconnect extraction for LVS
./target/release/rustrcx extract-gds chip.gds \
  --hierarchical --pdk ihp-sg13g2 --out-spice chip.cdl --json

# Native 3D layered-dielectric Laplace extraction + TICER reduction + 1 MHz–10 GHz Y(jw) check (--device auto engages Metal GPU on large 3D solves)
./target/release/rustrcx extract-gds chip.gds \
  --cell sg13g2_inv_1 --pdk ihp-sg13g2 \
  --engine 3d-fd --mode rcc --device auto --reduce ticer --reduce-tau 1e-12 \
  --check-frequency-range 1e6,1e10 --format json

# Standalone 3D Maxwell capacitance matrix (3D-FD or 3D-BEM, auto CPU/Metal GPU)
./target/release/rustrcx solve3d chip.gds --cell sg13g2_inv_1 --pdk ihp-sg13g2 --engine 3d-bem --device auto --format json

# Directly from RustLayout on .gds / .gds.gz / .oas / .rlay (or open the interactive Parasitics panel)
rustlayout pex chip.oas --pdk auto --engine hybrid --mode rcc --out-spice out.spice
```

---

## Scope & Current Limits

- Device extraction recognizes LV/HV MOSFETs, marked bipolar transistors, varactors and MOS capacitors, marked junction diodes, MIM capacitors, and poly resistors. Bulk diagnostics identify missing contacts, wrong-rail ties, and shorts between well bias nets.
- **3D solver scaling**: `3d-fd` and `3d-bem` target cell-, bus-, and critical-net-scale 3D structures (`hybrid` mode automatically applies `3d-fd` to cells `≤ 64` nets and uses multi-core shielded `2.5d` + 2D FVM for large SRAM/SoC macros).
- Hierarchical device extraction caches master channels and exports subcircuit instances. The installed IHP SRAM gate checks 30,764 MOSFETs, connectivity, deterministic SPICE, wall time, and peak RSS. [Release gate commands](docs/cli.md#phase-6a-release-gates)

## License

Apache-2.0 — see [LICENSE](LICENSE). External reference tools (Magic, KPEX, KLayout) and open PDK layouts retain their own licenses and are used strictly as black-box verification inputs.
