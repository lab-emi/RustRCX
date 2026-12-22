# RustRCX Benchmarks & Accuracy Verification

All numbers below come directly from reproducible local executions (median of 5 timed runs after 1 warm-up for every tool) on Apple M6 (12 cores, 32 GiB RAM, macOS 27.3, `rustc 1.100.0`, 2026-12-22) captured in [benchmarks/results.json](benchmarks/results.json) via [`bench_vs_magic_kpex.py`](https://github.com/lab-emi/RustRCX/blob/main/benchmarks/bench_vs_magic_kpex.py). Both **Magic 8.3.703** and **KPEX 0.10.0** were invoked strictly as black-box CLI executables over identical official foundry GDSII files (`IHP SG13G2`, `SKY130A`, `GF180MCU D`).

## 1. Feature Capability Matrix

| Capability | RustRCX | Magic 8.3.703 | KPEX 0.10.0 |
| --- | :---: | :---: | :---: |
| Pure single binary (zero external Tcl/KLayout/FasterCap deps) | **Yes** | No (Tcl) | No (KLayout + Magic + FasterCap) |
| Full GDSII + `.gds.gz` extraction (plus OASIS / `.rlay` via `RustLayout`) | **Yes** | GDS/CIF | GDS/OASIS (via KLayout) |
| Post-route `RustROAD` strip extraction + streamed IEEE 1481 SPEF | **Yes** | No | No |
| Multi-corner (`min`, `nom`, `max`) out-of-the-box across SKY130A / SG13G2 / GF180MCU | **Yes** | Manual tech style | Nominal only in bundled catalog |
| 2D FVM arbitrary-polygon sheet resistance (exact L/T/U corners) | **Yes** | `extresist` (fragile on macros) | 2D FEM/mesh |
| Multi-cut parallel via array clustering | **Yes** | Partial | No (per-cut) |
| Built-in 3D Layered-Dielectric Finite-Volume Laplace solver | **Yes** (`3d-fd`) | No | No |
| Built-in 3D Boundary Element Method solver | **Yes** (`3d-bem`) | No | External C++ FasterCap only |
| `O(N)` TICER RC reduction + `Y(jω)` Frobenius error verifier | **Yes** | No | Yes |
| Exclusion markers (`ignore`/`tie`/`ports` + custom `L/D`), `--cut`, `--exclude-net` | **Yes** | Partial | Yes |
| Interactive GPU layout overlay (`rustrcx.overlay.v1` in `RustLayout`) | **Yes** | No | RDB static export only |

## 2. Wall-Clock Runtime &amp; Memory on Real Foundry Silicon (2026-12-22)

| Benchmark (PDK / Cell) | RustRCX 2.5D+FVM | RustRCX 3D-BEM | RustRCX 3D-FD | Magic 8.3.703 (C-only) | KPEX 0.10.0 (2.5D RC) |
| --- | ---: | ---: | ---: | ---: | ---: |
| `ihp-sg13g2` / `sg13g2_inv_1` | **5.2 ms** (8.4 MiB) | **10.0 ms** (11.3 MiB) | **67.4 ms** (32.3 MiB) | 200.3 ms (60.6 MiB) | 1,325.0 ms (407.1 MiB) |
| `ihp-sg13g2` / `sg13g2_nand2_1` | **5.0 ms** (8.7 MiB) | **14.1 ms** (13.3 MiB) | **102.9 ms** (45.3 MiB) | 195.0 ms (60.7 MiB) | 1,313.5 ms (405.9 MiB) |
| `ihp-sg13g2` / `sg13g2_dfrbp_1` (34 FETs) | **9.1 ms** (10.1 MiB) | — | — | 194.8 ms (60.8 MiB) | 2,044.9 ms (407.0 MiB) |
| `sky130A` / `sky130_fd_sc_hd__inv_1` | **9.6 ms** (18.1 MiB) | **14.7 ms** (21.0 MiB) | **211.6 ms** (56.6 MiB) | 773.4 ms (92.3 MiB) | 1,106.4 ms (383.3 MiB) |
| `sky130A` / `sky130_fd_sc_hd__dfxtp_1` (24 FETs) | **14.3 ms** (19.5 MiB) | — | — | 774.3 ms (92.4 MiB) | 1,714.6 ms (383.6 MiB) |
| `gf180mcuD` / `gf180mcu_fd_sc_mcu7t5v0__inv_1` | **9.7 ms** (10.5 MiB) | **13.8 ms** (13.8 MiB) | **88.7 ms** (36.4 MiB) | 407.3 ms (74.1 MiB) | *Failed* |
| `ihp-sg13g2` / `rfcmim` | **3.9 ms** (7.3 MiB) | — | — | 355.3 ms (58.2 MiB) | 1,851.2 ms (406.7 MiB) |
| `ihp-sg13g2` / `RM_IHPSG13_2P_64x22_c2` (30,764 FETs) | **6,181 ms** flat (1,035 MiB) | — | — | 36,277 ms (182.6 MiB) | **> 90,000 ms timeout** |

### Full-Chip Routed GDSII Device Extraction (Same-Host Apple M6, 12T, 0% GPU, 2026-12-22)

With spanning-rectangle-partitioned `RectIndex`, parallel BVH construction, and parallel Y-strip X-sweep `poly::union_rects` in `rustrcx-gds`, in-process GDSII device extraction + `RustLVS` matching scales cleanly across 88k–190k-transistor chips (**8.6×–10.7× faster** on the exact same IHP GDS, or `6.8×–8.7×` vs OSS GDS, than official KLayout 0.30.13 full LVS `sg13g2.lvs` `net_only=false` on Apple M6, running **100% CPU / 0% GPU**; see [Apple M6 Same-Host Multi-Design Receipt](https://lab-emi.github.io/RustEDA/benchmarks/multi-design/)):

| Full-Chip GDSII | PDK | Compute / GPU | Devices Matched | RustRCX+RustLVS Total | External Oracle Same GDS (OSS GDS) | End-to-End Speedup |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| `ihp_sha256_core` | `ihp-sg13g2` | **CPU (0% GPU)** | 87,760 | **2.55 s** | Official KL full LVS: `27.3 s` (`22.2 s`) | **10.7×** (`8.7×`) |
| `ihp_picorv32_top` | `ihp-sg13g2` | **CPU (0% GPU)** | 152,770 | **5.11 s** | Official KL full LVS: `46.1 s` (`34.7 s`) | **9.0×** (`6.8×`) |
| `ihp_aes_core` | `ihp-sg13g2` | **CPU (0% GPU)** | 190,032 | **6.38 s** | Official KL full LVS: `55.0 s` (`49.7 s`) | **8.6×** (`7.8×`) |
| `sky130_sha256_core` | `sky130A` | **CPU (0% GPU)** | 89,043 | **2.51 s** | `4.49 s` Netgen alone (Magic ext in DRC step) | **1.79× vs Netgen alone** |

**GPU acceleration boundary**: All 2.5D DEF/GDS extraction and LVS device extraction above run **100% CPU (`0% GPU`)**. Large standalone 3D field solves (`3d-fd` and `3d-bem`) can engage the **Apple M6 Metal GPU** under `--device auto`.

### Key Notes &amp; Fairness Observations

- **SRAM memory &amp; scope asymmetry**: On the 30,764-MOSFET SRAM macro `RM_IHPSG13_2P_64x22_c2`, Magic extracted hierarchically without `extresist` (`182.6 MiB` RSS, `36.28 s`), whereas RustRCX flattened all 212,878 shapes, recognized all **30,764 MOSFETs**, and solved full distributed 2D FVM sheet resistance (313,724 resistors) in **`6.18 s`** (`1,035 MiB` RSS). Separately, hierarchical **device-only** extraction (`--hierarchical` in `real_ihp_sram_gate`, without parasitic C/R) completes in **`0.173 s` @ 4T (`159.0 MiB` RSS)**. KPEX `--2.5D` timed out past the 90 s limit.
- **2.5D vs. 3D-FD &amp; MIM capacitance notes**: On `sg13g2_inv_1`, RustRCX's 2.5D total capacitance (`0.924 fF`) closely matches Magic (`0.905 fF`) and KPEX (`0.834 fF`), while RustRCX's own 3D-FD solver (which resolves 3D tungsten contact plugs) gives `2.151 fF`. On `rfcmim`, RustRCX reports `274.6 fF` total plate/parasitic capacitance vs Magic's `25.3 fF` (due to differing MIM subcircuit vs parasitic-plate accounting).
- **GF180MCU D**: KPEX 0.10.0 failed with a KLayout LVS extraction error on `gf180mcu_fd_sc_mcu7t5v0__inv_1`, whereas RustRCX cleanly extracted both MOSFETs (`w=0.82u/l=0.60u`, `w=1.22u/l=0.50u`), distributed RC (`R=46.2 Ohm`, `C=1.085 fF`), and 3D-FD/3D-BEM capacitance matrices across all three corners.

## 3. Device & Parasitic Accuracy Verification

### Real Foundry Silicon Capacitance & Device Parity

| Benchmark | Devices (RCX / Magic / KPEX) | RustRCX 2.5D `C_tot` | Magic 8.3.703 `C_tot` | KPEX 2.5D `C_tot` | Notes |
| --- | --- | ---: | ---: | ---: | --- |
| `sg13g2_inv_1` | **2 / 2 / 2** (exact `w,l,as,ad,ps,pd`) | **0.924 fF** | 0.905 fF | 0.834 fF | **2.2% vs Magic**; `R=329 Ohm` vs KPEX `281 Ohm` |
| `sg13g2_nand2_1` | **4 / 4 / 4** | **1.812 fF** | 1.623 fF | 1.438 fF | Same 34 resistor elements as KPEX |
| `sg13g2_dfrbp_1` | **34 / 34 / 34** | **20.431 fF** | 16.981 fF | 14.251 fF | Full 2D FVM R (`239` elems) |
| `sky130_fd_sc_hd__inv_1` | **2 / 2 / 2** (exact `0.65u/0.15u`, `1.00u/0.15u`) | **1.165 fF** | 1.467 fF | 1.154 fF | **0.98% vs KPEX**; TICER `≤ 1%` to 10 GHz |
| `sky130_fd_sc_hd__dfxtp_1` | **24 / 24 / 24** | **11.344 fF** | 10.880 fF | 9.752 fF | **4.3% vs Magic** |
| `gf180mcu_fd_sc_mcu7t5v0__inv_1` | **2 / 2 / Err** (exact `0.82u/0.60u`, `1.22u/0.50u`) | **1.085 fF** (`3D-FD: 2.183 fF`) | 2.429 fF | — | 3D-FD includes 3D tungsten contact plugs |
| `rfcmim` | **1 MIM (`30u × 15u`)** | **274.6 fF** (+ `XCMIM0`) | 25.3 fF | — | Exact `R=0.344 Ohm`; differs from Magic on MIM plate/parasitic split |

### Analytical &amp; First-Principles Physics Unit Verification (`cargo test --workspace`: 103/103 PASS)

| Physics Verification Test | Reference Ground Truth | Measured Result |
| --- | --- | --- |
| 3D-FD 2-layer stacked dielectric parallel plate | Analytical `C = ε₀ A / (d₁/ε₁ + d₂/ε₂)` | **`< 1e-6` relative error** |
| 3D-FD Maxwell symmetry on real silicon `sg13g2_inv_1` (`70×48×40`) | `C_ij = C_ji` | **`7.96e-8 fF` max asymmetry** |
| 3D-BEM free-space unit cube | Classical benchmark `C / (4πε₀ a) = 0.660678` | **`< 2%` relative error** |
| 2D FVM 90° L-bend metal trace | Analytical corner factor (`~8.36 sq` incl. pads) | **Within exact theoretical band (`7.8–9.0 sq`)** |
| TICER RC reduction + `Y(jω)` sweep (`1 MHz–10 GHz`) | Exact complex port admittance `Y_orig(jω)` | **`≤ 1.0%` relative Frobenius error** |
| Capacitance monotonicity | Adding nearby grounded/signal conductors never decreases `C_tot` | **Verified strictly monotone** |
