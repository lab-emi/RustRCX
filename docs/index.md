---
title: RustRCX — Pure-Rust 2.5D/3D Parasitic Extraction & Field Solvers
description: Clean-room pure-Rust parasitic RC extraction engine (OpenRCX, Magic, and KPEX alternative) with 41 ms 53k-wire DEF extraction, 0.388 s hierarchical 30.8k-FET SRAM extraction, native 3D FD/BEM solvers, 2D FVM, and TICER.
hide:
  - toc
---

<div class="eda-home" markdown>

<p class="eda-eyebrow">CLEAN-ROOM · 2.5D / 3D EXTRACTION · PURE RUST</p>

# Foundry-grade RC extraction &amp; 3D field solving, at native speed.

<p class="eda-lead">Zero-dependency DEF/GDSII/OASIS parasitic extraction, hierarchical device recognition, 2D FVM sheet resistance, native 3D layered-dielectric Laplace &amp; BEM field solvers, TICER reduction, and multi-corner open PDK stacks — shared by RustROAD, RustLVS, RustSRAM, and RustLayout.</p>

[CLI & Integration](cli.md){ .md-button .md-button--primary }
[Benchmarks vs Magic &amp; KPEX](benchmarks.md){ .md-button }
[Architecture](architecture.md){ .md-button }
[All RustEDA Modules](https://lab-emi.github.io/RustEDA/){ .md-button }

<div class="eda-metrics">
  <div>
    <strong>18–229×</strong>
    <span>Faster standard-cell extraction vs Magic 8.3.703 &amp; KPEX 0.10.0 (6–19 ms · 5–15 MiB)</span>
  </div>
  <div>
    <strong>41.2 ms</strong>
    <span>53k-wire routed DEF track-sweepline extraction at 4T (85.5 MiB RSS · bit-exact 1/2/4T)</span>
  </div>
  <div>
    <strong>6.6–9.9×</strong>
    <span>Full-chip 88k–190k-FET IHP GDS device ext + LVS in 2.44–6.72 s vs KLayout deep+Netgen (24.1–54.6 s, 0% GPU)</span>
  </div>
  <div>
    <strong>≤ 1.43%</strong>
    <span>3D-FD calibrated max total cap error across min/nom/max · &lt; 10⁻⁷ fF Maxwell symmetry</span>
  </div>
</div>

<picture>
  <source media="(prefers-reduced-motion: reduce)" srcset="assets/rustrcx-banner.svg">
  <img src="assets/rustrcx-banner.gif" alt="RustRCX pipeline: GDSII layouts and multi-corner PDK stacks feed polygon booleans, device recognition, 2.5D shielded capacitance, 3D FD/BEM field solvers, 2D FVM sheet resistance, and TICER reduction to emit SPICE, IEEE 1481 SPEF, and RustLayout overlays" width="1200">
</picture>

## Core Capabilities

<div class="grid cards" markdown>

- **Shielded 2.5D &amp; 2D FVM**

    Chunk-parallel multi-layer vertical shielding, exposed-edge seam cancellation, nearest-neighbor lateral sidewall screening, multi-cut via array clustering, and arbitrary-polygon 2D FVM sheet resistance (exact L/T/U corners).

    [Solvers &amp; Physics →](solvers.md)

- **Native 3D FD &amp; 3D BEM (CPU + Apple Metal GPU)**

    Built-in graded 3D layered-dielectric Finite-Volume Laplace solver (`fd3d`, **2.0×** vs 12T / **8.5×** vs 1T CPU on Apple Metal) and Hess-Smith rectangular-panel Boundary Element Method (`bem3d`, **1.42×** vs 12T CPU on Metal) with automatic `--device auto` selection and safe CPU fallback — zero external FasterCap or C++ FFI dependencies.

    [3D Field Solvers →](solvers.md#3-native-3d-electrostatic-field-solvers)

- **TICER &amp; Y(jω) Verification**

    O(N) degree-guarded Sheehan TICER RC reduction preserving every port/device pin, DC resistance, and total capacitance, verified by multi-frequency complex Schur-complement Y(jω) sweeps (`≤ 1%` up to 10 GHz).

    [Reduction &amp; Verification →](solvers.md#4-ticer-reduction-admittance-verification)

- **Shared Across RustEDA**

    Zero-copy `PassiveInstanceSource` strip extraction + streamed IEEE 1481 SPEF in **RustROAD**, plus zero-reparse `LayoutDb` PEX CLI (`rustlayout pex`) and interactive click-to-zoom **Parasitics** panel in **RustLayout**.

    [CLI &amp; Integration →](cli.md)

</div>

## Verified Performance Highlights

Black-box same-host comparisons against **Magic 8.3.703** and **KPEX 0.10.0** on official foundry GDSII layouts (Apple M6, 12 cores, 32 GiB RAM); full receipts in [results.json](benchmarks/results.json). All 2.5D DEF/GDS extraction runs **100% CPU (`0% GPU`)**; large 3D-FD (`2.0×`) & 3D-BEM (`1.42×`) solves use Apple M6 Metal GPU:

| Benchmark (PDK / Cell) | RustRCX 2.5D+FVM (CPU, 0% GPU) | RustRCX 3D-BEM | Magic 8.3.703 | KPEX 0.10.0 (2.5D) | Speedup (vs Magic / KPEX) |
| --- | ---: | ---: | ---: | ---: | --- |
| `ihp-sg13g2` / `sg13g2_inv_1` | **7.9 ms** (6.1 MiB) | **13.1 ms** | 280.5 ms (62.5 MiB) | 1,814.0 ms (408.3 MiB) | **35× / 229×** |
| `ihp-sg13g2` / `sg13g2_nand2_1` | **8.8 ms** (6.3 MiB) | **17.5 ms** | 247.5 ms (62.6 MiB) | 1,724.5 ms (407.6 MiB) | **28× / 196×** |
| `ihp-sg13g2` / `sg13g2_dfrbp_1` (34 FETs) | **13.7 ms** (7.9 MiB) | — | 248.5 ms (62.6 MiB) | 2,687.2 ms (408.8 MiB) | **18× / 196×** |
| `sky130A` / `sky130_fd_sc_hd__inv_1` | **14.2 ms** (13.8 MiB) | **20.1 ms** | 979.3 ms (94.3 MiB) | 1,481.8 ms (385.0 MiB) | **69× / 104×** |
| `sky130A` / `sky130_fd_sc_hd__dfxtp_1` (24 FETs) | **19.3 ms** (15.4 MiB) | — | 977.4 ms (94.1 MiB) | 2,208.2 ms (386.0 MiB) | **51× / 114×** |
| `gf180mcuD` / `gf180mcu_fd_sc_mcu7t5v0__inv_1` | **12.4 ms** (8.2 MiB) | **16.8 ms** | 514.1 ms (76.0 MiB) | *LVS error* (1,131 ms) | **41× / —** |
| `ihp-sg13g2` / `RM_IHPSG13_2P_64x22_c2` (30,764 FETs) | **7.61 s** (314.7k R) | — | 44.58 s (hier. C) | **&gt; 90 s timeout** | **5.9× / &gt; 12×** |
| Full-chip IHP GDS LVS ext (`sha256` / `picorv32` / `aes`, 88k–190k FETs) | **2.44 / 5.33 / 6.72 s** (incl. LVS) | — | — | KLayout deep ext + Netgen `24.1 / 35.0 / 54.6 s` | **6.6×–9.9× vs KL deep+Netgen** |

## Documentation Map

- **[Architecture](architecture.md)** — Six-crate topology, shared submodule boundaries (`RustROAD` & `RustLayout`), and core geometry/extraction data structures.
- **[Solvers &amp; PDKs](solvers.md)** — Physics equations for 2.5D shielding, 2D FVM Schur complement, 3D FD layered-dielectric Laplace, 3D BEM Hess-Smith integrals, TICER, and SKY130A / IHP SG13G2 / GF180MCU D multi-corner stacks.
- **[CLI &amp; Integration](cli.md)** — Complete command reference for `rustrcx`, `rustlayout pex`, `RustLayout` interactive GUI, and `RustROAD` post-route SPEF flow.
- **[Benchmarks](benchmarks.md)** — Full black-box benchmark receipts, capacitance/resistance parity tables, analytical physics verifications, and honest scope limits.

</div>
