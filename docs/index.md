---
title: RustRCX — Pure-Rust 2.5D/3D Parasitic Extraction & Field Solvers
description: Clean-room pure-Rust parasitic RC extraction engine (OpenRCX, Magic, and KPEX alternative) with 42.5 ms 53k-wire DEF extraction, 0.173 s hierarchical 30.8k-FET SRAM device extraction, native 3D FD/BEM solvers, 2D FVM, and TICER.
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
    <strong>21–80× / 115–263×</strong>
    <span>Faster standard-cell extraction vs Magic 8.3.703 &amp; KPEX 0.10.0 (5.0–14.3 ms · 8–20 MiB)</span>
  </div>
  <div>
    <strong>42.5 ms</strong>
    <span>53k-wire synthetic routed DEF track-sweepline extraction at 4T (82.2 MiB RSS · bit-exact 1/2/4T)</span>
  </div>
  <div>
    <strong>8.6–10.7×</strong>
    <span>Full-chip 88k–190k-FET IHP GDS device ext + LVS in 2.55–6.38 s vs official KLayout full LVS on identical GDS (27.3–55.0 s, 0% GPU)</span>
  </div>
  <div>
    <strong>0.173 s</strong>
    <span>Hierarchical device-only 30.8k-FET SRAM extraction at 4T (159.0 MiB RSS; 6.18 s flat 2.5D+FVM vs 36.28 s Magic)</span>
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

    Built-in graded 3D layered-dielectric Finite-Volume Laplace solver (`fd3d`, **2.0×** vs 12T / **8.5×** vs 1T CPU on Apple Metal) and Hess-Smith rectangular-panel Boundary Element Method (`bem3d`, **1.42×** vs 12T CPU on Metal; 2026-12-07 archive) with automatic `--device auto` selection and safe CPU fallback — zero external FasterCap or C++ FFI dependencies.

    [3D Field Solvers →](solvers.md#3-native-3d-electrostatic-field-solvers)

- **TICER &amp; Y(jω) Verification**

    O(N) degree-guarded Sheehan TICER RC reduction preserving every port/device pin, DC resistance, and total capacitance, verified by multi-frequency complex Schur-complement Y(jω) sweeps (`≤ 1%` up to 10 GHz).

    [Reduction &amp; Verification →](solvers.md#4-ticer-reduction-admittance-verification)

- **Shared Across RustEDA**

    Zero-copy `PassiveInstanceSource` strip extraction + streamed IEEE 1481 SPEF in **RustROAD**, plus zero-reparse `LayoutDb` PEX CLI (`rustlayout pex`) and interactive click-to-zoom **Parasitics** panel in **RustLayout**.

    [CLI &amp; Integration →](cli.md)

</div>

## Verified Performance Highlights

Black-box same-host comparisons against **Magic 8.3.703** and **KPEX 0.10.0** on official foundry GDSII layouts (Apple M6, 12 cores, 32 GiB RAM, macOS 27.3, 2026-12-22); full receipts in [results.json](benchmarks/results.json). All 2.5D DEF/GDS extraction runs **100% CPU (`0% GPU`)**; large 3D-FD & 3D-BEM solves can engage Apple M6 Metal GPU:

| Benchmark (PDK / Cell) | RustRCX 2.5D+FVM (CPU, 0% GPU) | RustRCX 3D-BEM | Magic 8.3.703 | KPEX 0.10.0 (2.5D) | Speedup (vs Magic / KPEX) |
| --- | ---: | ---: | ---: | ---: | --- |
| `ihp-sg13g2` / `sg13g2_inv_1` | **5.2 ms** (8.4 MiB) | **10.0 ms** | 200.3 ms (60.6 MiB) | 1,325.0 ms (407.1 MiB) | **38.5× / 254.8×** |
| `ihp-sg13g2` / `sg13g2_nand2_1` | **5.0 ms** (8.7 MiB) | **14.1 ms** | 195.0 ms (60.7 MiB) | 1,313.5 ms (405.9 MiB) | **39.1× / 263.2×** |
| `ihp-sg13g2` / `sg13g2_dfrbp_1` (34 FETs) | **9.1 ms** (10.1 MiB) | — | 194.8 ms (60.8 MiB) | 2,044.9 ms (407.0 MiB) | **21.3× / 223.7×** |
| `sky130A` / `sky130_fd_sc_hd__inv_1` | **9.6 ms** (18.1 MiB) | **14.7 ms** | 773.4 ms (92.3 MiB) | 1,106.4 ms (383.3 MiB) | **80.4× / 115.0×** |
| `sky130A` / `sky130_fd_sc_hd__dfxtp_1` (24 FETs) | **14.3 ms** (19.5 MiB) | — | 774.3 ms (92.4 MiB) | 1,714.6 ms (383.6 MiB) | **54.2× / 120.1×** |
| `gf180mcuD` / `gf180mcu_fd_sc_mcu7t5v0__inv_1` | **9.7 ms** (10.5 MiB) | **13.8 ms** | 407.3 ms (74.1 MiB) | *LVS error* | **42.2× / —** |
| `ihp-sg13g2` / `RM_IHPSG13_2P_64x22_c2` (30,764 FETs) | **6.18 s** flat (313.7k R) | — | 36.28 s (hier. C) | **&gt; 90 s timeout** | **5.9× / &gt; 14×** |
| Full-chip IHP GDS LVS ext (`sha256` / `picorv32` / `aes`, 88k–190k FETs) | **2.55 / 5.11 / 6.38 s** (incl. LVS) | — | — | Official KL full LVS same GDS `27.3 / 46.1 / 55.0 s` | **8.6×–10.7×** (`6.8×–8.7×` vs OSS GDS) |

## Documentation Map

- **[Architecture](architecture.md)** — Six-crate topology, shared submodule boundaries (`RustROAD` & `RustLayout`), and core geometry/extraction data structures.
- **[Solvers &amp; PDKs](solvers.md)** — Physics equations for 2.5D shielding, 2D FVM Schur complement, 3D FD layered-dielectric Laplace, 3D BEM Hess-Smith integrals, TICER, and SKY130A / IHP SG13G2 / GF180MCU D multi-corner stacks.
- **[CLI &amp; Integration](cli.md)** — Complete command reference for `rustrcx`, `rustlayout pex`, `RustLayout` interactive GUI, and `RustROAD` post-route SPEF flow.
- **[Benchmarks](benchmarks.md)** — Full black-box benchmark receipts, capacitance/resistance parity tables, analytical physics verifications, and honest scope limits.

</div>
