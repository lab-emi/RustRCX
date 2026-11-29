# RustRCX

**Clean-room, pure-Rust 2.5D & 3D parasitic extraction engine (`GDSII`/`OASIS`/routed nets -> SPICE, IEEE 1481 SPEF, and interactive `RustLayout` overlay) for `RustEDA`.**

- **Zero external runtime dependencies**: single static Rust binary (`edition = "2024"`, `rust-version = "1.100"`, `#![deny(unsafe_code)]`, `Apache-2.0`) — no Tcl, KLayout, Magic, or C++ FasterCap subprocesses required.
- **Shared across `RustEDA`**:
  - Used by **`RustROAD`** (`rustrcx-core` + `rustrcx-formats`) for deterministic post-route 2.5D strip RC extraction and streamed IEEE 1481 SPEF generation via a zero-copy `PassiveInstanceSource` adapter.
  - Used by **`RustLayout`** (`rustlayout pex` CLI + interactive `Parasitics` dock panel) directly over the in-memory `LayoutDb` (`.gds`, `.gds.gz`, `.oas`, `.rlay`) with zero disk re-parsing and click-to-zoom net/hotspot cross-probing.
- **Multi-engine solver hierarchy**:
  - **2.5D + 2D FVM (`--engine 2.5d`)**: multi-layer shielded arbitrary-polygon capacitance (area, perimeter, overlap, upper/lower sideoverlap, nearest-neighbor lateral sidewall with fringe screening, `DIAGUNDER`, via cap) + 2D Finite-Volume Schur-complement sheet resistance + parallel multi-cut via array clustering.
  - **Native 3D Layered-Dielectric Finite-Volume Laplace (`--engine 3d-fd`)**: geometrically graded 3D solver aligned to every conductor face and dielectric stratum (`< 1e-7 fF` Maxwell symmetry, `< 1e-6` vs analytical stacked-dielectric theory).
  - **Native 3D Boundary Element Method (`--engine 3d-bem`)**: Hess-Smith analytical rectangular panel integrals + method of images + preconditioned GMRES (`< 2%` vs classical unit-cube reference).
  - **Hybrid 2.5D/3D (`--engine hybrid`)** + **$O(N)$ TICER reduction (`--reduce ticer`)** + **Multi-frequency $Y(j\omega)$ Frobenius admittance verifier (`--check-frequency-range`)**.
- **Three open PDKs × three corners (`min`, `nom`, `max`)**: built-in foundry-calibrated stacks for **SKY130A**, **IHP SG13G2**, and **GF180MCU D**, plus dynamic overlays from Magic `.tech`, OpenRCX `.rules`, and Tech LEF.

## Quick Start

```bash
# Build release binary
cargo build --release

# Full GDSII parasitic extraction (2.5D + 2D FVM -> SPICE + SPEF + RustLayout overlay)
./target/release/rustrcx extract-gds path/to/design.gds \
  --cell sg13g2_inv_1 --pdk ihp-sg13g2 --corner nom \
  --engine 2.5d --mode rcc \
  --out-spice out.spice --out-spef out.spef --out-overlay overlay.json

# Native 3D layered-dielectric Laplace extraction + TICER reduction + 1 MHz–10 GHz Y(jw) verification
./target/release/rustrcx extract-gds path/to/design.gds \
  --cell sg13g2_inv_1 --pdk ihp-sg13g2 \
  --engine 3d-fd --mode rcc \
  --reduce ticer --reduce-tau 1e-12 \
  --check-frequency-range 1e6,1e10

# Standalone 3D Maxwell capacitance matrix solver (3D-FD or 3D-BEM)
./target/release/rustrcx solve3d path/to/design.gds --cell sg13g2_inv_1 --pdk ihp-sg13g2 --engine 3d-bem --json
```

## Head-to-Head Summary vs Magic 8.3.703 & KPEX 0.10.0

Measured on real open-PDK foundry GDSII cells and macros on Apple M6 (12 cores, 32 GiB RAM); full receipts in [benchmarks/results.json](benchmarks/results.json) and [docs/benchmarks.md](docs/benchmarks.md):

| Benchmark (PDK / Cell) | RustRCX 2.5D+FVM | Magic 8.3.703 | KPEX 0.10.0 (2.5D) | Speedup vs Magic / KPEX | Peak RAM (RCX / Magic / KPEX) |
| --- | ---: | ---: | ---: | --- | --- |
| **IHP SG13G2 `sg13g2_inv_1`** | **7.9 ms**¹ (3.4 ms int.) | 280.5 ms | 1,814.0 ms | **35× / 229×** | **6.1** / 62.5 / 408.3 MiB |
| **IHP SG13G2 `sg13g2_nand2_1`** | **8.8 ms** (2.6 ms int.) | 247.5 ms | 1,724.5 ms | **28× / 196×** | **6.3** / 62.6 / 407.6 MiB |
| **IHP SG13G2 `sg13g2_dfrbp_1`** (34 FETs) | **13.7 ms** (7.6 ms int.) | 248.5 ms | 2,687.2 ms | **18× / 196×** | **7.9** / 62.6 / 408.8 MiB |
| **SKY130A `sky130_fd_sc_hd__inv_1`** | **14.2 ms** (8.7 ms int.) | 979.3 ms | 1,481.8 ms | **69× / 104×** | **13.8** / 94.3 / 385.0 MiB |
| **SKY130A `sky130_fd_sc_hd__dfxtp_1`** (24 FETs) | **19.3 ms** (13.0 ms int.) | 977.4 ms | 2,208.2 ms | **51× / 114×** | **15.4** / 94.1 / 386.0 MiB |
| **GF180MCU D `gf180mcu_fd_sc_mcu7t5v0__inv_1`** | **12.4 ms** (6.4 ms int.) | 514.1 ms | *Error* (1,131 ms) | **41× / —** | **8.2** / 76.0 / 343.5 MiB |
| **IHP SG13G2 `rfcmim_30x15x10_full`** | **6.2 ms** (1.5 ms int.) | 465.8 ms | — | **75× / —** | **5.0** / 60.0 / — MiB |
| **IHP SG13G2 `RM_IHPSG13_2P_64x22_c2`** (30,764 FETs) | **7.61 s** (314.7k R) | 44.58 s (C-only) | **> 90 s timeout** | **5.9× / > 12×** | 1,099 / 186 / N/A MiB |

¹ Warmed 5-run median (`5.66–10.79 ms`, median `7.92 ms`); first uncached binary launch in `results.json` was `228.0 ms` wall (`3.44 ms` internal) due to macOS initial executable verification.

## Documentation

- [Architecture & Algorithms](docs/architecture.md)
- [Head-to-Head Benchmarks & Accuracy Verification](docs/benchmarks.md)
- [Benchmark Harness](benchmarks/bench_vs_magic_kpex.py) & [Raw JSON Receipt](benchmarks/results.json)
