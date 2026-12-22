# CLI & Integration Guide

`RustRCX` exposes a single static binary (`rustrcx`) for standalone GDSII extraction, 3D field solving, and agent automation, and integrates natively into both **`RustLayout`** and **`RustROAD`**.

## 1. Standalone `rustrcx` CLI

Build the release binary with Rust `1.100+`:

```sh
cargo build --release -p rustrcx-cli
```

Global options accepted before or after any subcommand:

- `--device <auto|cpu|gpu|metal|cuda>` (default: `auto`, honoring `$RUSTEDA_DEVICE`): selects CPU or Apple Metal GPU for 3D-FD multi-RHS PCG (`2.0×` vs 12T CPU on 112k-grid 16-net solves) and 3D-BEM batched matvec (`1.42×` vs 12T CPU on 2,016 panels). Under `auto`, unavailable GPUs or runtime failures fall back safely to CPU.
- `--threads <N>` (`0` = all logical cores, default: all logical cores).
- `--format <text|json>` (and `--json` alias), `-q`/`--quiet`, `-v`/`--verbose` (prints device-selection diagnostics on stderr), `-V`/`--version`.

### `rustrcx extract-gds`

Reads GDSII or `.gds.gz`, derives device and conductor geometry, and resolves physical connectivity. It can also compute parasitics, reduce the RC network, and export SPICE, SPEF, or an overlay. When `--check-frequency-range` is passed and admittance error exceeds `--check-max-relative-error`, `extract-gds` exits non-zero.

```sh
rustrcx [--device auto|cpu|gpu|metal|cuda] [--threads 0] [--format text|json] extract-gds <GDS_PATH> \
  --pdk <sky130A|ihp-sg13g2|gf180mcuD> \
  --corner <min|nom|max> \
  [--cell <TOP_CELL>] \
  --engine <2.5d|3d-fd|3d-bem|hybrid> \
  [--mode <devices|c|cc|r|rc|rcc>] [--hierarchical] \
  [--port-labels <auto|top>] [--strict-ports] [--expected-ports <A,B,...>] \
  [--magic-tech <PATH_TO_EXTRACT_TECH>] \
  [--exclusion-markers <ignore|tie|ports>] \
  [--exclusion-marker-layer <L/D[:layer1,layer2]>]... \
  [--cut <CELL[=PREFIX]>]... \
  [--exclude-net <GLOB>]... \
  [--min-coupling-ff <FF>] \
  [--reduce <none|floating|ticer>] [--reduce-tau <SECONDS>] \
  [--check-frequency-range <START_HZ,STOP_HZ>] [--check-max-relative-error <ERR>] \
  [--out-spice <OUT.spice>] [--out-spef <OUT.spef>] [--out-overlay <OUT.json>] \
  [--json]
```

#### Common Examples

```sh
# Standard-cell full RCC extraction with SPICE + IEEE 1481 SPEF + JSON summary
rustrcx extract-gds sg13g2_stdcell.gds \
  --cell sg13g2_inv_1 --pdk ihp-sg13g2 --corner nom \
  --engine 2.5d --mode rcc \
  --out-spice inv1.spice --out-spef inv1.spef --json

# 3D layered-dielectric Laplace + TICER reduction + 1 MHz–10 GHz Y(jw) verification
rustrcx extract-gds sg13g2_stdcell.gds \
  --cell sg13g2_inv_1 --pdk ihp-sg13g2 \
  --engine 3d-fd --mode rcc \
  --reduce ticer --reduce-tau 1e-12 \
  --check-frequency-range 1e6,1e10

# Multi-corner sweep (min / nom / max) with live Magic extract tech override
for c in min nom max; do
  rustrcx extract-gds sky130_fd_sc_hd.gds \
    --cell sky130_fd_sc_hd__dfxtp_1 --pdk sky130A --corner "$c" \
    --magic-tech sky130A-extract.tech --out-spef "dfxtp_${c}.spef"
done

# Macro extraction blackboxing SRAM subcells & excluding power rails from substrate R/C
rustrcx extract-gds chip.gds --pdk ihp-sg13g2 \
  --cut "RM_IHPSG13_*=XSRAM" --exclude-net "VDD*" --exclude-net "VSS*" \
  --out-spice chip_pex.spice
```

#### Strict ports

By default a layout without labels still produces a netlist. For signoff, `--strict-ports` requires at least one labelled external port. `--expected-ports D,G,S,B` (which implies `--strict-ports`) requires every listed port; the SPICE header then carries exactly that list, in that order and spelling. If a port is missing, the command exits with code `2` before it writes any output. Both options also work without `--out-spice` and with `--hierarchical`, where they apply to the top cell.

#### Cut cells

`--cut` leaves matching cells out of the extraction and emits an `X` call for each instance. The JSON field `cut_report` shows how the remaining layout meets them:

| Field | Meaning |
| :--- | :--- |
| `excluded_shapes` | Shapes inside the cut cells that were not extracted. |
| `overlapping_shapes` | Extracted conductor rectangles that overlap a cut cell: inside the bounds of its conductors, on a layer the cell itself uses, and outside its labelled pin shapes. A rectangle counts once, however many cut cells it crosses. |
| `instances[].overlaps` | The same overlap for one instance, by layer: number of `shapes`, `area_dbu2` and `bbox`. |
| `instances[].pin_contact_dbu2` | Area where extracted metal lies on the cell's labelled pin shapes. A lead that ends on its pin belongs here and is not an overlap. |
| `warnings` | Overlaps, unconnected pins, and extracted metal above or below the cell on layers it does not use. Coupling from that metal to the cell is not extracted. Text mode prints the first 20 on stderr. |

If the cut cell has its own model, for example from an EM solver, an `overlapping_shapes` value above zero means that part of its metal may be counted twice, or that a lead runs through it. Overlap between two cut cells is not checked.

#### Hierarchical extraction

```sh
rustrcx --threads 4 extract-gds chip.gds \
  --hierarchical --pdk ihp-sg13g2 --out-spice chip.cdl --json
```

Hierarchical extraction defaults to `--mode devices`. It caches channel geometry by master, stitches conductors in design coordinates, and promotes changed devices to the scope that owns the interacting masks. The SPICE writer emits `.subckt` definitions and `X` calls with the resolved port bindings. Use an explicit RC mode to solve assembled-layout parasitics with the 2.5D engine. Hierarchical export accepts complete GDS cell geometry and unreduced parasitics.

Rust callers can use `rustrcx_gds::extract_gds_hierarchical` with a parsed `GdsLibrary` and `HierarchicalConfig`. The result exposes the physical netlist in `flattened`. Device and net coordinates are available through `ExtractedDevices::at_dbu` and `ExtractedNet::at_dbu`.

For routed DEF data, `rustrcx_solver::calibrate_def_tech` fits a bound `RcTech` against 3D finite-difference coupons. Supply its fitted technology and crossover fringe terms to `rustrcx_core::extract::extract_cpu_calibrated`. Calibrate each process corner independently.

### Phase 6A release gates

```sh
cargo test -p rustrcx-core --release --test def_extraction -- \
  --ignored --exact routed_def_release_gate --nocapture
cargo test -p rustrcx-core --release --test def_extraction -- \
  --exact fitted_corners_match_held_out_3d_fd_nets_and_are_monotone --nocapture
RUSTRCX_IHP_PDK=/path/to/ihp-sg13g2 \
  cargo test -p rustrcx-gds --release --test sram_gate -- \
  --ignored --exact real_ihp_sram_gate --nocapture
```

The DEF timing gate takes routed geometry through the production extraction IR and hashes its SPEF. The field gate compares held-out nets on IHP Metal1 through Metal4. The SRAM gate uses the installed dual-port macro and counts MOSFET fingers from the matching foundry CDL. Timing and RSS gates measure fresh processes.

### `rustrcx solve3d`

Computes the full $N \times N$ 3D Maxwell capacitance matrix on any GDS cell using either the native 3D layered-dielectric finite-volume Laplace solver (`3d-fd`) or the 3D Hess-Smith BEM solver (`3d-bem`):

```sh
rustrcx solve3d sg13g2_stdcell.gds \
  --cell sg13g2_inv_1 --pdk ihp-sg13g2 \
  --engine 3d-fd --h-min 0.05 --max-axis 72 --json
```

### `rustrcx inspect-region` & `rustrcx list-cells`

Fast bounding-box inspection emitting `rustrcx.overlay.v1` JSON for AI agents and layout viewers:

```sh
rustrcx list-cells design.gds --json
rustrcx inspect-region design.gds --pdk sky130A --bbox 0,0,10000,10000 --max-hotspots 64
```

---

## 2. `RustLayout` Integration (`.gds`, `.gds.gz`, `.oas`, `.rlay`)

`RustLayout` embeds `RustRCX` directly over its in-memory hierarchical `LayoutDb` via `rustlayout_app::pex::flatten_layout_db`, eliminating disk re-parsing and bringing full parasitic extraction to **OASIS (`.oas`)** and zero-copy **`.rlay`** caches as well as GDSII.

### Headless `rustlayout pex` CLI

```sh
# Auto-detect PDK from GDS/OASIS/.rlay layers and extract directly
rustlayout pex chip.oas --top my_cell --pdk auto --engine 2.5d --mode rcc \
  --out-spice my_cell.spice --out-spef my_cell.spef --out-overlay overlay.json

# Extract only a zoomed DBU viewport region
rustlayout pex chip.rlay --bbox 10000,20000,50000,60000 --engine hybrid --json
```

### Interactive Signal Forge v2 Workbench (`Parasitics` Tab)

Launch `rustlayout view chip.gds` and switch to the right-side **Parasitics** dock tab (also toggleable under `Window -> Parasitics (RustRCX)`):

1. Select **PDK** (`auto`, `sky130A`, `ihp-sg13g2`, `gf180mcuD`), **Corner** (`min`, `nom`, `max`), **Engine** (`2.5D+FVM`, `3D-FD`, `3D-BEM`, `Hybrid`), and **Mode** (`C`, `CC`, `R`, `RC`, `RCC`).
2. Click **Extract Top Cell** or **Extract Viewport** to run `RustRCX` directly on the loaded `LayoutDb`.
3. Filter extracted nets by name and click any **Net** row or **Coupling Hotspot** entry to zoom the 272–289 FPS GPU viewport straight to the exact DBU bounding box with a live copper/mint highlight overlay.

---

## 3. `RustROAD` Post-Route Integration

`RustROAD` links directly to `rustrcx-core` and `rustrcx-formats`:

- `rustroad-core` implements `rustrcx_core::PassiveInstanceSource` via a zero-copy adapter over `InstanceObstacles`, delegating post-route 2.5D strip extraction cleanly to `rustrcx_core::extract::extract_cpu_ref`.
- `rustroad-formats` re-exports `rustrcx_formats::spef::*` for deterministic parallel streamed IEEE 1481 SPEF generation consumed by `RustSTA`.
