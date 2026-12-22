<p align="center">
  <img src="docs/assets/rustrcx-wordmark.svg" alt="RustRCX" width="360">
</p>

# RustRCX

Parasitic extraction, implemented in Rust. Derive RC networks from DEF or GDS and export SPEF or SPICE.

[Documentation](docs/index.md) · [RustEDA](https://github.com/lab-emi/RustEDA) · [License](LICENSE)

<picture>
  <source media="(prefers-reduced-motion: reduce)" srcset="docs/assets/rustrcx-banner.svg">
  <img src="docs/assets/rustrcx-banner.gif" alt="RustRCX workflow for parasitic extraction" width="1200">
</picture>

## What it does

A layout shows where the conductors are. RustRCX estimates the resistances and
capacitances that connect them electrically. Use it after routing to investigate a
path that slowed down or a coupling problem between neighboring nets. The extractor
needs both geometry and a process profile describing the materials and layers.

## Try it

From this repository, use the pinned Rust toolchain. This command builds the CLI and
shows the available inputs without installing a PDK.

```console
$ cargo run --locked --release --bin rustrcx -- extract-gds --help
```

Inspect the options for selecting the top cell, layer mapping and extraction
profile. Use `list-cells` to identify the hierarchy before extracting a region. A
small routed net with a known length and one layer change makes a useful starting
case.

## Use it with other tools

Read GDS or use the suite's routed design path. Export a parasitic network for SPICE
simulation or annotate timing with SPEF. Confirm names, reference conductors,
coupling policy and units before importing the network. A simulator can accept an
electrically plausible network that was attached to the wrong pin.

## How it is checked

Start with isolated wires and parallel plates where you can predict the direction of
a change. Increase spacing and inspect the coupling term. Compare a small region
with a field solver using identical boundaries. Record the original profile digest
and source technology revision with the result.

See the [CLI guide](docs/cli.md) for details.

## Results

<!-- facts:RustRCX -->
The RC profiles depend on particular technology files. Compare source hashes before using a profile with another installation. Review error against a reference network for the same geometry and layer stack.
<!-- /facts:RustRCX -->

## Limits

A profile represents a particular stack. Changes in thickness, permittivity or via
geometry can invalidate a previous comparison. Review edge effects near a cropped
region and keep the return path intact. Estimates need separate validation for a
different process or frequency range.

## Acknowledgements

Magic, OpenRCX and KLayout PEX provide distinct external extraction paths. Report the exact reference used in each test.

## Contribute and license

Attach a small geometry, layer map, profile identifier and the expected units.
Explain how the reference network was produced. Sign off contributions with `git
commit -s`. See the [Apache license](LICENSE), [project notice](NOTICE) and
[third-party notices](THIRD_PARTY_NOTICES.md).
