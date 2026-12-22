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

## Scope

<!-- facts:RustRCX -->
The RC profiles depend on particular technology files. Compare source hashes before using a profile with another installation. Review error against a reference network for the same geometry and layer stack.
<!-- /facts:RustRCX -->

Check the process stack and compare representative nets with a field solver.

## Quick start

Build the command-line tool from a recursive checkout and inspect its
supported options before selecting a backend or process.

```sh
cargo build --locked --release --bin rustrcx
target/release/rustrcx --help
```

## Documentation

- [CLI guide](docs/cli.md)
- [Solvers](docs/solvers.md)
- [Benchmarks](docs/benchmarks.md)

## Acknowledgments

Magic, OpenRCX and KLayout PEX provide distinct external extraction paths. Report the exact reference used in each test.

## License

See the [Apache license](LICENSE), [project notice](NOTICE) and
[third-party notices](THIRD_PARTY_NOTICES.md).
