//! Deterministic parasitic output formats for `RustRCX`:
//! - IEEE 1481 detailed SPEF ([`spef`])
//! - SPICE PEX subcircuits ([`spice`])
//! - Structured JSON reports & `RustLayout` spatial overlays ([`overlay`])

pub mod overlay;
pub mod spef;
pub mod spice;
