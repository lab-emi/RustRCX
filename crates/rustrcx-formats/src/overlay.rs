//! Structured JSON report (`rustrcx.extract.v1`) and interactive spatial
//! parasitic overlay (`rustrcx.overlay.v1`) consumed by `RustLayout` and AI agents.

use rustrcx_core::geom::Rect;
use rustrcx_core::local::CouplingHotspot;
use serde::{Deserialize, Serialize};

/// Schema identifier for the `RustLayout` parasitic overlay.
pub const OVERLAY_SCHEMA: &str = "rustrcx.overlay.v1";

/// Schema identifier for the structured extraction report.
pub const EXTRACT_REPORT_SCHEMA: &str = "rustrcx.extract.v1";

/// Per-net parasitic summary in [`ParasiticOverlay`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct OverlayNetSummary {
    pub net_id: u32,
    pub name: String,
    pub bbox: Rect,
    pub ground_ff: f64,
    pub coupling_ff: f64,
    pub total_ff: f64,
    pub resistance_ohm: f64,
    pub device_pins: usize,
    pub shapes: usize,
}

/// Interactive parasitic overlay serialized between `RustRCX` and `RustLayout`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ParasiticOverlay {
    pub schema: String,
    pub cell: String,
    pub pdk: String,
    pub corner: String,
    pub engine: String,
    pub dbu_per_um: f64,
    pub total_ground_ff: f64,
    pub total_coupling_ff: f64,
    pub total_resistance_ohm: f64,
    pub device_count: usize,
    pub nets: Vec<OverlayNetSummary>,
    pub hotspots: Vec<CouplingHotspot>,
}
