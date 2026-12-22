//! Full GDSII/OASIS physical parasitic extraction engine for `RustRCX`:
//! - Clean-room GDSII (`.gds` / `.gds.gz`) reader & flattener (`--cut` blackboxing)
//! - Exact integer-DBU 2D polygon boolean algebra & exposed boundary-edge extraction
//! - Parallel spatial-sweep connectivity, label attachment, and exclusion markers
//! - Clean-room MOSFET / MIM capacitor / poly resistor device recognition
//! - Multi-layer shielded arbitrary-polygon 2.5D capacitance extraction
//! - 2D Finite-Volume Method (FVM) arbitrary-polygon sheet-resistance solver

mod bulk;
pub mod connectivity;
pub mod devices;
pub mod error;
pub mod fvm_res;
pub mod gds_reader;
pub mod hierarchy;
pub mod pex25d;
pub mod pipeline;
pub mod poly;
mod spatial;

pub use bulk::{BulkCheckIssue, BulkCheckKind};
pub use connectivity::{
    ConductorShape, ConnectedLayout, ExclusionLayerRule, ExclusionMode, ExtractedNet,
    PortLabelMode, ViaConnection, extract_connectivity,
};
pub use devices::{DeviceTerminal, ExtractedDevices, extract_devices};
pub use error::{GdsError, Result};
pub use fvm_res::{
    ExtractedRcNetwork, IslandTerminal, RcCapEdge, RcNodeInfo, RcResEdge,
    build_distributed_rc_network, solve_island_resistance,
};
pub use gds_reader::{
    CutInstance, CutRule, FlattenedLayout, GdsCell, GdsLabel, GdsLibrary, GdsRef, Transform,
    encode_gds_bytes, parse_gds_bytes, read_gds_file,
};
pub use hierarchy::{
    CellTemplate, HierarchicalConfig, HierarchicalExtractionResult, HierarchyStats, ResourceLimits,
    extract_gds_file_hierarchical, extract_gds_hierarchical,
};
pub use pex25d::{Cap25dResult, extract_cap_25d};
pub use pipeline::{
    CutInstanceReport, CutOverlapReport, CutPinReport, CutReport, GdsExtractConfig,
    GdsExtractionResult, extract_flattened_layout, extract_gds_file,
};
pub use poly::{
    BoundaryEdge, EdgeDir, exposed_boundary_edges, intersect_rects, path_to_rects,
    polygon_to_rects, subtract_rect_sets, union_rects,
};
