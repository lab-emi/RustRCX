//! Clean-room pure-Rust parasitic RC extraction core for RustEDA.
//!
//! Provides exact integer-DBU geometry primitives, neutral physical routing
//! and virtual-instance IR, the bounded deterministic 2.5D strip RC extractor
//! used by `RustROAD`, and a fast local-region arbitrary-rectangle inspector
//! used by `RustLayout`.

pub mod error;
pub mod extract;
pub mod geom;
pub mod ir;
pub mod local;
pub mod memory;

pub use error::{Error, Result};
pub use geom::{Orientation, Rect, transform_rect};
pub use ir::PassiveInstanceSource;
