//! Error types for `rustrcx-gds`.

use std::io;
use thiserror::Error;

/// Errors returned during GDSII/OASIS parsing, connectivity, or PEX extraction.
#[derive(Debug, Error)]
pub enum GdsError {
    /// Invalid or corrupt GDSII/OASIS stream or extraction configuration.
    #[error("INVALID_GDS: {0}")]
    Invalid(String),
    /// Cycle detected in `SREF`/`AREF` cell hierarchy.
    #[error("HIERARCHY_CYCLE: cell '{0}' references itself transitively")]
    HierarchyCycle(String),
    /// Requested top cell not found in library.
    #[error("CELL_NOT_FOUND: '{0}'")]
    CellNotFound(String),
    /// Configured shape, polygon, or memory budget exceeded.
    #[error("BUDGET_EXCEEDED: {0}")]
    Budget(String),
    /// Filesystem I/O failure.
    #[error("IO_ERROR: {0}")]
    Io(#[from] io::Error),
    /// Core extraction error.
    #[error(transparent)]
    Core(#[from] rustrcx_core::Error),
    /// Profile error.
    #[error(transparent)]
    Profile(#[from] rustrcx_profile::ProfileError),
}

/// Convenience result alias for `rustrcx-gds`.
pub type Result<T> = std::result::Result<T, GdsError>;
