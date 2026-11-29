//! Error and result types for `rustrcx-core`.

use std::io;
use thiserror::Error;

/// Core extraction error type.
#[derive(Debug, Error)]
pub enum Error {
    /// Invalid geometry, technology profile, or connectivity input.
    #[error("INVALID_DESIGN: {0}")]
    Invalid(String),
    /// Configured memory, shape, node, element, or work budget exceeded.
    #[error("BUDGET_EXCEEDED: {0}")]
    Budget(String),
    /// Filesystem I/O failure.
    #[error("IO_ERROR: {0}")]
    Io(#[from] io::Error),
}

/// Convenience result alias for `rustrcx-core`.
pub type Result<T> = std::result::Result<T, Error>;
