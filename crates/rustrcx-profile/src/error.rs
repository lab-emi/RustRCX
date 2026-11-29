//! Error types for `rustrcx-profile`.

use std::io;
use thiserror::Error;

/// Errors raised while parsing or building RC profiles and process stacks.
#[derive(Debug, Error)]
pub enum ProfileError {
    /// Malformed or inconsistent PDK data file or profile schema.
    #[error("RC_PROFILE: {0}")]
    Invalid(String),
    /// Configured file-size budget exceeded.
    #[error("BUDGET_EXCEEDED: {0}")]
    Budget(String),
    /// Filesystem I/O error.
    #[error("IO_ERROR: {0}")]
    Io(#[from] io::Error),
    /// JSON serialization/deserialization error.
    #[error("JSON_ERROR: {0}")]
    Json(#[from] serde_json::Error),
}

/// Convenience result alias for `rustrcx-profile`.
pub type Result<T> = std::result::Result<T, ProfileError>;
