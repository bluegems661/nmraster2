//! Error types for I/O operations

use std::io;
use thiserror::Error;

/// Errors that can occur during I/O operations
#[derive(Error, Debug)]
pub enum IoError {
    /// File system I/O error
    #[error("I/O error: {0}")]
    Io(#[from] io::Error),

    /// NEF parsing error
    #[error("NEF parsing error: {0}")]
    NefParse(String),

    /// Missing required data
    #[error("Missing required data: {0}")]
    MissingData(String),

    /// Invalid format
    #[error("Invalid format: {0}")]
    InvalidFormat(String),

    /// Validation error
    #[error("Validation error: {0}")]
    Validation(String),
}

/// Result type for I/O operations
pub type IoResult<T> = Result<T, IoError>;
