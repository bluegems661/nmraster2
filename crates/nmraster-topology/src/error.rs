//! Error types for topology operations

use thiserror::Error;

/// Errors that can occur when working with topology data
#[derive(Error, Debug)]
pub enum TopologyError {
    /// Error reading topology file
    #[error("Failed to read topology file: {0}")]
    IoError(#[from] std::io::Error),

    /// Error parsing TOML
    #[error("Failed to parse TOML: {0}")]
    TomlError(#[from] toml::de::Error),

    /// Invalid amino acid code
    #[error("Invalid amino acid code: {0}")]
    InvalidAminoAcid(String),

    /// Invalid element
    #[error("Invalid element: {0}")]
    InvalidElement(String),

    /// Invalid hybridization
    #[error("Invalid hybridization: {0}")]
    InvalidHybridization(String),

    /// Missing required field
    #[error("Missing required field: {0}")]
    MissingField(String),

    /// Topology file not found for amino acid
    #[error("Topology file not found for amino acid: {0}")]
    NotFound(String),
}

/// Result type for topology operations
pub type TopologyResult<T> = Result<T, TopologyError>;
