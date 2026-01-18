//! Error types for experiment operations

use thiserror::Error;

/// Errors that can occur when working with experiment definitions
#[derive(Error, Debug)]
pub enum ExperimentError {
    /// Error reading experiment file
    #[error("Failed to read experiment file: {0}")]
    IoError(#[from] std::io::Error),

    /// Error parsing TOML
    #[error("Failed to parse TOML: {0}")]
    TomlError(#[from] toml::de::Error),

    /// Invalid nucleus specification
    #[error("Invalid nucleus: {0}")]
    InvalidNucleus(String),

    /// Invalid transfer type
    #[error("Invalid transfer type: {0}")]
    InvalidTransferType(String),

    /// Invalid residue offset
    #[error("Invalid residue offset: {0}")]
    InvalidResidueOffset(String),

    /// Invalid labeling scheme
    #[error("Invalid labeling scheme: {0}")]
    InvalidLabelingScheme(String),

    /// Experiment file not found
    #[error("Experiment not found: {0}")]
    NotFound(String),

    /// Invalid dimension specification
    #[error("Invalid dimension: {0}")]
    InvalidDimension(String),

    /// Missing required field
    #[error("Missing required field: {0}")]
    MissingField(String),
}

/// Result type for experiment operations
pub type ExperimentResult<T> = Result<T, ExperimentError>;
