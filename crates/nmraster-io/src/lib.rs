//! NMrASTER I/O - File format support
//!
//! This crate provides I/O support for common NMR file formats:
//! - **NEF (NMR Exchange Format)**: Read/write NEF files (STAR-like format)
//! - **Peak lists**: Support for Sparky, NMRPipe, CCPN formats
//! - **FASTA**: Read protein sequences
//!
//! # NEF Support
//!
//! NEF (NMR Exchange Format) is the standard format for exchanging NMR data between programs.
//! This module provides:
//! - Reading NEF files (STAR-like format)
//! - Extracting sequence from `nef_sequence` saveframes
//! - Reading peak lists from `nef_nmr_spectrum` saveframes
//! - Writing assignments to `nef_chemical_shift_list` saveframes
//!
//! ## Example: Reading a NEF file
//!
//! ```no_run
//! use nmraster_io::nef::NefFile;
//! use std::path::Path;
//!
//! # fn example() -> Result<(), Box<dyn std::error::Error>> {
//! let nef = NefFile::from_file(Path::new("protein.nef"))?;
//!
//! // Extract sequence
//! let sequence = nef.extract_sequence()?;
//! println!("Sequence: {}", sequence);
//!
//! // Extract peaks
//! let peaks = nef.extract_peaks()?;
//! println!("Found {} peaks", peaks.len());
//! # Ok(())
//! # }
//! ```
//!
//! # Peak List Formats
//!
//! This module supports reading peak lists from common NMR software:
//! - **Sparky** (.list): Simple whitespace-separated format
//! - **NMRPipe** (.tab): Tab-separated format from NMRDraw
//! - **CCPN** (.peaks): Analysis/CCPN format
//!
//! ## Example: Reading a Sparky peak list
//!
//! ```no_run
//! use nmraster_io::formats::SparkyReader;
//! use std::path::Path;
//!
//! # fn example() -> Result<(), Box<dyn std::error::Error>> {
//! let peak_list = SparkyReader::read_file(Path::new("hsqc.list"))?;
//! println!("Found {} peaks", peak_list.len());
//!
//! // Convert to Peak objects
//! let experiment_id = nmraster_core::ExperimentId::new(0);
//! let peaks = peak_list.to_peaks(experiment_id);
//! # Ok(())
//! # }
//! ```

pub mod nef;
pub mod formats;
pub mod error;

pub use error::IoError;
pub use nef::{NefFile, NefSaveframe};
pub use formats::{PeakList, PeakFormat, SparkyReader, NMRPipeReader, CCPNReader};
