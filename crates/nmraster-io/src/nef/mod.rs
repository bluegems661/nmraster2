//! NEF (NMR Exchange Format) support
//!
//! This module provides reading and writing of NEF files, which use
//! STAR-like syntax (similar to mmCIF/NMR-STAR).
//!
//! # Format Overview
//!
//! NEF files contain:
//! - **Data blocks**: Top-level containers (must start with `data_nef_`)
//! - **Saveframes**: Named sections within data blocks (e.g., `save_nef_sequence`)
//! - **Tags**: Key-value pairs (e.g., `_nef_sequence.chain_code A`)
//! - **Loops**: Tables of data (e.g., peak lists, chemical shifts)
//!
//! # Example Structure
//!
//! ```text
//! data_nef_my_protein
//!
//! save_nef_molecular_system
//!     _nef_molecular_system.sf_category   nef_molecular_system
//!     _nef_molecular_system.sf_framecode  nef_molecular_system
//!
//!     loop_
//!         _nef_sequence.index
//!         _nef_sequence.chain_code
//!         _nef_sequence.sequence_code
//!         _nef_sequence.residue_name
//!         _nef_sequence.linking
//!
//!         1   A   1   MET   start
//!         2   A   2   GLN   middle
//!         ...
//!     stop_
//! save_
//! ```

pub mod parser;
pub mod types;
pub mod reader;
pub mod writer;

pub use parser::StarParser;
pub use types::{NefFile, NefSaveframe, NefLoop, NefTag};
pub use reader::NefReader;
pub use writer::NefWriter;
