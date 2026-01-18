//! NMrASTER Core - Core data structures for unified NMR assignment
//!
//! This crate provides the fundamental types for the NMrASTER platform:
//! - Type-safe identifiers (PeakId, SpinSystemId, ResidueId, ExperimentId)
//! - Amino acid and atom naming conventions
//! - Peak and spin system representations
//! - The central PeakGraph data structure

mod ids;
mod amino_acid;
mod atom_name;
mod peak;
mod spin_system;
mod sequential_link;
mod peak_graph;

pub use ids::{PeakId, SpinSystemId, ResidueId, ExperimentId};
pub use amino_acid::AminoAcid;
pub use atom_name::AtomName;
pub use peak::{Peak, ShiftObservation};
pub use spin_system::SpinSystem;
pub use sequential_link::{SequentialLink, AtomMatch};
pub use peak_graph::{PeakGraph, HNKey, ExperimentInfo};
