//! NMrASTER Experiments - NMR experiment definitions and magnetization pathways
//!
//! This crate provides a comprehensive framework for defining NMR experiments using physical
//! descriptions rather than hardcoded logic. Each experiment is defined by its dimensions,
//! magnetization transfer pathways, and atom connectivity.
//!
//! # Features
//!
//! - **Physical dimension descriptors** - Define what each dimension measures (H, N, C, etc.)
//! - **Magnetization transfer pathways** - Track how magnetization flows through the spin system
//! - **Inter/intra residue specifications** - Distinguish same-residue vs sequential transfers
//! - **Sign patterns** - Support for HNCACB-type experiments with positive/negative peaks
//! - **Amino acid filtering** - Restrict experiments to applicable residue types
//! - **TOML-based experiment definitions** - Easy to add new experiments without code changes
//!
//! # Quick Start
//!
//! ## Loading Experiments from TOML Files
//!
//! ```no_run
//! use nmraster_experiments::{load_experiment, load_all_experiments};
//!
//! // Load a specific experiment by name
//! let hnca = load_experiment("hnca", "data/experiments").unwrap();
//! println!("Loaded: {} ({}D)", hnca.name, hnca.dimensionality());
//!
//! // Load all experiments from a directory
//! let experiments = load_all_experiments("data/experiments").unwrap();
//! println!("Found {} experiments", experiments.len());
//!
//! // Access experiment properties
//! for (name, exp) in &experiments {
//!     println!("{}: {} dimensions, requires {}",
//!         name, exp.dimensionality(), exp.minimum_labeling);
//! }
//! ```
//!
//! ## Creating Experiment Definitions Programmatically
//!
//! ```
//! use nmraster_experiments::{
//!     ExperimentDefinition, DimensionDescriptor, Nucleus,
//!     AtomSelector, ResidueOffset, LabelingScheme, SignPattern
//! };
//! use nmraster_core::AtomName;
//!
//! // Create a simple 2D HSQC experiment
//! let dimensions = vec![
//!     DimensionDescriptor::new(
//!         0,
//!         Nucleus::H,
//!         AtomSelector::Specific(vec![AtomName::H]),
//!         ResidueOffset::Intra,
//!     ),
//!     DimensionDescriptor::new(
//!         1,
//!         Nucleus::N,
//!         AtomSelector::Specific(vec![AtomName::N]),
//!         ResidueOffset::Intra,
//!     ),
//! ];
//!
//! let hsqc = ExperimentDefinition::new("HSQC", dimensions)
//!     .with_full_name("2D 15N-HSQC")
//!     .with_labeling(LabelingScheme::N15);
//!
//! assert_eq!(hsqc.dimensionality(), 2);
//! assert!(hsqc.has_intra_atoms());
//! assert!(!hsqc.has_inter_atoms());
//! ```
//!
//! ## Working with Sign Patterns (HNCACB)
//!
//! ```
//! use nmraster_experiments::{
//!     ExperimentDefinition, DimensionDescriptor, Nucleus,
//!     AtomSelector, ResidueOffset, SignPattern
//! };
//! use nmraster_core::AtomName;
//!
//! let dimensions = vec![
//!     DimensionDescriptor::new(0, Nucleus::H,
//!         AtomSelector::Specific(vec![AtomName::H]),
//!         ResidueOffset::Intra),
//!     DimensionDescriptor::new(1, Nucleus::N,
//!         AtomSelector::Specific(vec![AtomName::N]),
//!         ResidueOffset::Intra),
//!     DimensionDescriptor::new(2, Nucleus::C,
//!         AtomSelector::Specific(vec![AtomName::CA, AtomName::cb()]),
//!         ResidueOffset::Both { intra_weight: 0.6 }),
//! ];
//!
//! let sign_pattern = SignPattern::new(
//!     2,
//!     vec![AtomName::CA],      // CA peaks are positive
//!     vec![AtomName::cb()],    // CB peaks are negative
//! );
//!
//! let hncacb = ExperimentDefinition::new("HNCACB", dimensions)
//!     .with_sign_pattern(sign_pattern);
//!
//! // Check expected signs
//! assert_eq!(hncacb.get_sign(&AtomName::CA), Some(1));
//! assert_eq!(hncacb.get_sign(&AtomName::cb()), Some(-1));
//! ```
//!
//! # TOML Experiment File Format
//!
//! Experiments are defined in TOML files with the following structure:
//!
//! ```toml
//! [experiment]
//! name = "HNCA"
//! full_name = "3D HNCA"
//! minimum_labeling = "N15C13"
//!
//! [[dimensions]]
//! index = 0
//! nucleus = "H"
//! isotope = 1
//! atom_selection = { specific = ["H"] }
//! residue_offset = "intra"
//! transfer_type = "onebond"
//!
//! [[dimensions]]
//! index = 1
//! nucleus = "N"
//! isotope = 15
//! atom_selection = { specific = ["N"] }
//! residue_offset = "intra"
//! transfer_type = "onebond"
//!
//! [[dimensions]]
//! index = 2
//! nucleus = "C"
//! isotope = 13
//! atom_selection = { specific = ["CA"] }
//! residue_offset = { both = { intra_weight = 0.7 } }
//! transfer_type = "relay"
//!
//! [magnetization_pathway]
//! steps = ["H", "N", "CA", "N", "H"]
//! ```
//!
//! # Design Philosophy
//!
//! This crate follows the NMrASTER principle of **physics-based definitions** rather than
//! hardcoded logic. Each experiment explicitly declares:
//!
//! - What nuclei are observed in each dimension
//! - Whether transfers are intra-residue (same residue) or inter-residue (i → i-1)
//! - The relative intensities of intra vs inter peaks (for experiments observing both)
//! - Which atoms should appear positive vs negative (for sign discrimination)
//!
//! This approach makes the system **extensible** - new experiments can be added by creating
//! TOML files without modifying the core code.

mod definition;
mod error;
mod loader;
mod types;

pub use definition::{
    AminoAcidFilter, DimensionDescriptor, ExperimentDefinition, MagnetizationStep, SignPattern,
};
pub use error::{ExperimentError, ExperimentResult};
pub use loader::{
    load_all_experiments, load_experiment, load_experiment_from_path, load_experiment_from_str,
};
pub use types::{AtomSelector, LabelingScheme, Nucleus, ResidueOffset, TransferType};
