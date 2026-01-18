//! NMrASTER Topology - Amino acid topology definitions
//!
//! This crate provides comprehensive topology information for all 20 standard amino acids,
//! including atomic connectivity, bond types, hybridization states, and chi angle definitions.
//! All data follows the NEF (NMR Exchange Format) atom naming conventions.
//!
//! # Features
//!
//! - **Complete NEF atom naming** - Standard names for all 20 amino acids
//! - **Topology graph structure** - Atom connectivity and bond relationships
//! - **Stereochemistry support** - Handles stereospecific, non-stereospecific, and degenerate naming
//! - **Chi angle definitions** - Sidechain torsion angle specifications
//! - **TOML-based definitions** - Easy to modify topology data without code changes
//! - **Special case handling** - Glycine (prochiral HA), Proline (no amide H), aromatic rings
//!
//! # Quick Start
//!
//! ## Loading Topologies from TOML Files
//!
//! ```no_run
//! use nmraster_topology::{load_topology, load_all_topologies};
//! use nmraster_core::AminoAcid;
//!
//! // Load a specific amino acid
//! let ala = load_topology(AminoAcid::Ala, "data/topology").unwrap();
//! println!("Alanine has {} atoms and {} bonds",
//!     ala.atom_count(), ala.bond_count());
//!
//! // Load all 20 amino acids at once
//! let topologies = load_all_topologies("data/topology").unwrap();
//! println!("Loaded {} amino acid topologies", topologies.len());
//! ```
//!
//! ## Querying Topology Information
//!
//! ```
//! use nmraster_topology::{load_topology_from_str, AminoAcidTopology};
//! use nmraster_core::{AminoAcid, AtomName};
//!
//! # let toml_str = r#"
//! # [amino_acid]
//! # code = "ALA"
//! # three_letter = "Ala"
//! # one_letter = "A"
//! # [[atoms]]
//! # name = "N"
//! # element = "N"
//! # [[atoms]]
//! # name = "CA"
//! # element = "C"
//! # [[atoms]]
//! # name = "C"
//! # element = "C"
//! # [[atoms]]
//! # name = "O"
//! # element = "O"
//! # [[atoms]]
//! # name = "CB"
//! # element = "C"
//! # [[bonds]]
//! # atom1 = "N"
//! # atom2 = "CA"
//! # [[bonds]]
//! # atom1 = "CA"
//! # atom2 = "C"
//! # [[bonds]]
//! # atom1 = "C"
//! # atom2 = "O"
//! # [[bonds]]
//! # atom1 = "CA"
//! # atom2 = "CB"
//! # "#;
//! let topo = load_topology_from_str(toml_str).unwrap();
//!
//! // Check if atoms exist
//! assert!(topo.get_atom(&AtomName::CA).is_some());
//! assert!(topo.get_atom(&AtomName::cb()).is_some());
//!
//! // Check connectivity
//! assert!(topo.is_bonded(&AtomName::N, &AtomName::CA));
//! assert!(topo.is_bonded(&AtomName::CA, &AtomName::cb()));
//!
//! // Get backbone vs sidechain
//! let backbone = topo.get_backbone_atoms();
//! let sidechain = topo.get_sidechain_atoms();
//! println!("Backbone atoms: {}, Sidechain atoms: {}",
//!     backbone.len(), sidechain.len());
//! ```
//!
//! ## Working with Degenerate Hydrogens
//!
//! ```
//! # use nmraster_topology::load_topology_from_str;
//! # use nmraster_core::AtomName;
//! # let toml_str = r#"
//! # [amino_acid]
//! # code = "ALA"
//! # three_letter = "Ala"
//! # one_letter = "A"
//! # [[atoms]]
//! # name = "CB"
//! # element = "C"
//! # [[atoms]]
//! # name = "HB%"
//! # element = "H"
//! # attached_to = "CB"
//! # equivalent_group = "HB"
//! # multiplicity = 3
//! # equivalent_atoms = ["HB1", "HB2", "HB3"]
//! # "#;
//! let topo = load_topology_from_str(toml_str).unwrap();
//!
//! // Expand degenerate methyl hydrogens
//! let hb_atoms = topo.expand_degenerate(&AtomName::parse("HB%"));
//! assert_eq!(hb_atoms.len(), 3);
//! assert!(hb_atoms.contains(&AtomName::parse("HB1")));
//! assert!(hb_atoms.contains(&AtomName::parse("HB2")));
//! assert!(hb_atoms.contains(&AtomName::parse("HB3")));
//! ```
//!
//! ## Special Cases
//!
//! ### Glycine - Prochiral HA Protons
//!
//! Glycine has no sidechain (no CB) and two prochiral HA protons:
//!
//! ```no_run
//! # use nmraster_topology::load_topology;
//! # use nmraster_core::{AminoAcid, AtomName};
//! let gly = load_topology(AminoAcid::Gly, "data/topology").unwrap();
//!
//! assert!(gly.get_atom(&AtomName::cb()).is_none()); // No CB
//! assert!(gly.get_atom(&AtomName::parse("HA2")).is_some()); // Prochiral HA2
//! assert!(gly.get_atom(&AtomName::parse("HA3")).is_some()); // Prochiral HA3
//! ```
//!
//! ### Proline - Cyclic Structure, No Amide Proton
//!
//! Proline has no amide H and a cyclic sidechain:
//!
//! ```no_run
//! # use nmraster_topology::load_topology;
//! # use nmraster_core::{AminoAcid, AtomName};
//! let pro = load_topology(AminoAcid::Pro, "data/topology").unwrap();
//!
//! assert!(pro.get_atom(&AtomName::H).is_none()); // No amide H
//! assert!(pro.is_bonded(&AtomName::parse("CD"), &AtomName::N)); // Ring closure
//! ```
//!
//! # TOML Topology File Format
//!
//! Topology files are defined in TOML format:
//!
//! ```toml
//! [amino_acid]
//! code = "ALA"
//! three_letter = "Ala"
//! one_letter = "A"
//!
//! [[atoms]]
//! name = "N"
//! element = "N"
//! hybridization = "sp2"
//!
//! [[atoms]]
//! name = "H"
//! element = "H"
//! attached_to = "N"
//!
//! [[atoms]]
//! name = "CA"
//! element = "C"
//! hybridization = "sp3"
//!
//! [[atoms]]
//! name = "CB"
//! element = "C"
//! hybridization = "sp3"
//!
//! [[atoms]]
//! name = "HB%"
//! element = "H"
//! attached_to = "CB"
//! equivalent_group = "HB"
//! multiplicity = 3
//! equivalent_atoms = ["HB1", "HB2", "HB3"]
//!
//! [[bonds]]
//! atom1 = "N"
//! atom2 = "CA"
//!
//! [[bonds]]
//! atom1 = "CA"
//! atom2 = "CB"
//!
//! [[chi_angles]]
//! name = "chi1"
//! atoms = ["N", "CA", "CB", "CG"]
//! ```
//!
//! # Design Philosophy
//!
//! This crate follows the NMrASTER principle of **data-driven definitions**. All topology
//! information is stored in TOML files, making it easy to:
//!
//! - **Validate** - All 20 amino acids thoroughly tested
//! - **Modify** - Update atom names or connectivity without code changes
//! - **Extend** - Add new residues (modified amino acids, ligands)
//! - **Audit** - Human-readable format for scientific review
//!
//! The topology system handles the full complexity of NMR atom naming:
//! - Stereospecific assignments (HB2 vs HB3)
//! - Non-stereospecific assignments (HB*)
//! - Degenerate groups (methyl HB%)
//! - Aromatic ring systems (Phe, Tyr, Trp)
//! - Charged sidechains (Lys, Arg, Asp, Glu)

mod atom_definition;
mod error;
mod loader;
mod topology;
mod types;

pub use atom_definition::{AtomDefinition, Bond, ChiAngle};
pub use error::{TopologyError, TopologyResult};
pub use loader::{load_all_topologies, load_topology, load_topology_from_path, load_topology_from_str};
pub use topology::AminoAcidTopology;
pub use types::{Element, Hybridization};
