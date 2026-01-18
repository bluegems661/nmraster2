//! Factor Graph for NMR Assignment
//!
//! This module implements a factor graph for probabilistic NMR resonance assignment.
//! Unlike traditional assignment approaches, our factor graph operates on **soft clusters**
//! (proto-spin-systems) from the peak graph, allowing probabilistic reasoning over
//! ambiguous cluster-to-residue assignments.
//!
//! # Architecture
//!
//! The factor graph represents the assignment problem as:
//! - **Variables**: Cluster → Residue assignments (which residue does each cluster represent?)
//! - **Factors**: Probabilistic constraints connecting variables
//!
//! ## Factor Types
//!
//! 1. **TypeLikelihood**: P(amino_acid | chemical_shifts) from KDE typing
//! 2. **SequentialConnectivity**: Link strength between adjacent clusters
//! 3. **PositionUniqueness**: Each residue assigned at most once
//! 4. **TypeCount**: Match amino acid composition of sequence
//!
//! # Example
//!
//! ```no_run
//! use nmraster_inference::factor_graph::{AssignmentFactorGraph, FactorGraphBuilder};
//! use nmraster_inference::peak_graph::PeakGraph;
//! use nmraster_statistics::typing::SpinSystemTyper;
//! use nmraster_statistics::kde::KDELibrary;
//!
//! # fn example(peak_graph: PeakGraph) -> Result<(), String> {
//! // Create typer and builder
//! let kde_lib = KDELibrary::new();
//! let typer = SpinSystemTyper::new(kde_lib);
//! let builder = FactorGraphBuilder::new(typer);
//!
//! // Build factor graph from peak graph
//! let factor_graph = builder.build(&peak_graph)?;
//!
//! // Access variables (cluster assignments)
//! for (cluster_id, variable) in &factor_graph.variables {
//!     println!("Cluster {} can be assigned to {} positions",
//!         cluster_id.0,
//!         variable.possible_positions.len()
//!     );
//! }
//!
//! // Access factors
//! println!("Factor graph has {} factors", factor_graph.factors.len());
//! # Ok(())
//! # }
//! ```

pub mod types;
pub mod message;
pub mod graph;
pub mod builder;

pub use types::{Variable, Factor, FactorId};
pub use message::Message;
pub use graph::AssignmentFactorGraph;
pub use builder::FactorGraphBuilder;
