//! NMrASTER Inference - Probabilistic assignment engine with soft clustering
//!
//! This crate provides the inference engine for NMR protein assignment using:
//! - **Soft clustering**: Peaks belong to clusters with probabilities, not hard assignments
//! - **Affinity matrices**: Track relationships between peaks and peak dimensions
//! - **Dilution correction**: Properly handle multiple observations of same atom
//! - **Bidirectional discovery**: Backbone and sidechain experiments contribute equally
//!
//! # Architecture
//!
//! The inference process consists of several stages:
//!
//! 1. **Peak Graph Construction**: Load all peaks, compute affinities
//! 2. **Cluster Initialization**: Form proto-spin-systems using various strategies
//! 3. **Belief Propagation**: Iteratively update cluster memberships
//! 4. **Tolerance Annealing**: Progressive tightening of matching criteria
//! 5. **Assignment Extraction**: Map clusters to sequence positions
//!
//! # Example
//!
//! ```no_run
//! use nmraster_inference::peak_graph::{PeakGraphBuilder, InitializationStrategy};
//! use std::collections::HashMap;
//!
//! # fn example() -> Result<(), Box<dyn std::error::Error>> {
//! // Load peaks from experiments
//! let mut peaks_by_exp = HashMap::new();
//! // peaks_by_exp.insert("HSQC", hsqc_peaks);
//! // peaks_by_exp.insert("HNCA", hnca_peaks);
//!
//! // Load experiment definitions
//! let experiments = HashMap::new();
//!
//! // Build peak graph with soft clustering
//! let builder = PeakGraphBuilder::new()
//!     .with_strategy(InitializationStrategy::ConnectedComponents);
//!
//! let peak_graph = builder.build(
//!     peaks_by_exp,
//!     &experiments,
//!     "MQIFVKTLTG..."  // Protein sequence
//! )?;
//!
//! println!("Formed {} clusters from {} peaks",
//!     peak_graph.n_clusters(),
//!     peak_graph.n_peaks()
//! );
//! # Ok(())
//! # }
//! ```
//!
//! # Modules
//!
//! - [`peak_graph`]: Core data structures for soft clustering
//! - [`factor_graph`]: Factor graph for belief propagation
//! - [`bp`]: Belief propagation engine
//! - [`annealing`]: Tolerance annealing for progressive refinement

pub mod peak_graph;
pub mod factor_graph;
pub mod bp;
pub mod annealing;
