//! Peak Graph with Soft Clustering
//!
//! This module implements the unified peak graph approach where all peaks from
//! all experiments are treated as observations, and spin systems emerge through
//! soft clustering during belief propagation.
//!
//! # Key Concepts
//!
//! ## Soft Clustering
//! Instead of hard H-N grouping, peaks are assigned to clusters with probabilities.
//! A peak can belong to multiple clusters with different membership probabilities.
//!
//! ## Affinity Matrices
//! Two types of affinity capture relationships between peaks:
//! - **ss_affinity**: Probability that two peaks belong to same spin system
//! - **atom_affinity**: Probability that two peak dimensions represent same atom
//!
//! ## Dilution Correction
//! When multiple peaks observe the same atom, we compute a consensus shift
//! with proper weighting and uncertainty quantification.
//!
//! ## Bidirectional Discovery
//! Backbone (HNCA, HNCACB) and sidechain (HCCH-TOCSY, CC(CO)NH) experiments
//! contribute equally. Clusters can seed from either backbone or sidechain peaks.
//!
//! # Example
//!
//! ```no_run
//! use nmraster_inference::peak_graph::{PeakGraph, PeakGraphBuilder};
//! use nmraster_core::Peak;
//! use nmraster_experiments::ExperimentDefinition;
//! use std::collections::HashMap;
//!
//! # fn example() -> Result<(), String> {
//! // Load peaks from multiple experiments
//! let mut peaks_by_exp = HashMap::new();
//! // peaks_by_exp.insert("HSQC".to_string(), hsqc_peaks);
//! // peaks_by_exp.insert("HNCA".to_string(), hnca_peaks);
//!
//! // Load experiment definitions
//! let experiments: HashMap<String, ExperimentDefinition> = HashMap::new();
//!
//! // Build peak graph with soft clustering
//! let builder = PeakGraphBuilder::new();
//! let peak_graph = builder.build(peaks_by_exp, &experiments, "MQIFVKTLTG")?;
//!
//! // Access clusters (proto-spin-systems)
//! for (cluster_id, cluster) in &peak_graph.clusters {
//!     println!("Cluster {} has {} peaks", cluster_id.0, cluster.member_peaks.len());
//!     println!("Inferred shifts: {:?}", cluster.inferred_shifts);
//! }
//! # Ok(())
//! # }
//! ```

pub mod types;
pub mod affinity;
pub mod cluster;
pub mod consensus;
pub mod builder;

pub use types::{PeakGraph, ClusterId, PeakDimension};
pub use cluster::SpinSystemCluster;
pub use consensus::ConsensusShift;
pub use builder::{PeakGraphBuilder, InitializationStrategy};
pub use affinity::{AffinityMatrix, ToleranceSet, apply_soft_memberships, ClusterCentroid};
