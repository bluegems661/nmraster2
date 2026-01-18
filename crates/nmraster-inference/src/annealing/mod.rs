//! Coarse-to-fine tolerance annealing for robust assignment
//!
//! This module implements progressive tolerance refinement to handle chemical shift
//! uncertainties and measurement noise. The strategy is:
//!
//! 1. **Start loose**: Use broad tolerances (e.g., 3σ) to capture all plausible connections
//! 2. **Progressively tighten**: Gradually reduce tolerances through multiple stages
//! 3. **Run BP at each stage**: Refine assignments as tolerances become more restrictive
//! 4. **Extract final assignment**: Use tight tolerances for precise matching
//!
//! # Algorithm Overview
//!
//! ```text
//! for tolerance in [loose, medium, tight]:
//!     1. Recompute affinity matrices with current tolerance
//!     2. Rebuild peak graph clusters
//!     3. Construct factor graph from updated clusters
//!     4. Run belief propagation
//!     5. Extract marginals
//!
//! final_assignment = argmax(final_marginals)
//! ```
//!
//! # Example
//!
//! ```no_run
//! use nmraster_inference::annealing::{AnnealedAssignment, ToleranceSchedule};
//! use nmraster_inference::peak_graph::PeakGraph;
//! use nmraster_statistics::typing::SpinSystemTyper;
//! use nmraster_statistics::kde::KDELibrary;
//!
//! # fn example(peak_graph: PeakGraph) -> Result<(), String> {
//! // Create tolerance schedule
//! let schedule = ToleranceSchedule::default_nmr();  // 5 stages from loose to tight
//!
//! // Create spin system typer for amino acid typing
//! let kde_lib = KDELibrary::new();
//! let typer = SpinSystemTyper::new(kde_lib);
//!
//! // Run annealed assignment
//! let mut annealer = AnnealedAssignment::new(peak_graph, schedule, typer);
//! let result = annealer.run()?;
//!
//! println!("Final assignments:");
//! for (cluster_id, residue_id) in &result.final_assignments {
//!     println!("  Cluster {} → Residue {}", cluster_id.0, residue_id.0);
//! }
//! # Ok(())
//! # }
//! ```
//!
//! # Tolerance Annealing Strategy
//!
//! **Default NMR schedule** (5 stages):
//! - Stage 1: H ± 0.10 ppm, N/C ± 1.0 ppm (loose, ~3σ)
//! - Stage 2: H ± 0.07 ppm, N/C ± 0.7 ppm
//! - Stage 3: H ± 0.05 ppm, N/C ± 0.5 ppm (medium)
//! - Stage 4: H ± 0.04 ppm, N/C ± 0.4 ppm
//! - Stage 5: H ± 0.03 ppm, N/C ± 0.3 ppm (tight, ~1σ)
//!
//! # Why Annealing Works
//!
//! - **Robustness**: Loose tolerances prevent early rejection of correct assignments
//! - **Refinement**: Tight tolerances provide precise final matching
//! - **Disambiguation**: Progressive tightening breaks ambiguities gradually
//! - **Stability**: BP converges more reliably with smooth tolerance changes

pub mod schedule;
pub mod annealed_assignment;
pub mod extraction;

pub use schedule::ToleranceSchedule;
pub use annealed_assignment::{AnnealedAssignment, AnnealingResult, StageResult};
pub use extraction::extract_final_assignment;
