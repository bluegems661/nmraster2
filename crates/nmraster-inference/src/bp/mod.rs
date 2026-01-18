//! Belief Propagation Engine for NMR Assignment
//!
//! This module implements the **sum-product belief propagation algorithm** for
//! probabilistic inference over the factor graph. The BP engine iteratively
//! refines cluster-to-residue assignments until convergence.
//!
//! # Algorithm Overview
//!
//! Belief propagation works by passing **messages** between variables and factors:
//!
//! 1. **Variable → Factor**: Each cluster sends its belief (cavity distribution) to connected factors
//! 2. **Factor → Variable**: Each factor sends constraint information back to variables
//! 3. **Iterate**: Repeat until messages stabilize (convergence)
//! 4. **Marginals**: Compute final probabilities by combining all messages
//!
//! # Example
//!
//! ```no_run
//! use nmraster_inference::bp::BeliefPropagationEngine;
//! use nmraster_inference::factor_graph::AssignmentFactorGraph;
//!
//! # fn example(factor_graph: AssignmentFactorGraph) -> Result<(), String> {
//! // Create BP engine
//! let mut engine = BeliefPropagationEngine::new(factor_graph)
//!     .with_max_iterations(100)
//!     .with_damping(0.5);
//!
//! // Run belief propagation
//! let result = engine.run()?;
//!
//! println!("Converged: {}", result.converged);
//! println!("Iterations: {}", result.iterations);
//!
//! // Access assignments
//! for (cluster_id, residue_id) in &result.assignments {
//!     println!("Cluster {} → Residue {}", cluster_id.0, residue_id.0);
//! }
//! # Ok(())
//! # }
//! ```
//!
//! # Numerical Stability
//!
//! The implementation uses several techniques for numerical stability:
//! - **Log-space arithmetic**: All probabilities stored as log(p)
//! - **Log-sum-exp trick**: Prevents overflow in normalization
//! - **Message damping**: Prevents oscillation
//! - **Epsilon floor**: Avoids exact zeros

pub mod engine;
pub mod variable_to_factor;
pub mod factor_to_variable;
pub mod convergence;

pub use engine::{BeliefPropagationEngine, BPResult};
pub use convergence::ConvergenceChecker;
