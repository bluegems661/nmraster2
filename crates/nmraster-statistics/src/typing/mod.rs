//! Spin system typing using joint KDE distributions
//!
//! This module provides amino acid typing for NMR spin systems based on
//! observed chemical shifts. The typing uses trained multivariate KDE models
//! to compute P(amino_acid | shifts) via Bayesian inference.
//!
//! # Algorithm
//!
//! For each amino acid type:
//! 1. Evaluate P(shifts | AA) using multivariate KDE with marginalization for missing atoms
//! 2. Apply Bayesian prior: P(AA) from sequence amino acid counts
//! 3. Compute posterior: P(AA | shifts) ∝ P(shifts | AA) × P(AA)
//! 4. Normalize probabilities to sum to 1.0
//!
//! # Example
//!
//! ```no_run
//! use nmraster_statistics::typing::SpinSystemTyper;
//! use nmraster_statistics::kde::KDELibrary;
//! use nmraster_core::{SpinSystem, SpinSystemId, AminoAcid};
//! use std::collections::HashMap;
//!
//! # fn example() -> Result<(), Box<dyn std::error::Error>> {
//! // Load trained KDE models
//! let library = KDELibrary::load_from_directory("models/")?;
//! let typer = SpinSystemTyper::new(library);
//!
//! // Create a spin system with observed shifts
//! let spin_system = SpinSystem::new(SpinSystemId::new(1), 8.45, 120.3);
//! // ... add intra shifts ...
//!
//! // Prepare sequence counts (Bayesian prior)
//! let mut sequence_counts = HashMap::new();
//! sequence_counts.insert(AminoAcid::Ala, 10);
//! sequence_counts.insert(AminoAcid::Phe, 5);
//! // ... etc
//!
//! // Type the spin system
//! let probabilities = typer.type_spin_system(&spin_system, &sequence_counts);
//!
//! // Get most probable amino acid
//! let (best_aa, best_prob) = probabilities
//!     .iter()
//!     .max_by(|a, b| a.1.partial_cmp(b.1).unwrap())
//!     .unwrap();
//! println!("Most probable: {} ({:.2}%)", best_aa, best_prob * 100.0);
//! # Ok(())
//! # }
//! ```
//!
//! # Missing Atoms
//!
//! The typer automatically handles missing atoms through marginalization.
//! For example, if a spin system only has H and N shifts but the KDE
//! was trained on (H, N, CA, CB), the marginal_pdf() method will
//! integrate over the missing CA and CB dimensions.
//!
//! # Special Cases
//!
//! - **Glycine**: Has no CB atom, so CB shifts are automatically excluded
//! - **Proline**: Has no amide H, handled via marginalization if H is missing
//! - **Minimal data**: Even with just H-N, typing will attempt to discriminate

pub mod typer;

pub use typer::{SpinSystemTyper, TypingError};
