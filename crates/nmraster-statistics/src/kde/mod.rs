//! Kernel Density Estimation (KDE) Engine
//!
//! Implements Kernel Density Estimation for chemical shift probability distributions.
//! This is the core statistical engine of NMrASTER.
//!
//! **CRITICAL**: All chemical shift knowledge flows through KDEs (Principle 1).
//! No hardcoded chemical shift ranges are allowed.
//!
//! # Architecture
//!
//! The KDE engine provides three main components:
//!
//! 1. **Bandwidth Selection**: Silverman's rule of thumb for automatic bandwidth
//! 2. **Univariate KDE**: 1D probability density estimation for individual atoms
//! 3. **Multivariate KDE**: Joint probability density over multiple atoms with marginalization
//!
//! # Example: Training and Using KDEs
//!
//! ```no_run
//! use nmraster_statistics::kde::{UnivariateKDE, MultivariateKDE, TrainedKDE};
//! use nmraster_statistics::bmrb::ChemicalShiftStorage;
//! use nmraster_core::AminoAcid;
//! use std::collections::HashMap;
//!
//! # fn example() -> Result<(), Box<dyn std::error::Error>> {
//! // Load BMRB data
//! let storage = ChemicalShiftStorage::new("data/bmrb/processed/chemical_shifts.parquet");
//!
//! // Train univariate KDE for ALA H shifts
//! let h_shifts = storage.query(AminoAcid::Ala, "H")?;
//! let h_kde = UnivariateKDE::train(h_shifts);
//!
//! // Evaluate probability density
//! let density = h_kde.pdf(8.1);
//! println!("P(H = 8.1 | ALA) = {}", density);
//!
//! // Train multivariate KDE for joint (H, N, CA) distribution
//! let mut shifts_per_atom = HashMap::new();
//! shifts_per_atom.insert("H".to_string(), storage.query(AminoAcid::Ala, "H")?);
//! shifts_per_atom.insert("N".to_string(), storage.query(AminoAcid::Ala, "N")?);
//! shifts_per_atom.insert("CA".to_string(), storage.query(AminoAcid::Ala, "CA")?);
//!
//! let multi_kde = MultivariateKDE::train(shifts_per_atom);
//!
//! // Evaluate joint probability
//! let mut point = HashMap::new();
//! point.insert("H".to_string(), 8.1);
//! point.insert("N".to_string(), 123.0);
//! point.insert("CA".to_string(), 52.5);
//! let joint_density = multi_kde.pdf(&point);
//!
//! // Marginalize over missing atoms (e.g., only H and N observed)
//! let mut observed = HashMap::new();
//! observed.insert("H".to_string(), 8.1);
//! observed.insert("N".to_string(), 123.0);
//! let marginal_density = multi_kde.marginal_pdf(&observed);
//! # Ok(())
//! # }
//! ```
//!
//! # Saving and Loading Models
//!
//! ```no_run
//! use nmraster_statistics::kde::{TrainedKDE, KDELibrary};
//! use nmraster_core::AminoAcid;
//! # use std::collections::HashMap;
//!
//! # fn example() -> Result<(), Box<dyn std::error::Error>> {
//! // ... train univariate_kdes and multivariate_kde ...
//! # let univariate_kdes = HashMap::new();
//! # let multivariate_kde = nmraster_statistics::kde::MultivariateKDE::train(HashMap::new());
//!
//! // Save trained model
//! let model = TrainedKDE::new(
//!     AminoAcid::Ala,
//!     univariate_kdes,
//!     multivariate_kde,
//!     "BMRB 2026".to_string()
//! );
//! model.save("models/ALA.kde")?;
//!
//! // Load entire library
//! let library = KDELibrary::load_from_directory("models/")?;
//! let ala_model = library.get(AminoAcid::Ala)?;
//! # Ok(())
//! # }
//! ```

pub mod bandwidth;
pub mod kernel;
pub mod univariate;
pub mod multivariate;
pub mod storage;

pub use bandwidth::{silverman_bandwidth, silverman_bandwidth_multivariate};
pub use kernel::{gaussian_kernel, log_gaussian_kernel};
pub use univariate::UnivariateKDE;
pub use multivariate::MultivariateKDE;
pub use storage::{TrainedKDE, KDELibrary, KDEMetadata, StorageError};
