//! NMrASTER Statistics - Chemical shift statistics
//!
//! This crate provides:
//! - BMRB data pipeline for downloading and processing statistics
//! - Kernel Density Estimate (KDE) engine
//! - Joint KDE for spin system typing
//! - KDE-derived tolerance calculations
//!
//! CRITICAL: All chemical shift knowledge flows through this crate.
//! NO HARDCODED RANGES anywhere in the system.
//!
//! # Phase 2: BMRB Data Pipeline
//!
//! The BMRB pipeline downloads chemical shift data from the Biological
//! Magnetic Resonance Bank, applies quality filters, and stores the data
//! in efficient Parquet format for KDE training.
//!
//! # Example: Complete Pipeline
//!
//! ```no_run
//! use nmraster_statistics::bmrb::{BMRBDownloader, ChemicalShiftFilter, ChemicalShiftStorage};
//! use nmraster_statistics::kde::{UnivariateKDE, MultivariateKDE, TrainedKDE};
//! use nmraster_core::AminoAcid;
//! use std::collections::HashMap;
//!
//! # async fn example() -> Result<(), Box<dyn std::error::Error>> {
//! // 1. Download chemical shifts from BMRB
//! let downloader = BMRBDownloader::new("data/bmrb");
//! let entries = downloader.download_test_set().await?;
//!
//! // 2. Apply quality filters
//! let filter = ChemicalShiftFilter::default();
//! let filtered = filter.filter(entries);
//!
//! // 3. Store for KDE training
//! let storage = ChemicalShiftStorage::new("data/bmrb/processed/chemical_shifts.parquet");
//! storage.write_parquet(&filtered)?;
//!
//! // 4. Train KDE for amino acid typing
//! let h_shifts = storage.query(AminoAcid::Ala, "H")?;
//! let n_shifts = storage.query(AminoAcid::Ala, "N")?;
//!
//! let h_kde = UnivariateKDE::train(h_shifts);
//!
//! let mut multi_data = HashMap::new();
//! multi_data.insert("H".to_string(), storage.query(AminoAcid::Ala, "H")?);
//! multi_data.insert("N".to_string(), storage.query(AminoAcid::Ala, "N")?);
//! let multi_kde = MultivariateKDE::train(multi_data);
//!
//! // 5. Evaluate probability density
//! let density = h_kde.pdf(8.1);
//! println!("P(H=8.1 | ALA) = {}", density);
//! # Ok(())
//! # }
//! ```

pub mod bmrb;
pub mod kde;
pub mod typing;
