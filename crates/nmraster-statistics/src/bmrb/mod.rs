//! BMRB Data Pipeline
//!
//! Downloads, parses, filters, and stores chemical shift statistics from the
//! Biological Magnetic Resonance Bank (BMRB) database.
//!
//! # Architecture
//!
//! The pipeline follows this flow:
//! 1. **Download**: Fetch chemical shifts from BMRB (via Python/PyNMRSTAR)
//! 2. **Parse**: Load data from intermediate format (CSV/Parquet)
//! 3. **Filter**: Apply quality filters (pH, temperature, outliers)
//! 4. **Store**: Save to efficient Parquet format for KDE training
//!
//! # Example
//!
//! ```no_run
//! use nmraster_statistics::bmrb::{BMRBDownloader, ChemicalShiftFilter, ChemicalShiftStorage};
//!
//! # async fn example() -> Result<(), Box<dyn std::error::Error>> {
//! // Download chemical shifts
//! let downloader = BMRBDownloader::new("data/bmrb");
//! let entries = downloader.download_test_set().await?;
//!
//! // Apply quality filters
//! let filter = ChemicalShiftFilter::default();
//! let filtered = filter.filter(entries);
//!
//! // Store for KDE training
//! let storage = ChemicalShiftStorage::new("data/bmrb/processed/chemical_shifts.parquet");
//! storage.write_parquet(&filtered)?;
//! # Ok(())
//! # }
//! ```

mod types;
mod downloader;
mod filter;
mod storage;

pub use types::{ChemicalShiftEntry, DownloadFilters, BMRBStatistics, Nucleus};
pub use downloader::BMRBDownloader;
pub use filter::ChemicalShiftFilter;
pub use storage::ChemicalShiftStorage;
