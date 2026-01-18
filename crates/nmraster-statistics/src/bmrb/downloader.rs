//! BMRB data downloader
//!
//! Downloads chemical shift data from BMRB using Python/PyNMRSTAR

use super::types::{ChemicalShiftEntry, DownloadFilters};
use std::path::{Path, PathBuf};
use std::process::Command;
use thiserror::Error;

#[derive(Debug, Error)]
pub enum DownloadError {
    #[error("Python script failed: {0}")]
    PythonError(String),

    #[error("IO error: {0}")]
    Io(#[from] std::io::Error),

    #[error("Parquet error: {0}")]
    Parquet(#[from] parquet::errors::ParquetError),

    #[error("Arrow error: {0}")]
    Arrow(#[from] arrow::error::ArrowError),

    #[error("Missing Python dependencies (pynmrstar, pandas, pyarrow)")]
    MissingDependencies,
}

pub type Result<T> = std::result::Result<T, DownloadError>;

/// Downloads chemical shift data from BMRB
///
/// # Example
///
/// ```no_run
/// use nmraster_statistics::bmrb::BMRBDownloader;
///
/// # async fn example() -> Result<(), Box<dyn std::error::Error>> {
/// let downloader = BMRBDownloader::new("data/bmrb");
///
/// // Download specific entries
/// let entries = downloader.download_entries(&["15000", "15153"]).await?;
/// println!("Downloaded {} chemical shifts", entries.len());
///
/// // Or download test set
/// let entries = downloader.download_test_set().await?;
/// # Ok(())
/// # }
/// ```
pub struct BMRBDownloader {
    cache_dir: PathBuf,
    python_script: PathBuf,
    filters: DownloadFilters,
}

impl BMRBDownloader {
    /// Create a new downloader
    ///
    /// # Arguments
    ///
    /// * `cache_dir` - Directory to store downloaded data
    pub fn new<P: AsRef<Path>>(cache_dir: P) -> Self {
        let cache_dir = cache_dir.as_ref().to_path_buf();
        let python_script = PathBuf::from("scripts/download_bmrb.py");

        Self {
            cache_dir,
            python_script,
            filters: DownloadFilters::default(),
        }
    }

    /// Set download filters
    pub fn with_filters(mut self, filters: DownloadFilters) -> Self {
        self.filters = filters;
        self
    }

    /// Download chemical shifts for specific BMRB entry IDs
    ///
    /// # Arguments
    ///
    /// * `entry_ids` - List of BMRB entry IDs (e.g., ["15000", "15153"])
    pub async fn download_entries(&self, entry_ids: &[&str]) -> Result<Vec<ChemicalShiftEntry>> {
        // Ensure cache directory exists
        std::fs::create_dir_all(&self.cache_dir)?;

        let output_path = self.cache_dir.join("raw_download.parquet");

        // Build Python command
        let mut cmd = Command::new("python3");
        cmd.arg(&self.python_script)
            .arg(&output_path)
            .arg("--entry-ids")
            .args(entry_ids);

        // Execute Python script
        let output = cmd.output()?;

        if !output.status.success() {
            let stderr = String::from_utf8_lossy(&output.stderr);
            return Err(DownloadError::PythonError(stderr.to_string()));
        }

        // Load Parquet file
        self.load_parquet(&output_path)
    }

    /// Download a test set of common proteins (ubiquitin, GB1, Protein G)
    pub async fn download_test_set(&self) -> Result<Vec<ChemicalShiftEntry>> {
        self.download_entries(&["15000", "15153", "15357"]).await
    }

    /// Download all protein entries (SLOW! May take hours)
    ///
    /// Consider using `download_entries()` with specific IDs instead.
    pub async fn download_all(&self) -> Result<Vec<ChemicalShiftEntry>> {
        // Ensure cache directory exists
        std::fs::create_dir_all(&self.cache_dir)?;

        let output_path = self.cache_dir.join("raw_download.parquet");

        // Build Python command with --all flag
        let mut cmd = Command::new("python3");
        cmd.arg(&self.python_script)
            .arg(&output_path)
            .arg("--all");

        // Execute Python script
        let output = cmd.output()?;

        if !output.status.success() {
            let stderr = String::from_utf8_lossy(&output.stderr);
            return Err(DownloadError::PythonError(stderr.to_string()));
        }

        // Load Parquet file
        self.load_parquet(&output_path)
    }

    /// Load chemical shifts from a Parquet file
    fn load_parquet(&self, path: &Path) -> Result<Vec<ChemicalShiftEntry>> {
        use arrow::array::{Array, Float64Array, Int32Array, StringArray};
        use arrow::record_batch::RecordBatch;
        use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
        use std::fs::File;

        let file = File::open(path)?;
        let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
        let reader = builder.build()?;

        let mut entries = Vec::new();

        for batch_result in reader {
            let batch: RecordBatch = batch_result?;
            let num_rows = batch.num_rows();

            // Extract columns
            let bmrb_ids = batch
                .column_by_name("bmrb_id")
                .ok_or_else(|| DownloadError::PythonError("Missing column: bmrb_id".into()))?
                .as_any()
                .downcast_ref::<StringArray>()
                .ok_or_else(|| DownloadError::PythonError("Invalid type for bmrb_id".into()))?;

            let seq_ids = batch
                .column_by_name("residue_seq_id")
                .ok_or_else(|| DownloadError::PythonError("Missing column: residue_seq_id".into()))?
                .as_any()
                .downcast_ref::<Int32Array>()
                .ok_or_else(|| DownloadError::PythonError("Invalid type for residue_seq_id".into()))?;

            let residue_types = batch
                .column_by_name("residue_type")
                .ok_or_else(|| DownloadError::PythonError("Missing column: residue_type".into()))?
                .as_any()
                .downcast_ref::<StringArray>()
                .ok_or_else(|| DownloadError::PythonError("Invalid type for residue_type".into()))?;

            let atom_names = batch
                .column_by_name("atom_name")
                .ok_or_else(|| DownloadError::PythonError("Missing column: atom_name".into()))?
                .as_any()
                .downcast_ref::<StringArray>()
                .ok_or_else(|| DownloadError::PythonError("Invalid type for atom_name".into()))?;

            let atom_types = batch
                .column_by_name("atom_type")
                .ok_or_else(|| DownloadError::PythonError("Missing column: atom_type".into()))?
                .as_any()
                .downcast_ref::<StringArray>()
                .ok_or_else(|| DownloadError::PythonError("Invalid type for atom_type".into()))?;

            let shift_values = batch
                .column_by_name("shift_value")
                .ok_or_else(|| DownloadError::PythonError("Missing column: shift_value".into()))?
                .as_any()
                .downcast_ref::<Float64Array>()
                .ok_or_else(|| DownloadError::PythonError("Invalid type for shift_value".into()))?;

            // Parse each row
            for i in 0..num_rows {
                if bmrb_ids.is_null(i) || seq_ids.is_null(i) || residue_types.is_null(i)
                    || atom_names.is_null(i) || atom_types.is_null(i) || shift_values.is_null(i) {
                    continue;
                }

                let bmrb_id = bmrb_ids.value(i).to_string();
                let residue_seq_id = seq_ids.value(i);
                let residue_type_str = residue_types.value(i);
                let atom_name_str = atom_names.value(i);
                let atom_type_str = atom_types.value(i);
                let shift_value = shift_values.value(i);

                // Parse amino acid type
                let residue_type = match nmraster_core::AminoAcid::from_three_letter(residue_type_str) {
                    Ok(aa) => aa,
                    Err(_) => {
                        eprintln!("Warning: Unknown amino acid: {}", residue_type_str);
                        continue;
                    }
                };

                // Parse nucleus
                let atom_type = match atom_type_str {
                    "H" => super::types::Nucleus::H,
                    "N" => super::types::Nucleus::N,
                    "C" => super::types::Nucleus::C,
                    _ => {
                        eprintln!("Warning: Unknown atom type: {}", atom_type_str);
                        continue;
                    }
                };

                entries.push(ChemicalShiftEntry {
                    bmrb_id,
                    residue_seq_id,
                    residue_type,
                    atom_name: nmraster_core::AtomName::parse(atom_name_str),
                    atom_type,
                    shift_value,
                    shift_error: None,  // TODO: Parse from Parquet
                    ph: None,           // TODO: Parse from Parquet
                    temperature: None,  // TODO: Parse from Parquet
                    pressure: None,     // TODO: Parse from Parquet
                    citation: None,     // TODO: Parse from Parquet
                });
            }
        }

        Ok(entries)
    }

    /// Check if Python dependencies are installed
    pub fn check_dependencies() -> Result<()> {
        let output = Command::new("python3")
            .arg("-c")
            .arg("import pynmrstar, pandas, pyarrow")
            .output()?;

        if !output.status.success() {
            Err(DownloadError::MissingDependencies)
        } else {
            Ok(())
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_check_dependencies() {
        // This test will fail if Python dependencies aren't installed
        // That's OK - it's informative
        match BMRBDownloader::check_dependencies() {
            Ok(_) => println!("Python dependencies available"),
            Err(e) => println!("Python dependencies missing: {}", e),
        }
    }

    #[tokio::test]
    async fn test_downloader_creation() {
        let downloader = BMRBDownloader::new("data/test");
        assert!(downloader.cache_dir.ends_with("data/test"));
    }
}
