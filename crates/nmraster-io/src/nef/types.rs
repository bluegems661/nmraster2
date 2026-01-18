//! NEF data structures

use crate::error::{IoError, IoResult};
use nmraster_core::{AminoAcid, Peak, PeakId, ExperimentId};
use std::collections::HashMap;
use std::path::Path;

/// A complete NEF file
#[derive(Debug, Clone)]
pub struct NefFile {
    /// Data block name (e.g., "nef_my_protein")
    pub data_block_name: String,

    /// All saveframes in this file
    pub saveframes: Vec<NefSaveframe>,
}

impl NefFile {
    /// Create a new empty NEF file
    pub fn new(data_block_name: String) -> Self {
        Self {
            data_block_name,
            saveframes: Vec::new(),
        }
    }

    /// Read a NEF file from disk
    pub fn from_file(path: &Path) -> IoResult<Self> {
        crate::nef::reader::NefReader::read_file(path)
    }

    /// Write this NEF file to disk
    pub fn to_file(&self, path: &Path) -> IoResult<()> {
        crate::nef::writer::NefWriter::write_file(self, path)
    }

    /// Find a saveframe by category
    pub fn find_saveframe(&self, category: &str) -> Option<&NefSaveframe> {
        self.saveframes.iter().find(|sf| sf.category == category)
    }

    /// Find all saveframes with a given category
    pub fn find_saveframes(&self, category: &str) -> Vec<&NefSaveframe> {
        self.saveframes.iter()
            .filter(|sf| sf.category == category)
            .collect()
    }

    /// Extract protein sequence from nef_molecular_system saveframe
    pub fn extract_sequence(&self) -> IoResult<String> {
        let molsys = self.find_saveframe("nef_molecular_system")
            .ok_or_else(|| IoError::MissingData("nef_molecular_system saveframe not found".to_string()))?;

        // Find _nef_sequence loop
        let seq_loop = molsys.find_loop("_nef_sequence")
            .ok_or_else(|| IoError::MissingData("_nef_sequence loop not found".to_string()))?;

        // Get column indices
        let residue_name_col = seq_loop.get_column_index("residue_name")
            .ok_or_else(|| IoError::MissingData("residue_name column not found".to_string()))?;

        // Extract residue names and convert to string
        let mut sequence = String::new();
        for row in &seq_loop.rows {
            if let Some(res_name) = row.get(residue_name_col) {
                // Convert 3-letter code to 1-letter code
                if let Ok(aa) = AminoAcid::from_three_letter(res_name) {
                    sequence.push(aa.one_letter());
                } else {
                    // Unknown residue - use 'X'
                    sequence.push('X');
                }
            }
        }

        Ok(sequence)
    }

    /// Extract peaks from all nef_nmr_spectrum saveframes
    pub fn extract_peaks(&self) -> IoResult<Vec<Peak>> {
        let mut all_peaks = Vec::new();

        for (spectrum_idx, saveframe) in self.find_saveframes("nef_nmr_spectrum").iter().enumerate() {
            let spectrum_peaks = Self::extract_peaks_from_spectrum(saveframe, spectrum_idx)?;
            all_peaks.extend(spectrum_peaks);
        }

        Ok(all_peaks)
    }

    /// Extract peaks from a single spectrum saveframe
    fn extract_peaks_from_spectrum(saveframe: &NefSaveframe, spectrum_idx: usize) -> IoResult<Vec<Peak>> {
        // Find peak list loop
        let peak_loop = saveframe.find_loop("_nef_peak")
            .ok_or_else(|| IoError::MissingData(format!("_nef_peak loop not found in spectrum {}", saveframe.framecode)))?;

        // Determine number of dimensions from column names
        let mut n_dims = 0;
        for tag in &peak_loop.tags {
            if let Some(dim_str) = tag.strip_prefix("position_") {
                if let Ok(dim) = dim_str.parse::<usize>() {
                    n_dims = n_dims.max(dim);
                }
            }
        }

        if n_dims == 0 {
            return Err(IoError::InvalidFormat("No position columns found in peak list".to_string()));
        }

        // Get column indices
        let mut position_cols = Vec::new();
        for dim in 1..=n_dims {
            let col_name = format!("position_{}", dim);
            let col_idx = peak_loop.get_column_index(&col_name)
                .ok_or_else(|| IoError::MissingData(format!("Column {} not found", col_name)))?;
            position_cols.push(col_idx);
        }

        let height_col = peak_loop.get_column_index("height");
        let volume_col = peak_loop.get_column_index("volume");

        // Extract peaks
        let mut peaks = Vec::new();
        let experiment_id = ExperimentId::new(spectrum_idx as u32);

        for (peak_idx, row) in peak_loop.rows.iter().enumerate() {
            // Extract chemical shifts
            let mut shifts = Vec::new();
            for &col_idx in &position_cols {
                if let Some(val_str) = row.get(col_idx) {
                    let shift: f64 = val_str.parse()
                        .map_err(|_| IoError::InvalidFormat(format!("Invalid shift value: {}", val_str)))?;
                    shifts.push(shift);
                } else {
                    return Err(IoError::MissingData(format!("Missing position value in peak {}", peak_idx)));
                }
            }

            // Extract intensity (prefer volume over height)
            let intensity = if let Some(vol_col) = volume_col {
                if let Some(val_str) = row.get(vol_col) {
                    val_str.parse().unwrap_or(1000.0)
                } else {
                    1000.0
                }
            } else if let Some(ht_col) = height_col {
                if let Some(val_str) = row.get(ht_col) {
                    val_str.parse().unwrap_or(1000.0)
                } else {
                    1000.0
                }
            } else {
                1000.0 // Default intensity
            };

            // Extract volume (if available)
            let volume = volume_col.and_then(|col_idx| {
                row.get(col_idx).and_then(|s| s.parse().ok())
            });

            peaks.push(Peak {
                id: PeakId::new((spectrum_idx * 10000 + peak_idx) as u32),
                experiment_id,
                shifts,
                intensity,
                volume,
                sign: 1, // TODO: Extract from NEF if available
            });
        }

        Ok(peaks)
    }
}

/// A NEF saveframe (e.g., nef_molecular_system, nef_nmr_spectrum)
#[derive(Debug, Clone)]
pub struct NefSaveframe {
    /// Saveframe name (e.g., "nef_molecular_system")
    pub framecode: String,

    /// Category (e.g., "nef_molecular_system")
    pub category: String,

    /// Simple key-value tags
    pub tags: HashMap<String, String>,

    /// Loops (tables of data)
    pub loops: Vec<NefLoop>,
}

impl NefSaveframe {
    /// Create a new saveframe
    pub fn new(framecode: String, category: String) -> Self {
        Self {
            framecode,
            category,
            tags: HashMap::new(),
            loops: Vec::new(),
        }
    }

    /// Find a loop by its tag prefix (e.g., "_nef_sequence")
    pub fn find_loop(&self, prefix: &str) -> Option<&NefLoop> {
        self.loops.iter().find(|loop_| {
            loop_.tags.first().map(|t| t.starts_with(prefix)).unwrap_or(false)
        })
    }

    /// Add a tag to this saveframe
    pub fn add_tag(&mut self, key: String, value: String) {
        self.tags.insert(key, value);
    }

    /// Add a loop to this saveframe
    pub fn add_loop(&mut self, loop_: NefLoop) {
        self.loops.push(loop_);
    }
}

/// A NEF loop (table of data)
#[derive(Debug, Clone)]
pub struct NefLoop {
    /// Column names (e.g., ["_nef_sequence.index", "_nef_sequence.chain_code", ...])
    pub tags: Vec<String>,

    /// Data rows (each row has values corresponding to tags)
    pub rows: Vec<Vec<String>>,
}

impl NefLoop {
    /// Create a new empty loop
    pub fn new(tags: Vec<String>) -> Self {
        Self {
            tags,
            rows: Vec::new(),
        }
    }

    /// Get the index of a column by its short name (without prefix)
    ///
    /// Example: `get_column_index("chain_code")` finds `_nef_sequence.chain_code`
    pub fn get_column_index(&self, short_name: &str) -> Option<usize> {
        self.tags.iter().position(|tag| {
            tag.ends_with(&format!(".{}", short_name)) || tag == &format!("_{}", short_name)
        })
    }

    /// Add a row to this loop
    pub fn add_row(&mut self, row: Vec<String>) {
        self.rows.push(row);
    }
}

/// A simple key-value tag
#[derive(Debug, Clone)]
pub struct NefTag {
    /// Full tag name (e.g., "_nef_molecular_system.sf_category")
    pub name: String,

    /// Tag value
    pub value: String,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_nef_file_creation() {
        let nef = NefFile::new("nef_test".to_string());
        assert_eq!(nef.data_block_name, "nef_test");
        assert_eq!(nef.saveframes.len(), 0);
    }

    #[test]
    fn test_nef_saveframe_creation() {
        let sf = NefSaveframe::new(
            "nef_molecular_system".to_string(),
            "nef_molecular_system".to_string()
        );
        assert_eq!(sf.framecode, "nef_molecular_system");
        assert_eq!(sf.category, "nef_molecular_system");
        assert_eq!(sf.tags.len(), 0);
        assert_eq!(sf.loops.len(), 0);
    }

    #[test]
    fn test_nef_loop_column_index() {
        let loop_ = NefLoop::new(vec![
            "_nef_sequence.index".to_string(),
            "_nef_sequence.chain_code".to_string(),
            "_nef_sequence.residue_name".to_string(),
        ]);

        assert_eq!(loop_.get_column_index("index"), Some(0));
        assert_eq!(loop_.get_column_index("chain_code"), Some(1));
        assert_eq!(loop_.get_column_index("residue_name"), Some(2));
        assert_eq!(loop_.get_column_index("nonexistent"), None);
    }
}
