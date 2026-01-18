//! Core data types for BMRB chemical shift data

use nmraster_core::{AminoAcid, AtomName};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// A single chemical shift observation from BMRB
///
/// Represents one row in the BMRB chemical shift database, containing
/// the shift value along with experimental conditions and metadata.
#[derive(Debug, Clone, PartialEq)]
pub struct ChemicalShiftEntry {
    /// BMRB entry ID (e.g., "15000" for ubiquitin)
    pub bmrb_id: String,

    /// Residue sequence ID within the protein
    pub residue_seq_id: i32,

    /// Amino acid type
    pub residue_type: AminoAcid,

    /// Atom name (e.g., "H", "N", "CA", "CB")
    pub atom_name: AtomName,

    /// Nucleus type (H, N, or C)
    pub atom_type: Nucleus,

    /// Chemical shift value in ppm
    pub shift_value: f64,

    /// Estimated error in ppm (if available)
    pub shift_error: Option<f64>,

    /// Experimental pH
    pub ph: Option<f64>,

    /// Temperature in Kelvin
    pub temperature: Option<f64>,

    /// Pressure in atmospheres
    pub pressure: Option<f64>,

    /// Citation/publication reference
    pub citation: Option<String>,
}

/// Nucleus type for NMR
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Nucleus {
    /// Hydrogen-1
    H,
    /// Nitrogen-15
    N,
    /// Carbon-13
    C,
}

impl Nucleus {
    /// Determine nucleus type from atom name string
    pub fn from_atom_name_str(name: &str) -> Self {
        if name.starts_with('H') {
            Nucleus::H
        } else if name.starts_with('N') {
            Nucleus::N
        } else if name.starts_with('C') || name == "C'" {
            Nucleus::C
        } else {
            // Default to carbon for other cases
            Nucleus::C
        }
    }
}

/// Filters for downloading/processing BMRB data
#[derive(Debug, Clone)]
pub struct DownloadFilters {
    /// pH range (min, max)
    pub ph_range: Option<(f64, f64)>,

    /// Temperature range in Kelvin (min, max)
    pub temp_range: Option<(f64, f64)>,

    /// Minimum number of assigned residues in entry
    pub min_assigned_residues: usize,

    /// Remove statistical outliers (> 5 sigma)
    pub remove_outliers: bool,
}

impl Default for DownloadFilters {
    fn default() -> Self {
        Self {
            // Typical physiological pH
            ph_range: Some((6.0, 8.0)),
            // Room temperature to physiological (15°C to 35°C)
            temp_range: Some((288.0, 308.0)),
            // Require at least 50 residues assigned
            min_assigned_residues: 50,
            // Remove outliers by default
            remove_outliers: true,
        }
    }
}

/// Statistics about the BMRB chemical shift database
#[derive(Debug, Clone)]
pub struct BMRBStatistics {
    /// Total number of chemical shift observations
    pub total_entries: usize,

    /// Number of unique BMRB entry IDs
    pub unique_bmrb_ids: usize,

    /// Number of shifts per amino acid type
    pub shifts_per_aa: HashMap<AminoAcid, usize>,

    /// Number of shifts per atom name
    pub shifts_per_atom: HashMap<String, usize>,

    /// pH range (min, max)
    pub ph_range: (f64, f64),

    /// Temperature range in Kelvin (min, max)
    pub temp_range: (f64, f64),

    /// Filters applied during processing
    pub filters_applied: String,
}

impl BMRBStatistics {
    /// Compute statistics from a collection of chemical shift entries
    pub fn from_entries(entries: &[ChemicalShiftEntry], filters: &DownloadFilters) -> Self {
        let mut shifts_per_aa = HashMap::new();
        let mut shifts_per_atom = HashMap::new();
        let mut unique_ids = std::collections::HashSet::new();
        let mut ph_values = Vec::new();
        let mut temp_values = Vec::new();

        for entry in entries {
            *shifts_per_aa.entry(entry.residue_type).or_insert(0) += 1;
            *shifts_per_atom.entry(entry.atom_name.as_str().to_string()).or_insert(0) += 1;
            unique_ids.insert(entry.bmrb_id.clone());

            if let Some(ph) = entry.ph {
                ph_values.push(ph);
            }
            if let Some(temp) = entry.temperature {
                temp_values.push(temp);
            }
        }

        let ph_range = if ph_values.is_empty() {
            (0.0, 14.0)
        } else {
            let min = ph_values.iter().copied().fold(f64::INFINITY, f64::min);
            let max = ph_values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            (min, max)
        };

        let temp_range = if temp_values.is_empty() {
            (273.0, 373.0)
        } else {
            let min = temp_values.iter().copied().fold(f64::INFINITY, f64::min);
            let max = temp_values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            (min, max)
        };

        Self {
            total_entries: entries.len(),
            unique_bmrb_ids: unique_ids.len(),
            shifts_per_aa,
            shifts_per_atom,
            ph_range,
            temp_range,
            filters_applied: format!("{:?}", filters),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_nucleus_from_atom_name_str() {
        assert_eq!(Nucleus::from_atom_name_str("H"), Nucleus::H);
        assert_eq!(Nucleus::from_atom_name_str("HA"), Nucleus::H);
        assert_eq!(Nucleus::from_atom_name_str("N"), Nucleus::N);
        assert_eq!(Nucleus::from_atom_name_str("CA"), Nucleus::C);
        assert_eq!(Nucleus::from_atom_name_str("CB"), Nucleus::C);
    }

    #[test]
    fn test_default_filters() {
        let filters = DownloadFilters::default();
        assert_eq!(filters.ph_range, Some((6.0, 8.0)));
        assert_eq!(filters.temp_range, Some((288.0, 308.0)));
        assert_eq!(filters.min_assigned_residues, 50);
        assert!(filters.remove_outliers);
    }
}
