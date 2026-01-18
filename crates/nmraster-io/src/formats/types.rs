//! Common types for peak list parsing

use crate::error::{IoError, IoResult};
use nmraster_core::Peak;
use std::path::Path;

/// Supported peak list formats
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PeakFormat {
    /// Sparky .list format
    Sparky,
    /// NMRPipe .tab format
    NMRPipe,
    /// CCPN .peaks format
    CCPN,
    /// NEF format (handled separately)
    NEF,
}

impl PeakFormat {
    /// Detect format from file extension
    pub fn from_extension(path: &Path) -> Option<Self> {
        path.extension()
            .and_then(|ext| ext.to_str())
            .and_then(|ext| match ext.to_lowercase().as_str() {
                "list" => Some(Self::Sparky),
                "tab" => Some(Self::NMRPipe),
                "peaks" => Some(Self::CCPN),
                "nef" | "str" => Some(Self::NEF),
                _ => None,
            })
    }

    /// Detect format from file content
    pub fn from_content(content: &str) -> Option<Self> {
        let lines: Vec<&str> = content.lines().take(10).collect();

        // Check for Sparky format (has "Assignment" header)
        if lines.iter().any(|line| line.contains("Assignment") && line.contains("w1")) {
            return Some(Self::Sparky);
        }

        // Check for NEF format (starts with data_)
        if lines.iter().any(|line| line.trim().starts_with("data_")) {
            return Some(Self::NEF);
        }

        // Check for NMRPipe format (has INDEX column)
        if lines.iter().any(|line| line.contains("INDEX") && line.contains("X_AXIS")) {
            return Some(Self::NMRPipe);
        }

        // Check for CCPN format (has specific headers)
        if lines.iter().any(|line| line.contains("Position") && line.contains("Height")) {
            return Some(Self::CCPN);
        }

        None
    }
}

/// A single entry in a peak list
#[derive(Debug, Clone)]
pub struct PeakListEntry {
    /// Peak ID (usually from file, or auto-generated)
    pub id: Option<u32>,

    /// Chemical shifts for each dimension
    pub shifts: Vec<f64>,

    /// Peak assignment (if available)
    pub assignment: Option<String>,

    /// Peak intensity/height
    pub intensity: Option<f64>,

    /// Peak volume
    pub volume: Option<f64>,

    /// Peak linewidths per dimension (if available)
    pub linewidths: Option<Vec<f64>>,

    /// Peak sign (+1 or -1, for experiments like HNCACB)
    pub sign: Option<i8>,
}

impl PeakListEntry {
    /// Create a new peak list entry with just shifts
    pub fn new(shifts: Vec<f64>) -> Self {
        Self {
            id: None,
            shifts,
            assignment: None,
            intensity: None,
            volume: None,
            linewidths: None,
            sign: None,
        }
    }

    /// Convert to nmraster-core Peak
    pub fn to_peak(&self, experiment_id: nmraster_core::ExperimentId) -> Peak {
        Peak {
            id: nmraster_core::PeakId::new(self.id.unwrap_or(0)),
            experiment_id,
            shifts: self.shifts.clone(),
            intensity: self.intensity.unwrap_or(self.volume.unwrap_or(1000.0)),
            volume: self.volume,
            sign: self.sign.unwrap_or(1),
        }
    }
}

/// A complete peak list with metadata
#[derive(Debug, Clone)]
pub struct PeakList {
    /// Experiment name or spectrum name
    pub name: String,

    /// Number of dimensions
    pub n_dimensions: usize,

    /// Dimension labels (e.g., ["H", "N", "CA"])
    pub dimension_labels: Vec<String>,

    /// All peaks in the list
    pub peaks: Vec<PeakListEntry>,

    /// Original format
    pub format: PeakFormat,
}

impl PeakList {
    /// Create a new peak list
    pub fn new(name: String, n_dimensions: usize, format: PeakFormat) -> Self {
        Self {
            name,
            n_dimensions,
            dimension_labels: (1..=n_dimensions).map(|i| format!("w{}", i)).collect(),
            peaks: Vec::new(),
            format,
        }
    }

    /// Add a peak to the list
    pub fn add_peak(&mut self, peak: PeakListEntry) -> IoResult<()> {
        if peak.shifts.len() != self.n_dimensions {
            return Err(IoError::InvalidFormat(format!(
                "Peak has {} shifts, expected {}",
                peak.shifts.len(),
                self.n_dimensions
            )));
        }
        self.peaks.push(peak);
        Ok(())
    }

    /// Convert all peaks to nmraster-core Peak objects
    pub fn to_peaks(&self, experiment_id: nmraster_core::ExperimentId) -> Vec<Peak> {
        self.peaks.iter()
            .enumerate()
            .map(|(idx, entry)| {
                let mut peak = entry.to_peak(experiment_id);
                // Override ID with index if not set
                if entry.id.is_none() {
                    peak.id = nmraster_core::PeakId::new(idx as u32);
                }
                peak
            })
            .collect()
    }

    /// Get number of peaks
    pub fn len(&self) -> usize {
        self.peaks.len()
    }

    /// Check if peak list is empty
    pub fn is_empty(&self) -> bool {
        self.peaks.is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    #[test]
    fn test_format_from_extension() {
        assert_eq!(
            PeakFormat::from_extension(&PathBuf::from("test.list")),
            Some(PeakFormat::Sparky)
        );
        assert_eq!(
            PeakFormat::from_extension(&PathBuf::from("test.tab")),
            Some(PeakFormat::NMRPipe)
        );
        assert_eq!(
            PeakFormat::from_extension(&PathBuf::from("test.peaks")),
            Some(PeakFormat::CCPN)
        );
        assert_eq!(
            PeakFormat::from_extension(&PathBuf::from("test.nef")),
            Some(PeakFormat::NEF)
        );
        assert_eq!(
            PeakFormat::from_extension(&PathBuf::from("test.txt")),
            None
        );
    }

    #[test]
    fn test_format_from_content_sparky() {
        let content = "      Assignment         w1         w2        Volume\n         ?-?-?      176.523      8.256   1.234e+07\n";
        assert_eq!(PeakFormat::from_content(content), Some(PeakFormat::Sparky));
    }

    #[test]
    fn test_format_from_content_nef() {
        let content = "data_nef_test\nsave_nef_molecular_system\n";
        assert_eq!(PeakFormat::from_content(content), Some(PeakFormat::NEF));
    }

    #[test]
    fn test_peak_list_entry_creation() {
        let entry = PeakListEntry::new(vec![8.256, 120.5]);
        assert_eq!(entry.shifts.len(), 2);
        assert_eq!(entry.shifts[0], 8.256);
        assert_eq!(entry.assignment, None);
    }

    #[test]
    fn test_peak_list_creation() {
        let mut list = PeakList::new("HSQC".to_string(), 2, PeakFormat::Sparky);
        assert_eq!(list.n_dimensions, 2);
        assert_eq!(list.dimension_labels, vec!["w1", "w2"]);
        assert!(list.is_empty());

        let entry = PeakListEntry::new(vec![8.256, 120.5]);
        list.add_peak(entry).unwrap();
        assert_eq!(list.len(), 1);
    }

    #[test]
    fn test_peak_list_wrong_dimensions() {
        let mut list = PeakList::new("HSQC".to_string(), 2, PeakFormat::Sparky);
        let entry = PeakListEntry::new(vec![8.256, 120.5, 55.2]); // 3D peak in 2D list
        let result = list.add_peak(entry);
        assert!(result.is_err());
    }

    #[test]
    fn test_convert_to_peaks() {
        let mut list = PeakList::new("HSQC".to_string(), 2, PeakFormat::Sparky);

        let mut entry1 = PeakListEntry::new(vec![8.256, 120.5]);
        entry1.volume = Some(1.5e6);
        list.add_peak(entry1).unwrap();

        let mut entry2 = PeakListEntry::new(vec![7.891, 118.3]);
        entry2.intensity = Some(2.0e6);
        list.add_peak(entry2).unwrap();

        let experiment_id = nmraster_core::ExperimentId::new(0);
        let peaks = list.to_peaks(experiment_id);

        assert_eq!(peaks.len(), 2);
        assert_eq!(peaks[0].shifts, vec![8.256, 120.5]);
        assert_eq!(peaks[0].intensity, 1.5e6);
        assert_eq!(peaks[1].intensity, 2.0e6);
    }
}
