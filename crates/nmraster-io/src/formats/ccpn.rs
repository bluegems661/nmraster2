//! CCPN/Analysis peak list format reader
//!
//! CCPN format is used by CCPN Analysis software:
//! ```text
//! # Peak list from CCPN Analysis
//! # Number    Position F1    Position F2    Height    Volume    Assignment F1    Assignment F2
//! 1           120.456          8.256         1.5e6     2.0e7     A10.N            A10.H
//! 2           118.321          7.891         2.0e6     3.0e7     G11.N            G11.H
//! ```
//!
//! The format typically has:
//! - Comments starting with #
//! - Tab or whitespace-separated columns
//! - Position columns for each dimension
//! - Optional Height and Volume columns
//! - Optional Assignment columns per dimension

use crate::error::{IoError, IoResult};
use crate::formats::types::{PeakList, PeakListEntry, PeakFormat};
use std::fs;
use std::path::Path;

/// CCPN peak list reader
pub struct CCPNReader;

impl CCPNReader {
    /// Read a CCPN peak list from a file
    pub fn read_file(path: &Path) -> IoResult<PeakList> {
        let content = fs::read_to_string(path)?;
        Self::parse(&content)
    }

    /// Parse CCPN format from a string
    pub fn parse(content: &str) -> IoResult<PeakList> {
        let lines: Vec<&str> = content.lines().collect();

        if lines.is_empty() {
            return Err(IoError::InvalidFormat("Empty CCPN file".to_string()));
        }

        // Find header line (last comment line or first non-comment line with Position)
        let mut header_line = None;
        for line in &lines {
            let trimmed = line.trim();
            if trimmed.starts_with('#') {
                // Check if this comment contains column headers
                if trimmed.contains("Position") || trimmed.contains("Number") {
                    header_line = Some(trimmed.trim_start_matches('#').trim());
                }
            } else if !trimmed.is_empty() {
                // First data line - if no header found, try to infer
                break;
            }
        }

        let headers = if let Some(header) = header_line {
            header.split_whitespace().collect::<Vec<&str>>()
        } else {
            // Try to infer from data
            return Err(IoError::InvalidFormat(
                "No header line found in CCPN file".to_string(),
            ));
        };

        if headers.is_empty() {
            return Err(IoError::InvalidFormat("No column names in header".to_string()));
        }

        // Find position columns (Position F1, Position F2, etc.)
        let mut position_cols = Vec::new();
        let mut i = 0;
        while i < headers.len() {
            if headers[i] == "Position" && i + 1 < headers.len() {
                // Check if next column is dimension label (F1, F2, etc.)
                let dim_label = headers[i + 1];
                if dim_label.starts_with('F') {
                    position_cols.push((dim_label.to_string(), i));
                    i += 2; // Skip both Position and F1
                    continue;
                }
            }
            i += 1;
        }

        if position_cols.is_empty() {
            return Err(IoError::InvalidFormat(
                "No Position columns found in CCPN file".to_string(),
            ));
        }

        let n_dimensions = position_cols.len();

        let mut peak_list = PeakList::new("CCPN".to_string(), n_dimensions, PeakFormat::CCPN);

        // Set dimension labels
        peak_list.dimension_labels = position_cols.iter().map(|(label, _)| label.clone()).collect();

        // Find other columns
        let number_col = headers.iter().position(|&h| h == "Number");
        let height_col = headers.iter().position(|&h| h == "Height");
        let volume_col = headers.iter().position(|&h| h == "Volume");

        // Find assignment columns (Assignment F1, Assignment F2, etc.)
        let mut assignment_cols = Vec::new();
        let mut i = 0;
        while i < headers.len() {
            if headers[i] == "Assignment" && i + 1 < headers.len() {
                let dim_label = headers[i + 1];
                if dim_label.starts_with('F') {
                    assignment_cols.push(i);
                    i += 2;
                    continue;
                }
            }
            i += 1;
        }

        // Parse data lines
        for (line_idx, line) in lines.iter().enumerate() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }

            let parts: Vec<&str> = line.split_whitespace().collect();

            if parts.len() < position_cols.len() {
                eprintln!(
                    "Warning: Line {} has too few columns ({}), skipping",
                    line_idx + 1,
                    parts.len()
                );
                continue;
            }

            // Extract positions
            // Note: In CCPN format, "Position F1" spans two header columns but the value is in one column
            // We need to find the actual column index in the data
            let mut shifts = Vec::new();
            let mut data_col_idx = 0;

            // Skip to first position column
            if let Some(number_idx) = number_col {
                data_col_idx = number_idx + 1;
            }

            // Extract shift values (they should be sequential in data after Number)
            for _ in 0..n_dimensions {
                if data_col_idx >= parts.len() {
                    return Err(IoError::InvalidFormat(format!(
                        "Line {}: missing position value",
                        line_idx + 1
                    )));
                }

                let shift_str = parts[data_col_idx];
                let shift: f64 = shift_str.parse().map_err(|_| {
                    IoError::InvalidFormat(format!(
                        "Line {}: invalid position value '{}'",
                        line_idx + 1,
                        shift_str
                    ))
                })?;
                shifts.push(shift);
                data_col_idx += 1;
            }

            let mut entry = PeakListEntry::new(shifts);

            // Extract peak number if available
            if let Some(num_col) = number_col {
                if num_col < parts.len() {
                    if let Ok(num) = parts[num_col].parse::<u32>() {
                        entry.id = Some(num);
                    }
                }
            }

            // Extract height if available
            if height_col.is_some() && data_col_idx < parts.len() {
                if let Ok(height) = parts[data_col_idx].parse::<f64>() {
                    entry.intensity = Some(height);
                }
                data_col_idx += 1;
            }

            // Extract volume if available
            if volume_col.is_some() && data_col_idx < parts.len() {
                if let Ok(vol) = parts[data_col_idx].parse::<f64>() {
                    entry.volume = Some(vol);
                }
                data_col_idx += 1;
            }

            // Extract assignment if available (combine all dimension assignments)
            if !assignment_cols.is_empty() && data_col_idx < parts.len() {
                let mut assignments = Vec::new();
                for _ in 0..n_dimensions.min(parts.len() - data_col_idx) {
                    if data_col_idx < parts.len() {
                        let ass = parts[data_col_idx];
                        if !ass.is_empty() && ass != "?" {
                            assignments.push(ass);
                        }
                        data_col_idx += 1;
                    }
                }
                if !assignments.is_empty() {
                    entry.assignment = Some(assignments.join("-"));
                }
            }

            peak_list.add_peak(entry)?;
        }

        Ok(peak_list)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_simple_ccpn() {
        let content = "# Number    Position F1    Position F2    Height    Volume\n\
                       1           120.456          8.256         1.5e6     2.0e7\n\
                       2           118.321          7.891         2.0e6     3.0e7\n";

        let peak_list = CCPNReader::parse(content).unwrap();

        assert_eq!(peak_list.n_dimensions, 2);
        assert_eq!(peak_list.peaks.len(), 2);
        assert_eq!(peak_list.dimension_labels, vec!["F1", "F2"]);

        // Check first peak
        assert_eq!(peak_list.peaks[0].id, Some(1));
        assert_eq!(peak_list.peaks[0].shifts, vec![120.456, 8.256]);
        assert_eq!(peak_list.peaks[0].intensity, Some(1.5e6));
        assert_eq!(peak_list.peaks[0].volume, Some(2.0e7));

        // Check second peak
        assert_eq!(peak_list.peaks[1].id, Some(2));
        assert_eq!(peak_list.peaks[1].shifts, vec![118.321, 7.891]);
    }

    #[test]
    fn test_parse_ccpn_with_assignment() {
        let content = "# Number    Position F1    Position F2    Height    Volume    Assignment F1    Assignment F2\n\
                       1           120.456          8.256         1.5e6     2.0e7     A10.N            A10.H\n\
                       2           118.321          7.891         2.0e6     3.0e7     G11.N            G11.H\n";

        let peak_list = CCPNReader::parse(content).unwrap();

        assert_eq!(peak_list.peaks.len(), 2);

        // Check first peak assignment
        assert_eq!(
            peak_list.peaks[0].assignment,
            Some("A10.N-A10.H".to_string())
        );

        // Check second peak assignment
        assert_eq!(
            peak_list.peaks[1].assignment,
            Some("G11.N-G11.H".to_string())
        );
    }

    #[test]
    fn test_parse_3d_ccpn() {
        let content = "# Number    Position F1    Position F2    Position F3    Height\n\
                       1           120.456          8.256          55.123         1.5e6\n\
                       2           118.321          7.891          52.456         2.0e6\n";

        let peak_list = CCPNReader::parse(content).unwrap();

        assert_eq!(peak_list.n_dimensions, 3);
        assert_eq!(peak_list.dimension_labels, vec!["F1", "F2", "F3"]);
        assert_eq!(peak_list.peaks[0].shifts, vec![120.456, 8.256, 55.123]);
        assert_eq!(peak_list.peaks[1].shifts, vec![118.321, 7.891, 52.456]);
    }

    #[test]
    fn test_parse_ccpn_with_extra_comments() {
        let content = "# Peak list from CCPN Analysis\n\
                       # Experiment: HSQC\n\
                       # Number    Position F1    Position F2\n\
                       # This is a comment\n\
                       1           120.456          8.256\n\
                       2           118.321          7.891\n";

        let peak_list = CCPNReader::parse(content).unwrap();

        assert_eq!(peak_list.peaks.len(), 2);
    }

    #[test]
    fn test_parse_empty_ccpn() {
        let content = "";
        let result = CCPNReader::parse(content);
        assert!(result.is_err());
    }

    #[test]
    fn test_parse_ccpn_no_header() {
        let content = "1           120.456          8.256\n";
        let result = CCPNReader::parse(content);
        assert!(result.is_err());
    }
}
