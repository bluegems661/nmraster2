//! Sparky peak list format reader
//!
//! Sparky format is a simple whitespace-separated format:
//! ```text
//!       Assignment         w1         w2        Volume
//!          ?-?-?      176.523      8.256   1.234e+07
//!        G10N-H      120.456      8.123   2.345e+06
//! ```
//!
//! The first line is a header with column names.
//! Subsequent lines contain peak data with whitespace separation.

use crate::error::{IoError, IoResult};
use crate::formats::types::{PeakList, PeakListEntry, PeakFormat};
use std::fs;
use std::path::Path;

/// Sparky peak list reader
pub struct SparkyReader;

impl SparkyReader {
    /// Read a Sparky peak list from a file
    pub fn read_file(path: &Path) -> IoResult<PeakList> {
        let content = fs::read_to_string(path)?;
        Self::parse(&content)
    }

    /// Parse Sparky format from a string
    pub fn parse(content: &str) -> IoResult<PeakList> {
        let lines: Vec<&str> = content.lines().collect();

        if lines.is_empty() {
            return Err(IoError::InvalidFormat("Empty Sparky file".to_string()));
        }

        // Find the first non-comment, non-empty line as header
        let header_idx = lines
            .iter()
            .position(|line| {
                let trimmed = line.trim();
                !trimmed.is_empty() && !trimmed.starts_with('#')
            })
            .ok_or_else(|| IoError::InvalidFormat("No header line found in Sparky file".to_string()))?;

        let header = lines[header_idx];
        let headers: Vec<&str> = header.split_whitespace().collect();

        if headers.is_empty() {
            return Err(IoError::InvalidFormat("No headers in Sparky file".to_string()));
        }

        // Find column indices
        let assignment_col = headers.iter().position(|&h| h == "Assignment");
        let volume_col = headers.iter().position(|&h| h == "Volume" || h == "Height" || h == "Intensity");

        // Find dimension columns (w1, w2, w3, etc.)
        let mut dim_cols = Vec::new();
        for (i, &header_name) in headers.iter().enumerate() {
            if header_name.starts_with('w') && header_name.len() == 2 {
                if let Ok(dim_num) = header_name[1..].parse::<usize>() {
                    dim_cols.push((dim_num, i));
                }
            }
        }

        if dim_cols.is_empty() {
            return Err(IoError::InvalidFormat(
                "No dimension columns (w1, w2, ...) found in Sparky header".to_string(),
            ));
        }

        // Sort by dimension number
        dim_cols.sort_by_key(|(dim_num, _)| *dim_num);
        let n_dimensions = dim_cols.len();

        let mut peak_list = PeakList::new("Sparky".to_string(), n_dimensions, PeakFormat::Sparky);

        // Update dimension labels from header
        peak_list.dimension_labels = dim_cols
            .iter()
            .map(|(_, col_idx)| headers[*col_idx].to_string())
            .collect();

        // Parse data lines (skip header and everything before it)
        for (line_idx, line) in lines.iter().enumerate().skip(header_idx + 1) {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }

            let parts: Vec<&str> = line.split_whitespace().collect();

            if parts.len() < dim_cols.len() {
                eprintln!(
                    "Warning: Line {} has too few columns ({}), skipping",
                    line_idx + 1,
                    parts.len()
                );
                continue;
            }

            // Extract shifts
            let mut shifts = Vec::new();
            for (_, col_idx) in &dim_cols {
                if *col_idx >= parts.len() {
                    return Err(IoError::InvalidFormat(format!(
                        "Line {}: missing dimension column {}",
                        line_idx + 1,
                        col_idx
                    )));
                }

                let shift_str = parts[*col_idx];
                let shift: f64 = shift_str.parse().map_err(|_| {
                    IoError::InvalidFormat(format!(
                        "Line {}: invalid shift value '{}'",
                        line_idx + 1,
                        shift_str
                    ))
                })?;
                shifts.push(shift);
            }

            let mut entry = PeakListEntry::new(shifts);

            // Extract assignment if available
            if let Some(col_idx) = assignment_col {
                if col_idx < parts.len() && parts[col_idx] != "?-?-?" {
                    entry.assignment = Some(parts[col_idx].to_string());
                }
            }

            // Extract volume/intensity if available
            if let Some(col_idx) = volume_col {
                if col_idx < parts.len() {
                    if let Ok(vol) = parts[col_idx].parse::<f64>() {
                        // Store absolute value as volume/intensity
                        entry.volume = Some(vol.abs());
                        entry.intensity = Some(vol.abs());
                        // Derive sign from intensity (negative intensity → negative sign)
                        entry.sign = Some(if vol < 0.0 { -1 } else { 1 });
                    }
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
    fn test_parse_simple_sparky() {
        let content = "      Assignment         w1         w2        Volume\n\
                             ?-?-?      176.523      8.256   1.234e+07\n\
                             G10N-H      120.456      8.123   2.345e+06\n";

        let peak_list = SparkyReader::parse(content).unwrap();

        assert_eq!(peak_list.n_dimensions, 2);
        assert_eq!(peak_list.peaks.len(), 2);

        // Check first peak
        assert_eq!(peak_list.peaks[0].shifts, vec![176.523, 8.256]);
        assert_eq!(peak_list.peaks[0].volume, Some(1.234e7));
        assert_eq!(peak_list.peaks[0].assignment, None); // ?-?-? means no assignment

        // Check second peak
        assert_eq!(peak_list.peaks[1].shifts, vec![120.456, 8.123]);
        assert_eq!(peak_list.peaks[1].volume, Some(2.345e6));
        assert_eq!(
            peak_list.peaks[1].assignment,
            Some("G10N-H".to_string())
        );
    }

    #[test]
    fn test_parse_3d_sparky() {
        let content = "      Assignment         w1         w2         w3        Height\n\
                             ?-?-?-?      120.5      8.25      55.3   1.5e+06\n\
                             A5N-H-CA      118.3      7.89      52.1   2.0e+06\n";

        let peak_list = SparkyReader::parse(content).unwrap();

        assert_eq!(peak_list.n_dimensions, 3);
        assert_eq!(peak_list.peaks.len(), 2);

        assert_eq!(peak_list.peaks[0].shifts, vec![120.5, 8.25, 55.3]);
        assert_eq!(peak_list.peaks[0].intensity, Some(1.5e6));

        assert_eq!(peak_list.peaks[1].shifts, vec![118.3, 7.89, 52.1]);
        assert_eq!(
            peak_list.peaks[1].assignment,
            Some("A5N-H-CA".to_string())
        );
    }

    #[test]
    fn test_parse_sparky_with_comments() {
        let content = "# This is a comment\n\
                             Assignment         w1         w2\n\
                             # Another comment\n\
                             ?-?-?      120.5      8.25\n\
                             \n\
                             A5N-H      118.3      7.89\n";

        let peak_list = SparkyReader::parse(content).unwrap();

        assert_eq!(peak_list.peaks.len(), 2);
    }

    #[test]
    fn test_parse_empty_sparky() {
        let content = "";
        let result = SparkyReader::parse(content);
        assert!(result.is_err());
    }

    #[test]
    fn test_parse_sparky_no_dims() {
        let content = "Assignment\nG10N-H\n";
        let result = SparkyReader::parse(content);
        assert!(result.is_err());
    }

    #[test]
    fn test_parse_sparky_invalid_shift() {
        let content = "Assignment         w1         w2\n?-?-?      invalid      8.25\n";
        let result = SparkyReader::parse(content);
        assert!(result.is_err());
    }
}
