//! NMRPipe/NMRDraw peak list format reader
//!
//! NMRPipe format is a tab-separated format with extensive metadata:
//! ```text
//! VARS   INDEX X_AXIS Y_AXIS DX DY X_PPM Y_PPM X_HZ Y_HZ XW YW XW_HZ YW_HZ X1 X3 Y1 Y3 HEIGHT DHEIGHT VOL PCHI2 TYPE ASS CLUSTID MEMCNT
//! FORMAT %5d %9.3f %9.3f %6.3f %6.3f %8.3f %8.3f %9.3f %9.3f %7.3f %7.3f %8.3f %8.3f %4d %4d %4d %4d %+e %+e %+e %.5f %d %s %4d %4d
//!
//!     1   512.345   256.789  0.000  0.000    8.256  120.456  4128.0 12045.6  10.0  15.0  5000.0  1500.0  500  520  250  260 +1.234e+07 +0.000e+00 +2.345e+08 0.00000 0 {A10N-H}    1    1
//! ```
//!
//! The format has:
//! - VARS line: column names
//! - FORMAT line: column format specifications
//! - Data lines: tab-separated values

use crate::error::{IoError, IoResult};
use crate::formats::types::{PeakList, PeakListEntry, PeakFormat};
use std::fs;
use std::path::Path;

/// NMRPipe peak list reader
pub struct NMRPipeReader;

impl NMRPipeReader {
    /// Read an NMRPipe peak list from a file
    pub fn read_file(path: &Path) -> IoResult<PeakList> {
        let content = fs::read_to_string(path)?;
        Self::parse(&content)
    }

    /// Parse NMRPipe format from a string
    pub fn parse(content: &str) -> IoResult<PeakList> {
        let lines: Vec<&str> = content.lines().collect();

        if lines.is_empty() {
            return Err(IoError::InvalidFormat("Empty NMRPipe file".to_string()));
        }

        // Find VARS line
        let vars_line = lines
            .iter()
            .find(|line| line.trim().starts_with("VARS"))
            .ok_or_else(|| IoError::InvalidFormat("No VARS line found in NMRPipe file".to_string()))?;

        // Parse column names from VARS line
        let headers: Vec<&str> = vars_line.split_whitespace().skip(1).collect(); // Skip "VARS"

        if headers.is_empty() {
            return Err(IoError::InvalidFormat("No column names in VARS line".to_string()));
        }

        // Find column indices for PPM shifts (X_PPM, Y_PPM, Z_PPM, A_PPM, ...)
        let mut ppm_cols = Vec::new();
        for (i, &header) in headers.iter().enumerate() {
            if header.ends_with("_PPM") {
                // Extract dimension letter (X, Y, Z, A, ...)
                let dim_letter = &header[..header.len() - 4];
                ppm_cols.push((dim_letter.to_string(), i));
            }
        }

        if ppm_cols.is_empty() {
            return Err(IoError::InvalidFormat(
                "No PPM columns (X_PPM, Y_PPM, ...) found in NMRPipe file".to_string(),
            ));
        }

        let n_dimensions = ppm_cols.len();

        let mut peak_list = PeakList::new("NMRPipe".to_string(), n_dimensions, PeakFormat::NMRPipe);

        // Set dimension labels
        peak_list.dimension_labels = ppm_cols.iter().map(|(label, _)| label.clone()).collect();

        // Find other useful columns
        let index_col = headers.iter().position(|&h| h == "INDEX");
        let height_col = headers.iter().position(|&h| h == "HEIGHT");
        let vol_col = headers.iter().position(|&h| h == "VOL");
        let ass_col = headers.iter().position(|&h| h == "ASS");

        // Find FORMAT line (skip it)
        let data_start_idx = lines
            .iter()
            .position(|line| {
                let trimmed = line.trim();
                !trimmed.starts_with("VARS")
                    && !trimmed.starts_with("FORMAT")
                    && !trimmed.is_empty()
                    && !trimmed.starts_with('#')
            })
            .unwrap_or(lines.len());

        // Parse data lines
        for (line_idx, line) in lines.iter().enumerate().skip(data_start_idx) {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }

            let parts: Vec<&str> = line.split_whitespace().collect();

            if parts.len() < headers.len() {
                eprintln!(
                    "Warning: Line {} has {} columns, expected {}, skipping",
                    line_idx + 1,
                    parts.len(),
                    headers.len()
                );
                continue;
            }

            // Extract PPM shifts
            let mut shifts = Vec::new();
            for (_, col_idx) in &ppm_cols {
                if *col_idx >= parts.len() {
                    return Err(IoError::InvalidFormat(format!(
                        "Line {}: missing PPM column {}",
                        line_idx + 1,
                        col_idx
                    )));
                }

                let shift_str = parts[*col_idx];
                let shift: f64 = shift_str.parse().map_err(|_| {
                    IoError::InvalidFormat(format!(
                        "Line {}: invalid PPM value '{}'",
                        line_idx + 1,
                        shift_str
                    ))
                })?;
                shifts.push(shift);
            }

            let mut entry = PeakListEntry::new(shifts);

            // Extract INDEX if available
            if let Some(col_idx) = index_col {
                if col_idx < parts.len() {
                    if let Ok(idx) = parts[col_idx].parse::<u32>() {
                        entry.id = Some(idx);
                    }
                }
            }

            // Extract HEIGHT if available
            if let Some(col_idx) = height_col {
                if col_idx < parts.len() {
                    if let Ok(height) = parts[col_idx].parse::<f64>() {
                        entry.intensity = Some(height);
                    }
                }
            }

            // Extract VOL if available
            if let Some(col_idx) = vol_col {
                if col_idx < parts.len() {
                    if let Ok(vol) = parts[col_idx].parse::<f64>() {
                        entry.volume = Some(vol);
                    }
                }
            }

            // Extract assignment if available (format: {A10N-H})
            if let Some(col_idx) = ass_col {
                if col_idx < parts.len() {
                    let ass_str = parts[col_idx];
                    if ass_str.starts_with('{') && ass_str.ends_with('}') {
                        let assignment = ass_str[1..ass_str.len() - 1].to_string();
                        if !assignment.is_empty() && assignment != "?" {
                            entry.assignment = Some(assignment);
                        }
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
    fn test_parse_simple_nmrpipe() {
        let content = "VARS   INDEX X_PPM Y_PPM HEIGHT VOL\n\
                       FORMAT %5d %8.3f %8.3f %+e %+e\n\
                       \n\
                           1    8.256  120.456 +1.234e+07 +2.345e+08\n\
                           2    7.891  118.321 +2.000e+06 +3.000e+07\n";

        let peak_list = NMRPipeReader::parse(content).unwrap();

        assert_eq!(peak_list.n_dimensions, 2);
        assert_eq!(peak_list.peaks.len(), 2);
        assert_eq!(peak_list.dimension_labels, vec!["X", "Y"]);

        // Check first peak
        assert_eq!(peak_list.peaks[0].id, Some(1));
        assert_eq!(peak_list.peaks[0].shifts, vec![8.256, 120.456]);
        assert_eq!(peak_list.peaks[0].intensity, Some(1.234e7));
        assert_eq!(peak_list.peaks[0].volume, Some(2.345e8));

        // Check second peak
        assert_eq!(peak_list.peaks[1].id, Some(2));
        assert_eq!(peak_list.peaks[1].shifts, vec![7.891, 118.321]);
    }

    #[test]
    fn test_parse_3d_nmrpipe() {
        let content = "VARS   INDEX X_PPM Y_PPM Z_PPM HEIGHT VOL ASS\n\
                       FORMAT %5d %8.3f %8.3f %8.3f %+e %+e %s\n\
                       \n\
                           1    8.256  120.456   55.123 +1.5e+06 +2.0e+07 {A10N-H-CA}\n\
                           2    7.891  118.321   52.456 +2.0e+06 +3.0e+07 {?}\n";

        let peak_list = NMRPipeReader::parse(content).unwrap();

        assert_eq!(peak_list.n_dimensions, 3);
        assert_eq!(peak_list.peaks.len(), 2);
        assert_eq!(peak_list.dimension_labels, vec!["X", "Y", "Z"]);

        // Check first peak
        assert_eq!(peak_list.peaks[0].shifts, vec![8.256, 120.456, 55.123]);
        assert_eq!(
            peak_list.peaks[0].assignment,
            Some("A10N-H-CA".to_string())
        );

        // Check second peak (? means no assignment)
        assert_eq!(peak_list.peaks[1].assignment, None);
    }

    #[test]
    fn test_parse_nmrpipe_with_comments() {
        let content = "# Comment line\n\
                       VARS   INDEX X_PPM Y_PPM\n\
                       FORMAT %5d %8.3f %8.3f\n\
                       # Another comment\n\
                       \n\
                           1    8.256  120.456\n";

        let peak_list = NMRPipeReader::parse(content).unwrap();

        assert_eq!(peak_list.peaks.len(), 1);
    }

    #[test]
    fn test_parse_empty_nmrpipe() {
        let content = "";
        let result = NMRPipeReader::parse(content);
        assert!(result.is_err());
    }

    #[test]
    fn test_parse_nmrpipe_no_vars() {
        let content = "1    8.256  120.456\n";
        let result = NMRPipeReader::parse(content);
        assert!(result.is_err());
    }

    #[test]
    fn test_parse_nmrpipe_no_ppms() {
        let content = "VARS   INDEX HEIGHT\nFORMAT %5d %+e\n1 +1.234e+07\n";
        let result = NMRPipeReader::parse(content);
        assert!(result.is_err());
    }
}
