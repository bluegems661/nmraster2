//! NEF file writer

use crate::error::IoResult;
use super::types::{NefFile, NefSaveframe, NefLoop};
use std::fs;
use std::path::Path;

/// NEF file writer
pub struct NefWriter;

impl NefWriter {
    /// Write a NEF file to disk
    pub fn write_file(nef: &NefFile, path: &Path) -> IoResult<()> {
        let content = Self::format_nef(nef)?;
        fs::write(path, content)?;
        Ok(())
    }

    /// Format a NEF file as a string
    pub fn format_nef(nef: &NefFile) -> IoResult<String> {
        let mut output = String::new();

        // Write data block header
        output.push_str(&format!("data_{}\n\n", nef.data_block_name));

        // Write each saveframe
        for saveframe in &nef.saveframes {
            output.push_str(&Self::format_saveframe(saveframe)?);
            output.push('\n');
        }

        Ok(output)
    }

    /// Format a saveframe
    fn format_saveframe(saveframe: &NefSaveframe) -> IoResult<String> {
        let mut output = String::new();

        // Saveframe header
        output.push_str(&format!("save_{}\n", saveframe.framecode));

        // Write tags
        for (key, value) in &saveframe.tags {
            output.push_str(&format!("    {} {}\n",
                key,
                Self::format_value(value)));
        }

        // Write loops
        for loop_ in &saveframe.loops {
            output.push('\n');
            output.push_str(&Self::format_loop(loop_)?);
        }

        // Saveframe footer
        output.push_str("save_\n");

        Ok(output)
    }

    /// Format a loop
    fn format_loop(loop_: &NefLoop) -> IoResult<String> {
        let mut output = String::new();

        // Loop header
        output.push_str("    loop_\n");

        // Column names
        for tag in &loop_.tags {
            output.push_str(&format!("        {}\n", tag));
        }
        output.push('\n');

        // Data rows
        for row in &loop_.rows {
            output.push_str("        ");
            for (i, value) in row.iter().enumerate() {
                if i > 0 {
                    output.push(' ');
                }
                output.push_str(&Self::format_value(value));
            }
            output.push('\n');
        }

        output.push_str("    stop_\n");

        Ok(output)
    }

    /// Format a value (quote if necessary)
    fn format_value(value: &str) -> String {
        // Check if value needs quoting
        if value.is_empty()
            || value.contains(char::is_whitespace)
            || value.starts_with('#')
            || value.starts_with('_')
            || value.starts_with('$')
            || value.starts_with('[')
            || value == "."
            || value == "?"
        {
            // Use single quotes for simple strings
            if !value.contains('\'') && !value.contains('\n') {
                format!("'{}'", value)
            } else {
                // Use double quotes
                format!("\"{}\"", value.replace('"', "\\\""))
            }
        } else {
            // No quoting needed
            value.to_string()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_format_value() {
        assert_eq!(NefWriter::format_value("simple"), "simple");
        assert_eq!(NefWriter::format_value("123.45"), "123.45");
        assert_eq!(NefWriter::format_value("with space"), "'with space'");
        assert_eq!(NefWriter::format_value("."), "'.'");
        assert_eq!(NefWriter::format_value("_tag"), "'_tag'");
    }

    #[test]
    fn test_write_simple_nef() {
        let mut nef = NefFile::new("nef_test".to_string());

        let mut saveframe = NefSaveframe::new(
            "nef_molecular_system".to_string(),
            "nef_molecular_system".to_string()
        );
        saveframe.add_tag("_nef_molecular_system.sf_category".to_string(),
                         "nef_molecular_system".to_string());

        let mut loop_ = NefLoop::new(vec![
            "_nef_sequence.index".to_string(),
            "_nef_sequence.residue_name".to_string(),
        ]);
        loop_.add_row(vec!["1".to_string(), "MET".to_string()]);
        loop_.add_row(vec!["2".to_string(), "ALA".to_string()]);

        saveframe.add_loop(loop_);
        nef.saveframes.push(saveframe);

        let content = NefWriter::format_nef(&nef).unwrap();

        assert!(content.contains("data_nef_test"));
        assert!(content.contains("save_nef_molecular_system"));
        assert!(content.contains("_nef_sequence.index"));
        assert!(content.contains("MET"));
        assert!(content.contains("ALA"));
    }
}
