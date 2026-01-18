//! NEF file reader

use crate::error::IoResult;
use super::parser::StarParser;
use super::types::NefFile;
use std::fs;
use std::path::Path;

/// NEF file reader
pub struct NefReader;

impl NefReader {
    /// Read a NEF file from disk
    pub fn read_file(path: &Path) -> IoResult<NefFile> {
        let content = fs::read_to_string(path)?;
        Self::parse_string(&content)
    }

    /// Parse a NEF file from a string
    pub fn parse_string(content: &str) -> IoResult<NefFile> {
        let mut parser = StarParser::new(content.to_string());
        parser.parse()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_minimal_nef() {
        let content = r#"
data_nef_minimal

save_nef_molecular_system
    _nef_molecular_system.sf_category nef_molecular_system
    _nef_molecular_system.sf_framecode nef_molecular_system

    loop_
        _nef_sequence.index
        _nef_sequence.chain_code
        _nef_sequence.sequence_code
        _nef_sequence.residue_name
        _nef_sequence.linking

        1 A 1 MET start
        2 A 2 GLN middle
        3 A 3 ILE middle
        4 A 4 PHE end
    stop_
save_
"#;

        let nef = NefReader::parse_string(content).unwrap();
        assert_eq!(nef.data_block_name, "nef_minimal");

        // Extract sequence
        let sequence = nef.extract_sequence().unwrap();
        assert_eq!(sequence, "MQIF");
    }
}
