//! STAR format parser for NEF files
//!
//! NEF uses STAR-like syntax (similar to mmCIF/NMR-STAR).
//! This is a simple but functional parser for the subset needed by NEF.

use crate::error::{IoError, IoResult};
use super::types::{NefFile, NefSaveframe, NefLoop};

/// Token types in STAR format
#[derive(Debug, Clone, PartialEq)]
enum Token {
    DataBlock(String),      // data_nef_protein
    SaveFrame(String),      // save_nef_molecular_system
    SaveEnd,                // save_
    LoopStart,              // loop_
    LoopEnd,                // stop_
    Tag(String),            // _nef_sequence.index
    Value(String),          // Any value (string, number, etc.)
}

/// STAR format parser
pub struct StarParser {
    content: String,
    pos: usize,
}

impl StarParser {
    /// Create a new parser for the given content
    pub fn new(content: String) -> Self {
        Self { content, pos: 0 }
    }

    /// Parse the entire content into a NefFile
    pub fn parse(&mut self) -> IoResult<NefFile> {
        let mut nef_file = None;

        while !self.is_eof() {
            self.skip_whitespace_and_comments();
            if self.is_eof() {
                break;
            }

            let token = self.next_token()?;

            match token {
                Token::DataBlock(name) => {
                    if nef_file.is_some() {
                        return Err(IoError::NefParse("Multiple data blocks not supported".to_string()));
                    }

                    let mut file = NefFile::new(name);

                    // Parse saveframes until EOF or next data block
                    while !self.is_eof() {
                        self.skip_whitespace_and_comments();
                        if self.is_eof() {
                            break;
                        }

                        // Check if next token is a data block (end of this block)
                        if self.peek_next_is_data_block() {
                            break;
                        }

                        let saveframe = self.parse_saveframe()?;
                        file.saveframes.push(saveframe);
                    }

                    nef_file = Some(file);
                }
                _ => {
                    return Err(IoError::NefParse(format!("Expected data block, got {:?}", token)));
                }
            }
        }

        nef_file.ok_or_else(|| IoError::NefParse("No data block found".to_string()))
    }

    /// Parse a single saveframe
    fn parse_saveframe(&mut self) -> IoResult<NefSaveframe> {
        let token = self.next_token()?;

        let framecode = match token {
            Token::SaveFrame(name) => name,
            _ => return Err(IoError::NefParse(format!("Expected save frame, got {:?}", token))),
        };

        // Extract category from tags or use framecode as fallback
        let mut saveframe = NefSaveframe::new(framecode.clone(), framecode.clone());

        // Parse contents until save_
        while !self.is_eof() {
            self.skip_whitespace_and_comments();
            if self.is_eof() {
                return Err(IoError::NefParse("Unexpected EOF in saveframe".to_string()));
            }

            let token = self.next_token()?;

            match token {
                Token::SaveEnd => break,
                Token::Tag(tag_name) => {
                    // Read the value
                    let value = self.next_value()?;

                    // Check if this is the sf_category tag
                    if tag_name.ends_with(".sf_category") || tag_name == "_sf_category" {
                        saveframe.category = value.clone();
                    }

                    saveframe.add_tag(tag_name, value);
                }
                Token::LoopStart => {
                    let loop_ = self.parse_loop()?;
                    saveframe.add_loop(loop_);
                }
                _ => {
                    return Err(IoError::NefParse(format!("Unexpected token in saveframe: {:?}", token)));
                }
            }
        }

        Ok(saveframe)
    }

    /// Parse a loop (table)
    fn parse_loop(&mut self) -> IoResult<NefLoop> {
        // Read column names (tags)
        let mut tags = Vec::new();

        loop {
            self.skip_whitespace_and_comments();
            if self.is_eof() {
                return Err(IoError::NefParse("Unexpected EOF in loop".to_string()));
            }

            // Check if we've reached the data (non-tag token)
            let next_char = self.peek_char();
            if next_char != Some('_') {
                break;
            }

            let token = self.next_token()?;
            match token {
                Token::Tag(tag_name) => tags.push(tag_name),
                _ => break,
            }
        }

        if tags.is_empty() {
            return Err(IoError::NefParse("Loop has no column tags".to_string()));
        }

        let n_cols = tags.len();
        let mut loop_ = NefLoop::new(tags);

        // Read data rows until stop_ or save_
        let mut current_row = Vec::new();

        while !self.is_eof() {
            self.skip_whitespace_and_comments();
            if self.is_eof() {
                break;
            }

            // Check for loop end or saveframe end
            if self.peek_keyword("stop_") || self.peek_keyword("save_") {
                break;
            }

            // Read a value
            let value = self.next_value()?;
            current_row.push(value);

            // If we've collected enough values for a row, add it
            if current_row.len() == n_cols {
                loop_.add_row(current_row.clone());
                current_row.clear();
            }
        }

        // Check if we have a partial row
        if !current_row.is_empty() {
            return Err(IoError::NefParse(format!(
                "Loop has incomplete row: expected {} columns, got {}",
                n_cols, current_row.len()
            )));
        }

        // Consume stop_ if present (optional in NEF)
        self.skip_whitespace_and_comments();
        if self.peek_keyword("stop_") {
            self.consume_keyword("stop_");
        }

        Ok(loop_)
    }

    /// Get the next token
    fn next_token(&mut self) -> IoResult<Token> {
        self.skip_whitespace_and_comments();

        if self.is_eof() {
            return Err(IoError::NefParse("Unexpected EOF".to_string()));
        }

        let ch = self.peek_char().unwrap();

        if ch == 'd' && self.peek_keyword("data_") {
            self.consume_keyword("data_");
            let name = self.read_identifier()?;
            Ok(Token::DataBlock(name))
        } else if ch == 's' {
            if self.peek_keyword("save_") {
                self.consume_keyword("save_");
                // Check if this is save_ (end) or save_name (start)
                self.skip_whitespace();
                if self.is_eof() || self.peek_char() == Some('#') || self.peek_char() == Some('\n') {
                    Ok(Token::SaveEnd)
                } else {
                    let name = self.read_identifier()?;
                    Ok(Token::SaveFrame(name))
                }
            } else if self.peek_keyword("stop_") {
                self.consume_keyword("stop_");
                Ok(Token::LoopEnd)
            } else {
                Err(IoError::NefParse(format!("Unknown keyword starting with 's' at position {}", self.pos)))
            }
        } else if ch == 'l' && self.peek_keyword("loop_") {
            self.consume_keyword("loop_");
            Ok(Token::LoopStart)
        } else if ch == '_' {
            let tag_name = self.read_tag()?;
            Ok(Token::Tag(tag_name))
        } else {
            let value = self.read_value()?;
            Ok(Token::Value(value))
        }
    }

    /// Read the next value (for loop data or tag values)
    fn next_value(&mut self) -> IoResult<String> {
        self.skip_whitespace_and_comments();
        self.read_value()
    }

    /// Read an identifier (for data block or saveframe names)
    fn read_identifier(&mut self) -> IoResult<String> {
        let mut ident = String::new();

        while let Some(ch) = self.peek_char() {
            if ch.is_whitespace() || ch == '#' {
                break;
            }
            ident.push(ch);
            self.advance();
        }

        if ident.is_empty() {
            return Err(IoError::NefParse("Empty identifier".to_string()));
        }

        Ok(ident)
    }

    /// Read a tag name (starts with _)
    fn read_tag(&mut self) -> IoResult<String> {
        if self.peek_char() != Some('_') {
            return Err(IoError::NefParse("Tag must start with underscore".to_string()));
        }

        let mut tag = String::new();
        tag.push('_');
        self.advance();

        while let Some(ch) = self.peek_char() {
            if ch.is_whitespace() || ch == '#' {
                break;
            }
            tag.push(ch);
            self.advance();
        }

        Ok(tag)
    }

    /// Read a value (can be quoted, multiline, or unquoted)
    fn read_value(&mut self) -> IoResult<String> {
        let ch = self.peek_char().ok_or_else(|| IoError::NefParse("Unexpected EOF reading value".to_string()))?;

        if ch == '\'' || ch == '"' {
            // Quoted string
            self.read_quoted_string()
        } else if ch == ';' {
            // Multiline string
            self.read_multiline_string()
        } else if ch == '.' {
            // Missing value
            self.advance();
            Ok(".".to_string())
        } else if ch == '?' {
            // Unknown value
            self.advance();
            Ok("?".to_string())
        } else {
            // Unquoted value (whitespace-terminated)
            let mut value = String::new();
            while let Some(ch) = self.peek_char() {
                if ch.is_whitespace() || ch == '#' {
                    break;
                }
                value.push(ch);
                self.advance();
            }
            Ok(value)
        }
    }

    /// Read a quoted string ('...' or "...")
    fn read_quoted_string(&mut self) -> IoResult<String> {
        let quote_char = self.peek_char().unwrap();
        self.advance(); // Skip opening quote

        let mut value = String::new();
        let mut escaped = false;

        while let Some(ch) = self.peek_char() {
            if escaped {
                value.push(ch);
                escaped = false;
                self.advance();
            } else if ch == '\\' {
                escaped = true;
                self.advance();
            } else if ch == quote_char {
                self.advance(); // Skip closing quote
                return Ok(value);
            } else {
                value.push(ch);
                self.advance();
            }
        }

        Err(IoError::NefParse("Unterminated quoted string".to_string()))
    }

    /// Read a multiline string (;...;)
    fn read_multiline_string(&mut self) -> IoResult<String> {
        self.advance(); // Skip opening ;
        self.advance(); // Skip newline after ;

        let mut value = String::new();

        while let Some(ch) = self.peek_char() {
            if ch == ';' && (value.is_empty() || value.ends_with('\n')) {
                self.advance(); // Skip closing ;
                // Remove trailing newline
                if value.ends_with('\n') {
                    value.pop();
                }
                return Ok(value);
            }
            value.push(ch);
            self.advance();
        }

        Err(IoError::NefParse("Unterminated multiline string".to_string()))
    }

    /// Skip whitespace and comments
    fn skip_whitespace_and_comments(&mut self) {
        while let Some(ch) = self.peek_char() {
            if ch.is_whitespace() {
                self.advance();
            } else if ch == '#' {
                // Skip comment until end of line
                while let Some(ch) = self.peek_char() {
                    self.advance();
                    if ch == '\n' {
                        break;
                    }
                }
            } else {
                break;
            }
        }
    }

    /// Skip whitespace only (not comments)
    fn skip_whitespace(&mut self) {
        while let Some(ch) = self.peek_char() {
            if ch.is_whitespace() {
                self.advance();
            } else {
                break;
            }
        }
    }

    /// Check if a keyword starts at the current position
    fn peek_keyword(&self, keyword: &str) -> bool {
        let remaining = &self.content[self.pos..];
        remaining.starts_with(keyword)
    }

    /// Consume a keyword (assumes peek_keyword returned true)
    fn consume_keyword(&mut self, keyword: &str) {
        self.pos += keyword.len();
    }

    /// Check if next token is a data block
    fn peek_next_is_data_block(&mut self) -> bool {
        let saved_pos = self.pos;
        self.skip_whitespace_and_comments();
        let is_data = self.peek_keyword("data_");
        self.pos = saved_pos;
        is_data
    }

    /// Peek at the current character without consuming
    fn peek_char(&self) -> Option<char> {
        self.content[self.pos..].chars().next()
    }

    /// Advance by one character
    fn advance(&mut self) {
        if let Some(ch) = self.peek_char() {
            self.pos += ch.len_utf8();
        }
    }

    /// Check if we've reached the end of the content
    fn is_eof(&self) -> bool {
        self.pos >= self.content.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_simple_nef() {
        let content = r#"
data_nef_test

save_nef_molecular_system
    _nef_molecular_system.sf_category nef_molecular_system
    _nef_molecular_system.sf_framecode nef_molecular_system
save_
"#;

        let mut parser = StarParser::new(content.to_string());
        let nef = parser.parse().unwrap();

        assert_eq!(nef.data_block_name, "nef_test");
        assert_eq!(nef.saveframes.len(), 1);
        assert_eq!(nef.saveframes[0].framecode, "nef_molecular_system");
        assert_eq!(nef.saveframes[0].category, "nef_molecular_system");
    }

    #[test]
    fn test_parse_loop() {
        let content = r#"
data_nef_test

save_nef_sequence
    _nef_sequence.sf_category nef_molecular_system

    loop_
        _nef_sequence.index
        _nef_sequence.chain_code
        _nef_sequence.residue_name

        1 A MET
        2 A GLN
        3 A ALA
    stop_
save_
"#;

        let mut parser = StarParser::new(content.to_string());
        let nef = parser.parse().unwrap();

        assert_eq!(nef.saveframes.len(), 1);
        let saveframe = &nef.saveframes[0];
        assert_eq!(saveframe.loops.len(), 1);

        let loop_ = &saveframe.loops[0];
        assert_eq!(loop_.tags.len(), 3);
        assert_eq!(loop_.rows.len(), 3);
        assert_eq!(loop_.rows[0], vec!["1", "A", "MET"]);
        assert_eq!(loop_.rows[1], vec!["2", "A", "GLN"]);
        assert_eq!(loop_.rows[2], vec!["3", "A", "ALA"]);
    }

    #[test]
    fn test_parse_quoted_strings() {
        let content = r#"
data_nef_test

save_test
    _test.single_quoted 'hello world'
    _test.double_quoted "test value"
save_
"#;

        let mut parser = StarParser::new(content.to_string());
        let nef = parser.parse().unwrap();

        let saveframe = &nef.saveframes[0];
        assert_eq!(saveframe.tags.get("_test.single_quoted"), Some(&"hello world".to_string()));
        assert_eq!(saveframe.tags.get("_test.double_quoted"), Some(&"test value".to_string()));
    }

    #[test]
    fn test_skip_comments() {
        let content = r#"
# This is a comment
data_nef_test  # Another comment

# Comment line
save_test
    _test.value 123  # Inline comment
save_
"#;

        let mut parser = StarParser::new(content.to_string());
        let nef = parser.parse().unwrap();

        assert_eq!(nef.data_block_name, "nef_test");
        assert_eq!(nef.saveframes.len(), 1);
    }
}
