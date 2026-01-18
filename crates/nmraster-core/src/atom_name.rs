//! Atom naming following NEF conventions

use std::fmt;

/// Atom name following NEF (NMR Exchange Format) conventions
///
/// Supports:
/// - Standard backbone atoms: H, N, CA, HA, C, O
/// - Stereospecific atoms: HB2, HB3
/// - Non-stereospecific atoms: HBx, HBy
/// - Degenerate (equivalent) atoms: HB%, HG1%
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum AtomName {
    // Backbone atoms
    H,   // Amide proton
    N,   // Amide nitrogen
    CA,  // Alpha carbon
    HA,  // Alpha proton (non-glycine)
    HA2, // Glycine alpha proton 2
    HA3, // Glycine alpha proton 3
    C,   // Carbonyl carbon (C')
    O,   // Carbonyl oxygen

    // Named sidechain and other atoms
    // Using String to support CB, HB2, HB3, HBx, HBy, HB%, CG, CG1, CG2, etc.
    Named(String),
}

impl AtomName {
    /// Create a backbone H atom
    pub fn h() -> Self {
        AtomName::H
    }

    /// Create a backbone N atom
    pub fn n() -> Self {
        AtomName::N
    }

    /// Create a CA atom
    pub fn ca() -> Self {
        AtomName::CA
    }

    /// Create a CB atom
    pub fn cb() -> Self {
        AtomName::Named("CB".to_string())
    }

    /// Parse an atom name from a string
    pub fn parse(name: &str) -> Self {
        match name.to_uppercase().as_str() {
            "H" | "HN" => AtomName::H,
            "N" => AtomName::N,
            "CA" => AtomName::CA,
            "HA" => AtomName::HA,
            "HA2" => AtomName::HA2,
            "HA3" => AtomName::HA3,
            "C" | "CO" | "C'" => AtomName::C,
            "O" => AtomName::O,
            other => AtomName::Named(other.to_uppercase()),
        }
    }

    /// Check if this is a degenerate (equivalent) atom name
    ///
    /// Degenerate names end with '%' and represent overlapping/equivalent atoms
    /// e.g., HB% for methyl protons, HG1% for valine methyl
    pub fn is_degenerate(&self) -> bool {
        match self {
            AtomName::Named(name) => name.ends_with('%'),
            _ => false,
        }
    }

    /// Check if this is a non-stereospecific atom name
    ///
    /// Non-stereospecific names end with 'x' or 'y' and represent
    /// prochiral atoms that haven't been stereospecifically assigned
    /// e.g., HBx, HBy
    pub fn is_non_stereospecific(&self) -> bool {
        match self {
            AtomName::Named(name) => {
                name.ends_with('x') || name.ends_with('X') || name.ends_with('y') || name.ends_with('Y')
            }
            _ => false,
        }
    }

    /// Check if this is a carbon atom
    pub fn is_carbon(&self) -> bool {
        match self {
            AtomName::CA | AtomName::C => true,
            AtomName::Named(name) => {
                name.starts_with('C') && !name.starts_with("CO")
            }
            _ => false,
        }
    }

    /// Check if this is a proton
    pub fn is_proton(&self) -> bool {
        match self {
            AtomName::H | AtomName::HA | AtomName::HA2 | AtomName::HA3 => true,
            AtomName::Named(name) => name.starts_with('H'),
            _ => false,
        }
    }

    /// Check if this is a nitrogen atom
    pub fn is_nitrogen(&self) -> bool {
        match self {
            AtomName::N => true,
            AtomName::Named(name) => {
                name.starts_with('N') && name != "N"
            }
            _ => false,
        }
    }

    /// Check if two atom names could refer to the same atom
    ///
    /// This handles degenerate and non-stereospecific matching:
    /// - HB% matches HB1, HB2, HB3
    /// - HBx matches HB2 or HB3
    /// - Exact names match only themselves
    pub fn matches(&self, other: &AtomName) -> bool {
        if self == other {
            return true;
        }

        // Extract string representations
        let self_str = self.as_str();
        let other_str = other.as_str();

        // Degenerate matching: HB% matches HB1, HB2, HB3
        if let Some(prefix) = self_str.strip_suffix('%') {
            return other_str.starts_with(prefix);
        }
        if let Some(prefix) = other_str.strip_suffix('%') {
            return self_str.starts_with(prefix);
        }

        // Non-stereospecific matching: HBX/HBY match HB2/HB3
        // Note: atom names are stored uppercase, so check for 'X'/'Y'
        let self_ends_xy = self_str.ends_with('X') || self_str.ends_with('Y')
            || self_str.ends_with('x') || self_str.ends_with('y');
        let other_ends_xy = other_str.ends_with('X') || other_str.ends_with('Y')
            || other_str.ends_with('x') || other_str.ends_with('y');

        if self_ends_xy && self_str.len() > 1 {
            let prefix = &self_str[..self_str.len() - 1];
            if other_str.starts_with(prefix)
                && other_str.len() == prefix.len() + 1
                && other_str.chars().last().is_some_and(|c| c.is_ascii_digit())
            {
                return true;
            }
        }
        if other_ends_xy && other_str.len() > 1 {
            let prefix = &other_str[..other_str.len() - 1];
            if self_str.starts_with(prefix)
                && self_str.len() == prefix.len() + 1
                && self_str.chars().last().is_some_and(|c| c.is_ascii_digit())
            {
                return true;
            }
        }

        false
    }

    /// Get the string representation
    pub fn as_str(&self) -> &str {
        match self {
            AtomName::H => "H",
            AtomName::N => "N",
            AtomName::CA => "CA",
            AtomName::HA => "HA",
            AtomName::HA2 => "HA2",
            AtomName::HA3 => "HA3",
            AtomName::C => "C",
            AtomName::O => "O",
            AtomName::Named(s) => s.as_str(),
        }
    }
}

impl fmt::Display for AtomName {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.as_str())
    }
}

impl From<&str> for AtomName {
    fn from(s: &str) -> Self {
        AtomName::parse(s)
    }
}

impl From<String> for AtomName {
    fn from(s: String) -> Self {
        AtomName::parse(&s)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_backbone_atoms() {
        assert_eq!(AtomName::h(), AtomName::H);
        assert_eq!(AtomName::n(), AtomName::N);
        assert_eq!(AtomName::ca(), AtomName::CA);
    }

    #[test]
    fn test_parse() {
        assert_eq!(AtomName::parse("H"), AtomName::H);
        assert_eq!(AtomName::parse("HN"), AtomName::H);
        assert_eq!(AtomName::parse("N"), AtomName::N);
        assert_eq!(AtomName::parse("CA"), AtomName::CA);
        assert_eq!(AtomName::parse("C"), AtomName::C);
        assert_eq!(AtomName::parse("CO"), AtomName::C);
        assert_eq!(AtomName::parse("CB"), AtomName::Named("CB".to_string()));
    }

    #[test]
    fn test_is_degenerate() {
        assert!(AtomName::parse("HB%").is_degenerate());
        assert!(AtomName::parse("HG1%").is_degenerate());
        assert!(!AtomName::parse("HB2").is_degenerate());
        assert!(!AtomName::CA.is_degenerate());
    }

    #[test]
    fn test_is_non_stereospecific() {
        assert!(AtomName::parse("HBx").is_non_stereospecific());
        assert!(AtomName::parse("HBy").is_non_stereospecific());
        assert!(!AtomName::parse("HB2").is_non_stereospecific());
        assert!(!AtomName::parse("HB%").is_non_stereospecific());
    }

    #[test]
    fn test_is_carbon() {
        assert!(AtomName::CA.is_carbon());
        assert!(AtomName::C.is_carbon());
        assert!(AtomName::cb().is_carbon());
        assert!(AtomName::parse("CG").is_carbon());
        assert!(!AtomName::H.is_carbon());
        assert!(!AtomName::N.is_carbon());
    }

    #[test]
    fn test_is_proton() {
        assert!(AtomName::H.is_proton());
        assert!(AtomName::HA.is_proton());
        assert!(AtomName::parse("HB2").is_proton());
        assert!(!AtomName::CA.is_proton());
        assert!(!AtomName::N.is_proton());
    }

    #[test]
    fn test_matches_exact() {
        assert!(AtomName::CA.matches(&AtomName::CA));
        assert!(AtomName::H.matches(&AtomName::H));
        assert!(!AtomName::CA.matches(&AtomName::cb()));
    }

    #[test]
    fn test_matches_degenerate() {
        let hb_degen = AtomName::parse("HB%");
        let hb1 = AtomName::parse("HB1");
        let hb2 = AtomName::parse("HB2");
        let hg1 = AtomName::parse("HG1");

        assert!(hb_degen.matches(&hb1));
        assert!(hb_degen.matches(&hb2));
        assert!(!hb_degen.matches(&hg1));
    }

    #[test]
    fn test_matches_non_stereospecific() {
        let hbx = AtomName::parse("HBx");
        let hb2 = AtomName::parse("HB2");
        let hb3 = AtomName::parse("HB3");
        let hg2 = AtomName::parse("HG2");

        assert!(hbx.matches(&hb2));
        assert!(hbx.matches(&hb3));
        assert!(!hbx.matches(&hg2));
    }

    #[test]
    fn test_display() {
        assert_eq!(format!("{}", AtomName::CA), "CA");
        assert_eq!(format!("{}", AtomName::cb()), "CB");
        assert_eq!(format!("{}", AtomName::parse("HB%")), "HB%");
    }
}
