//! Core types for amino acid topology definitions

use serde::Deserialize;
use std::fmt;

/// Chemical element
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Deserialize)]
pub enum Element {
    H,
    C,
    N,
    O,
    S,
}

impl Element {
    /// Get the element symbol as a string
    pub fn symbol(&self) -> &'static str {
        match self {
            Element::H => "H",
            Element::C => "C",
            Element::N => "N",
            Element::O => "O",
            Element::S => "S",
        }
    }

    /// Get the atomic number
    pub fn atomic_number(&self) -> u8 {
        match self {
            Element::H => 1,
            Element::C => 6,
            Element::N => 7,
            Element::O => 8,
            Element::S => 16,
        }
    }
}

impl fmt::Display for Element {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.symbol())
    }
}

/// Atom hybridization state
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Hybridization {
    Sp,
    Sp2,
    Sp3,
}

impl Hybridization {
    /// Get expected number of bonds for a carbon with this hybridization
    pub fn carbon_bond_count(&self) -> u8 {
        match self {
            Hybridization::Sp => 2,
            Hybridization::Sp2 => 3,
            Hybridization::Sp3 => 4,
        }
    }
}

impl fmt::Display for Hybridization {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Hybridization::Sp => write!(f, "sp"),
            Hybridization::Sp2 => write!(f, "sp2"),
            Hybridization::Sp3 => write!(f, "sp3"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_element_symbol() {
        assert_eq!(Element::H.symbol(), "H");
        assert_eq!(Element::C.symbol(), "C");
        assert_eq!(Element::N.symbol(), "N");
        assert_eq!(Element::O.symbol(), "O");
        assert_eq!(Element::S.symbol(), "S");
    }

    #[test]
    fn test_element_atomic_number() {
        assert_eq!(Element::H.atomic_number(), 1);
        assert_eq!(Element::C.atomic_number(), 6);
        assert_eq!(Element::S.atomic_number(), 16);
    }

    #[test]
    fn test_hybridization_display() {
        assert_eq!(format!("{}", Hybridization::Sp), "sp");
        assert_eq!(format!("{}", Hybridization::Sp2), "sp2");
        assert_eq!(format!("{}", Hybridization::Sp3), "sp3");
    }

    #[test]
    fn test_hybridization_bond_count() {
        assert_eq!(Hybridization::Sp.carbon_bond_count(), 2);
        assert_eq!(Hybridization::Sp2.carbon_bond_count(), 3);
        assert_eq!(Hybridization::Sp3.carbon_bond_count(), 4);
    }
}
