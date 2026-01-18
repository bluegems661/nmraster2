//! Core types for NMR experiment definitions

use std::fmt;

use serde::Deserialize;

use nmraster_core::AtomName;
use nmraster_topology::Element;

/// NMR-active nucleus
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Deserialize)]
pub enum Nucleus {
    /// Proton (1H)
    H,
    /// Carbon (13C)
    C,
    /// Nitrogen (15N)
    N,
}

impl Nucleus {
    /// Get the standard isotope number for NMR
    pub fn isotope(&self) -> u8 {
        match self {
            Nucleus::H => 1,
            Nucleus::C => 13,
            Nucleus::N => 15,
        }
    }

    /// Get the element for this nucleus
    pub fn element(&self) -> Element {
        match self {
            Nucleus::H => Element::H,
            Nucleus::C => Element::C,
            Nucleus::N => Element::N,
        }
    }
}

impl fmt::Display for Nucleus {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Nucleus::H => write!(f, "1H"),
            Nucleus::C => write!(f, "13C"),
            Nucleus::N => write!(f, "15N"),
        }
    }
}

/// How atoms are selected for a dimension
#[derive(Debug, Clone, PartialEq)]
pub enum AtomSelector {
    /// Specific named atoms (e.g., \[CA\] or \[CA, CB\])
    Specific(Vec<AtomName>),
    /// All atoms of an element (e.g., all carbons)
    ByElement(Element),
    /// Regex-like pattern (e.g., "H\[ABDEG\]*" for sidechain protons)
    Pattern(String),
}

impl AtomSelector {
    /// Check if this selector matches a given atom name
    pub fn matches(&self, atom: &AtomName) -> bool {
        match self {
            AtomSelector::Specific(atoms) => atoms.iter().any(|a| a.matches(atom)),
            AtomSelector::ByElement(element) => match element {
                Element::H => atom.is_proton(),
                Element::C => atom.is_carbon(),
                Element::N => atom.is_nitrogen(),
                _ => false,
            },
            AtomSelector::Pattern(pattern) => {
                // Simple pattern matching - for now just prefix match
                // TODO: Implement full regex-like matching if needed
                let atom_str = atom.as_str();
                if pattern.ends_with('*') {
                    let prefix = &pattern[..pattern.len() - 1];
                    atom_str.starts_with(prefix)
                } else {
                    atom_str == pattern
                }
            }
        }
    }

    /// Get the specific atoms if this is a Specific selector
    pub fn atoms(&self) -> Option<&[AtomName]> {
        match self {
            AtomSelector::Specific(atoms) => Some(atoms),
            _ => None,
        }
    }
}

/// Residue offset for magnetization transfer
#[derive(Debug, Clone, PartialEq)]
pub enum ResidueOffset {
    /// Same residue (i) - intra-residue
    Intra,
    /// Offset residue - inter-residue (typically i-1)
    Inter(i32),
    /// Both intra and inter with relative intensity weight
    Both {
        /// Relative weight of intra vs inter (0.0-1.0)
        /// 0.7 means intra is ~2.3x stronger than inter
        intra_weight: f64,
    },
}

impl ResidueOffset {
    /// Check if this offset includes intra-residue transfers
    pub fn has_intra(&self) -> bool {
        matches!(self, ResidueOffset::Intra | ResidueOffset::Both { .. })
    }

    /// Check if this offset includes inter-residue transfers
    pub fn has_inter(&self) -> bool {
        matches!(self, ResidueOffset::Inter(_) | ResidueOffset::Both { .. })
    }

    /// Get the intra weight (1.0 for Intra, 0.0 for Inter, specified for Both)
    pub fn intra_weight(&self) -> f64 {
        match self {
            ResidueOffset::Intra => 1.0,
            ResidueOffset::Inter(_) => 0.0,
            ResidueOffset::Both { intra_weight } => *intra_weight,
        }
    }

    /// Get the inter weight (0.0 for Intra, 1.0 for Inter, 1-intra_weight for Both)
    pub fn inter_weight(&self) -> f64 {
        match self {
            ResidueOffset::Intra => 0.0,
            ResidueOffset::Inter(_) => 1.0,
            ResidueOffset::Both { intra_weight } => 1.0 - intra_weight,
        }
    }
}

/// Type of magnetization transfer
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum TransferType {
    /// One-bond J-coupling (e.g., HSQC, 1J(N-H) ~92 Hz)
    OneBond,
    /// Two-bond J-coupling (e.g., 2J(N-CA) ~7 Hz)
    TwoBond,
    /// Relay transfer through intermediate atom
    Relay,
    /// TOCSY isotropic mixing
    TOCSY,
    /// NOE through-space transfer
    NOE,
}

impl fmt::Display for TransferType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            TransferType::OneBond => write!(f, "1J"),
            TransferType::TwoBond => write!(f, "2J"),
            TransferType::Relay => write!(f, "relay"),
            TransferType::TOCSY => write!(f, "TOCSY"),
            TransferType::NOE => write!(f, "NOE"),
        }
    }
}

/// Isotope labeling requirements for an experiment
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Deserialize)]
pub enum LabelingScheme {
    /// Natural abundance (no labeling required)
    Natural,
    /// 15N labeling only
    N15,
    /// 13C labeling only
    C13,
    /// Double labeling (15N and 13C)
    N15C13,
    /// Deuterated sample
    Deuterated,
    /// Triple labeling (2H, 13C, 15N)
    TripleLabel,
}

impl LabelingScheme {
    /// Check if this scheme includes 15N labeling
    pub fn has_n15(&self) -> bool {
        matches!(
            self,
            LabelingScheme::N15 | LabelingScheme::N15C13 | LabelingScheme::TripleLabel
        )
    }

    /// Check if this scheme includes 13C labeling
    pub fn has_c13(&self) -> bool {
        matches!(
            self,
            LabelingScheme::C13 | LabelingScheme::N15C13 | LabelingScheme::TripleLabel
        )
    }

    /// Check if this scheme includes deuteration
    pub fn has_deuteration(&self) -> bool {
        matches!(
            self,
            LabelingScheme::Deuterated | LabelingScheme::TripleLabel
        )
    }

    /// Check if a scheme satisfies the requirements of another
    pub fn satisfies(&self, required: LabelingScheme) -> bool {
        match required {
            LabelingScheme::Natural => true,
            LabelingScheme::N15 => self.has_n15(),
            LabelingScheme::C13 => self.has_c13(),
            LabelingScheme::N15C13 => self.has_n15() && self.has_c13(),
            LabelingScheme::Deuterated => self.has_deuteration(),
            LabelingScheme::TripleLabel => {
                self.has_n15() && self.has_c13() && self.has_deuteration()
            }
        }
    }
}

impl fmt::Display for LabelingScheme {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            LabelingScheme::Natural => write!(f, "natural"),
            LabelingScheme::N15 => write!(f, "15N"),
            LabelingScheme::C13 => write!(f, "13C"),
            LabelingScheme::N15C13 => write!(f, "15N/13C"),
            LabelingScheme::Deuterated => write!(f, "2H"),
            LabelingScheme::TripleLabel => write!(f, "2H/13C/15N"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_nucleus_isotope() {
        assert_eq!(Nucleus::H.isotope(), 1);
        assert_eq!(Nucleus::C.isotope(), 13);
        assert_eq!(Nucleus::N.isotope(), 15);
    }

    #[test]
    fn test_nucleus_element() {
        assert_eq!(Nucleus::H.element(), Element::H);
        assert_eq!(Nucleus::C.element(), Element::C);
        assert_eq!(Nucleus::N.element(), Element::N);
    }

    #[test]
    fn test_atom_selector_specific() {
        let selector = AtomSelector::Specific(vec![AtomName::CA, AtomName::cb()]);

        assert!(selector.matches(&AtomName::CA));
        assert!(selector.matches(&AtomName::cb()));
        assert!(!selector.matches(&AtomName::N));
    }

    #[test]
    fn test_atom_selector_by_element() {
        let selector = AtomSelector::ByElement(Element::C);

        assert!(selector.matches(&AtomName::CA));
        assert!(selector.matches(&AtomName::cb()));
        assert!(!selector.matches(&AtomName::H));
        assert!(!selector.matches(&AtomName::N));
    }

    #[test]
    fn test_atom_selector_pattern() {
        let selector = AtomSelector::Pattern("HB*".to_string());

        assert!(selector.matches(&AtomName::parse("HB2")));
        assert!(selector.matches(&AtomName::parse("HB3")));
        assert!(!selector.matches(&AtomName::parse("HG2")));
    }

    #[test]
    fn test_residue_offset_weights() {
        assert_eq!(ResidueOffset::Intra.intra_weight(), 1.0);
        assert_eq!(ResidueOffset::Intra.inter_weight(), 0.0);

        assert_eq!(ResidueOffset::Inter(-1).intra_weight(), 0.0);
        assert_eq!(ResidueOffset::Inter(-1).inter_weight(), 1.0);

        let both = ResidueOffset::Both { intra_weight: 0.7 };
        assert_eq!(both.intra_weight(), 0.7);
        assert!((both.inter_weight() - 0.3).abs() < 1e-10);
    }

    #[test]
    fn test_residue_offset_has_methods() {
        assert!(ResidueOffset::Intra.has_intra());
        assert!(!ResidueOffset::Intra.has_inter());

        assert!(!ResidueOffset::Inter(-1).has_intra());
        assert!(ResidueOffset::Inter(-1).has_inter());

        let both = ResidueOffset::Both { intra_weight: 0.7 };
        assert!(both.has_intra());
        assert!(both.has_inter());
    }

    #[test]
    fn test_labeling_scheme_satisfies() {
        assert!(LabelingScheme::N15C13.satisfies(LabelingScheme::N15));
        assert!(LabelingScheme::N15C13.satisfies(LabelingScheme::C13));
        assert!(LabelingScheme::N15C13.satisfies(LabelingScheme::N15C13));
        assert!(!LabelingScheme::N15.satisfies(LabelingScheme::N15C13));
        assert!(LabelingScheme::TripleLabel.satisfies(LabelingScheme::N15C13));
    }

    #[test]
    fn test_transfer_type_display() {
        assert_eq!(format!("{}", TransferType::OneBond), "1J");
        assert_eq!(format!("{}", TransferType::TwoBond), "2J");
        assert_eq!(format!("{}", TransferType::TOCSY), "TOCSY");
    }
}
