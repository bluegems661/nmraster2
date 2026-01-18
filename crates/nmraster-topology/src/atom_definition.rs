//! Atom definition and bond structures for amino acid topology

use nmraster_core::AtomName;

use crate::types::{Element, Hybridization};

/// Definition of an atom in an amino acid topology
#[derive(Debug, Clone, PartialEq)]
pub struct AtomDefinition {
    /// Atom name following NEF conventions
    pub name: AtomName,

    /// Chemical element
    pub element: Element,

    /// Hybridization state (primarily for carbons)
    pub hybridization: Option<Hybridization>,

    /// Parent atom this atom is attached to (e.g., H attached to N)
    pub attached_to: Option<AtomName>,

    /// Stereospecific partner (e.g., HB2 and HB3 are partners)
    pub stereo_partner: Option<AtomName>,

    /// Equivalent atom group name (e.g., "HB" for HB1, HB2, HB3 in methyl)
    pub equivalent_group: Option<String>,

    /// Multiplicity for equivalent atoms (e.g., 3 for methyl protons)
    pub multiplicity: Option<u8>,

    /// List of equivalent atom names (e.g., ["HB1", "HB2", "HB3"] for HB%)
    pub equivalent_atoms: Vec<AtomName>,
}

impl AtomDefinition {
    /// Create a new atom definition
    pub fn new(name: AtomName, element: Element) -> Self {
        Self {
            name,
            element,
            hybridization: None,
            attached_to: None,
            stereo_partner: None,
            equivalent_group: None,
            multiplicity: None,
            equivalent_atoms: Vec::new(),
        }
    }

    /// Builder method to set hybridization
    pub fn with_hybridization(mut self, hybridization: Hybridization) -> Self {
        self.hybridization = Some(hybridization);
        self
    }

    /// Builder method to set attached_to
    pub fn with_attached_to(mut self, parent: AtomName) -> Self {
        self.attached_to = Some(parent);
        self
    }

    /// Builder method to set stereo partner
    pub fn with_stereo_partner(mut self, partner: AtomName) -> Self {
        self.stereo_partner = Some(partner);
        self
    }

    /// Builder method to set equivalent group
    pub fn with_equivalent_group(mut self, group: String, multiplicity: u8) -> Self {
        self.equivalent_group = Some(group);
        self.multiplicity = Some(multiplicity);
        self
    }

    /// Builder method to set equivalent atoms
    pub fn with_equivalent_atoms(mut self, atoms: Vec<AtomName>) -> Self {
        self.equivalent_atoms = atoms;
        self
    }

    /// Check if this is a backbone atom
    pub fn is_backbone(&self) -> bool {
        matches!(
            &self.name,
            AtomName::H | AtomName::N | AtomName::CA | AtomName::HA | AtomName::C | AtomName::O
        )
    }

    /// Check if this is a degenerate atom (e.g., HB%)
    pub fn is_degenerate(&self) -> bool {
        self.name.is_degenerate()
    }

    /// Check if this atom has equivalent atoms defined
    pub fn has_equivalents(&self) -> bool {
        !self.equivalent_atoms.is_empty()
    }
}

/// A covalent bond between two atoms
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Bond {
    /// First atom in the bond
    pub atom1: AtomName,

    /// Second atom in the bond
    pub atom2: AtomName,
}

impl Bond {
    /// Create a new bond
    pub fn new(atom1: AtomName, atom2: AtomName) -> Self {
        Self { atom1, atom2 }
    }

    /// Check if this bond involves a specific atom
    pub fn involves(&self, atom: &AtomName) -> bool {
        self.atom1.matches(atom) || self.atom2.matches(atom)
    }

    /// Get the other atom in the bond given one atom
    pub fn other(&self, atom: &AtomName) -> Option<&AtomName> {
        if self.atom1.matches(atom) {
            Some(&self.atom2)
        } else if self.atom2.matches(atom) {
            Some(&self.atom1)
        } else {
            None
        }
    }
}

/// Definition of a chi (sidechain torsion) angle
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ChiAngle {
    /// Name of the angle (e.g., "chi1", "chi2")
    pub name: String,

    /// Four atoms defining the dihedral angle
    pub atoms: [AtomName; 4],
}

impl ChiAngle {
    /// Create a new chi angle definition
    pub fn new(name: impl Into<String>, atoms: [AtomName; 4]) -> Self {
        Self {
            name: name.into(),
            atoms,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{Element, Hybridization};

    #[test]
    fn test_atom_definition_new() {
        let atom = AtomDefinition::new(AtomName::CA, Element::C);
        assert_eq!(atom.name, AtomName::CA);
        assert_eq!(atom.element, Element::C);
        assert!(atom.hybridization.is_none());
    }

    #[test]
    fn test_atom_definition_builder() {
        let atom = AtomDefinition::new(AtomName::CA, Element::C)
            .with_hybridization(Hybridization::Sp3)
            .with_attached_to(AtomName::N);

        assert_eq!(atom.hybridization, Some(Hybridization::Sp3));
        assert_eq!(atom.attached_to, Some(AtomName::N));
    }

    #[test]
    fn test_atom_definition_is_backbone() {
        let ca = AtomDefinition::new(AtomName::CA, Element::C);
        let cb = AtomDefinition::new(AtomName::cb(), Element::C);

        assert!(ca.is_backbone());
        assert!(!cb.is_backbone());
    }

    #[test]
    fn test_bond_involves() {
        let bond = Bond::new(AtomName::CA, AtomName::cb());

        assert!(bond.involves(&AtomName::CA));
        assert!(bond.involves(&AtomName::cb()));
        assert!(!bond.involves(&AtomName::N));
    }

    #[test]
    fn test_bond_other() {
        let bond = Bond::new(AtomName::CA, AtomName::cb());

        assert_eq!(bond.other(&AtomName::CA), Some(&AtomName::cb()));
        assert_eq!(bond.other(&AtomName::cb()), Some(&AtomName::CA));
        assert_eq!(bond.other(&AtomName::N), None);
    }

    #[test]
    fn test_chi_angle() {
        let chi1 = ChiAngle::new(
            "chi1",
            [AtomName::N, AtomName::CA, AtomName::cb(), AtomName::parse("CG")],
        );

        assert_eq!(chi1.name, "chi1");
        assert_eq!(chi1.atoms[0], AtomName::N);
        assert_eq!(chi1.atoms[3], AtomName::parse("CG"));
    }
}
