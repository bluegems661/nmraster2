//! AminoAcidTopology struct and query methods

use std::collections::HashMap;

use nmraster_core::{AminoAcid, AtomName};

use crate::atom_definition::{AtomDefinition, Bond, ChiAngle};
use crate::types::Element;

/// Complete topology definition for an amino acid
#[derive(Debug, Clone)]
pub struct AminoAcidTopology {
    /// Amino acid type
    pub code: AminoAcid,

    /// All atoms indexed by name
    pub atoms: HashMap<AtomName, AtomDefinition>,

    /// Covalent bonds
    pub bonds: Vec<Bond>,

    /// Chi angle definitions
    pub chi_angles: Vec<ChiAngle>,
}

impl AminoAcidTopology {
    /// Create a new empty topology for an amino acid
    pub fn new(code: AminoAcid) -> Self {
        Self {
            code,
            atoms: HashMap::new(),
            bonds: Vec::new(),
            chi_angles: Vec::new(),
        }
    }

    /// Add an atom definition
    pub fn add_atom(&mut self, atom: AtomDefinition) {
        self.atoms.insert(atom.name.clone(), atom);
    }

    /// Add a bond
    pub fn add_bond(&mut self, bond: Bond) {
        self.bonds.push(bond);
    }

    /// Add a chi angle
    pub fn add_chi_angle(&mut self, chi: ChiAngle) {
        self.chi_angles.push(chi);
    }

    /// Get an atom definition by name
    pub fn get_atom(&self, name: &AtomName) -> Option<&AtomDefinition> {
        // First try exact match
        if let Some(atom) = self.atoms.get(name) {
            return Some(atom);
        }

        // Then try matching (handles degenerate/non-stereospecific)
        self.atoms.values().find(|atom| atom.name.matches(name))
    }

    /// Get all backbone atom names
    pub fn get_backbone_atoms(&self) -> Vec<&AtomName> {
        self.atoms
            .values()
            .filter(|atom| atom.is_backbone())
            .map(|atom| &atom.name)
            .collect()
    }

    /// Get all sidechain atom names
    pub fn get_sidechain_atoms(&self) -> Vec<&AtomName> {
        self.atoms
            .values()
            .filter(|atom| !atom.is_backbone())
            .map(|atom| &atom.name)
            .collect()
    }

    /// Expand a degenerate atom name to its individual atoms
    ///
    /// For example, HB% -> [HB1, HB2, HB3] for alanine
    pub fn expand_degenerate(&self, name: &AtomName) -> Vec<AtomName> {
        // Find the atom definition
        if let Some(atom) = self.get_atom(name) {
            if !atom.equivalent_atoms.is_empty() {
                return atom.equivalent_atoms.clone();
            }
        }

        // If it's a degenerate name pattern, search for matching atoms
        if name.is_degenerate() {
            return self
                .atoms
                .keys()
                .filter(|atom_name| name.matches(atom_name) && !atom_name.is_degenerate())
                .cloned()
                .collect();
        }

        // Not degenerate, return as-is
        vec![name.clone()]
    }

    /// Check if two atoms are directly bonded
    pub fn is_bonded(&self, atom1: &AtomName, atom2: &AtomName) -> bool {
        self.bonds.iter().any(|bond| {
            (bond.atom1.matches(atom1) && bond.atom2.matches(atom2))
                || (bond.atom1.matches(atom2) && bond.atom2.matches(atom1))
        })
    }

    /// Get hydrogens attached to a heavy atom (carbon/nitrogen)
    pub fn get_attached_hydrogens(&self, heavy_atom: &AtomName) -> Vec<&AtomName> {
        self.atoms
            .values()
            .filter(|atom| {
                atom.element == Element::H
                    && atom.attached_to.as_ref().is_some_and(|parent| parent.matches(heavy_atom))
            })
            .map(|atom| &atom.name)
            .collect()
    }

    /// Get all atoms bonded to a given atom
    pub fn get_bonded_atoms(&self, atom: &AtomName) -> Vec<&AtomName> {
        self.bonds
            .iter()
            .filter_map(|bond| {
                if bond.atom1.matches(atom) {
                    Some(&bond.atom2)
                } else if bond.atom2.matches(atom) {
                    Some(&bond.atom1)
                } else {
                    None
                }
            })
            .collect()
    }

    /// Get the number of atoms
    pub fn atom_count(&self) -> usize {
        self.atoms.len()
    }

    /// Get the number of bonds
    pub fn bond_count(&self) -> usize {
        self.bonds.len()
    }

    /// Check if this amino acid has CB (alanine and above)
    pub fn has_cb(&self) -> bool {
        self.atoms.contains_key(&AtomName::cb())
    }

    /// Get chi angles defined for this amino acid
    pub fn chi_count(&self) -> usize {
        self.chi_angles.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::atom_definition::AtomDefinition;
    use crate::types::Hybridization;

    fn create_test_topology() -> AminoAcidTopology {
        let mut topo = AminoAcidTopology::new(AminoAcid::Ala);

        // Add backbone atoms
        topo.add_atom(
            AtomDefinition::new(AtomName::N, Element::N).with_hybridization(Hybridization::Sp2),
        );
        topo.add_atom(AtomDefinition::new(AtomName::H, Element::H).with_attached_to(AtomName::N));
        topo.add_atom(
            AtomDefinition::new(AtomName::CA, Element::C).with_hybridization(Hybridization::Sp3),
        );
        topo.add_atom(
            AtomDefinition::new(AtomName::HA, Element::H).with_attached_to(AtomName::CA),
        );
        topo.add_atom(
            AtomDefinition::new(AtomName::C, Element::C).with_hybridization(Hybridization::Sp2),
        );
        topo.add_atom(AtomDefinition::new(AtomName::O, Element::O));

        // Add CB and methyl hydrogens
        topo.add_atom(
            AtomDefinition::new(AtomName::cb(), Element::C).with_hybridization(Hybridization::Sp3),
        );

        let hb_degen = AtomDefinition::new(AtomName::parse("HB%"), Element::H)
            .with_attached_to(AtomName::cb())
            .with_equivalent_group("HB".to_string(), 3)
            .with_equivalent_atoms(vec![
                AtomName::parse("HB1"),
                AtomName::parse("HB2"),
                AtomName::parse("HB3"),
            ]);
        topo.add_atom(hb_degen);

        // Add bonds
        topo.add_bond(Bond::new(AtomName::N, AtomName::H));
        topo.add_bond(Bond::new(AtomName::N, AtomName::CA));
        topo.add_bond(Bond::new(AtomName::CA, AtomName::HA));
        topo.add_bond(Bond::new(AtomName::CA, AtomName::C));
        topo.add_bond(Bond::new(AtomName::CA, AtomName::cb()));
        topo.add_bond(Bond::new(AtomName::C, AtomName::O));
        topo.add_bond(Bond::new(AtomName::cb(), AtomName::parse("HB%")));

        topo
    }

    #[test]
    fn test_topology_creation() {
        let topo = AminoAcidTopology::new(AminoAcid::Ala);
        assert_eq!(topo.code, AminoAcid::Ala);
        assert!(topo.atoms.is_empty());
    }

    #[test]
    fn test_get_atom() {
        let topo = create_test_topology();

        assert!(topo.get_atom(&AtomName::CA).is_some());
        assert!(topo.get_atom(&AtomName::cb()).is_some());
        assert!(topo.get_atom(&AtomName::parse("HB%")).is_some());
    }

    #[test]
    fn test_get_backbone_atoms() {
        let topo = create_test_topology();
        let backbone = topo.get_backbone_atoms();

        assert!(backbone.contains(&&AtomName::N));
        assert!(backbone.contains(&&AtomName::CA));
        assert!(backbone.contains(&&AtomName::C));
        assert!(!backbone.iter().any(|a| **a == AtomName::cb()));
    }

    #[test]
    fn test_get_sidechain_atoms() {
        let topo = create_test_topology();
        let sidechain = topo.get_sidechain_atoms();

        assert!(sidechain.iter().any(|a| **a == AtomName::cb()));
        assert!(sidechain.iter().any(|a| **a == AtomName::parse("HB%")));
        assert!(!sidechain.contains(&&AtomName::CA));
    }

    #[test]
    fn test_expand_degenerate() {
        let topo = create_test_topology();

        let expanded = topo.expand_degenerate(&AtomName::parse("HB%"));
        assert_eq!(expanded.len(), 3);
        assert!(expanded.contains(&AtomName::parse("HB1")));
        assert!(expanded.contains(&AtomName::parse("HB2")));
        assert!(expanded.contains(&AtomName::parse("HB3")));

        // Non-degenerate returns itself
        let ca_expanded = topo.expand_degenerate(&AtomName::CA);
        assert_eq!(ca_expanded.len(), 1);
        assert_eq!(ca_expanded[0], AtomName::CA);
    }

    #[test]
    fn test_is_bonded() {
        let topo = create_test_topology();

        assert!(topo.is_bonded(&AtomName::N, &AtomName::CA));
        assert!(topo.is_bonded(&AtomName::CA, &AtomName::N)); // Symmetric
        assert!(topo.is_bonded(&AtomName::CA, &AtomName::cb()));
        assert!(!topo.is_bonded(&AtomName::N, &AtomName::cb()));
    }

    #[test]
    fn test_get_attached_hydrogens() {
        let topo = create_test_topology();

        let n_hydrogens = topo.get_attached_hydrogens(&AtomName::N);
        assert_eq!(n_hydrogens.len(), 1);
        assert!(n_hydrogens.contains(&&AtomName::H));

        let cb_hydrogens = topo.get_attached_hydrogens(&AtomName::cb());
        assert_eq!(cb_hydrogens.len(), 1);
        assert!(cb_hydrogens.iter().any(|h| **h == AtomName::parse("HB%")));
    }

    #[test]
    fn test_get_bonded_atoms() {
        let topo = create_test_topology();

        let ca_bonded = topo.get_bonded_atoms(&AtomName::CA);
        assert_eq!(ca_bonded.len(), 4); // N, HA, C, CB
        assert!(ca_bonded.contains(&&AtomName::N));
        assert!(ca_bonded.contains(&&AtomName::C));
    }

    #[test]
    fn test_has_cb() {
        let topo = create_test_topology();
        assert!(topo.has_cb());

        let gly = AminoAcidTopology::new(AminoAcid::Gly);
        assert!(!gly.has_cb());
    }
}
