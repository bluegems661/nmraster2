//! Experiment definition structures

use std::collections::HashSet;

use nmraster_core::{AminoAcid, AtomName};

use crate::types::{AtomSelector, LabelingScheme, Nucleus, ResidueOffset, TransferType};

/// Physical description of what a dimension measures
#[derive(Debug, Clone)]
pub struct DimensionDescriptor {
    /// Dimension index (0-based)
    pub index: usize,

    /// NMR nucleus being observed
    pub nucleus: Nucleus,

    /// Isotope number (1 for 1H, 13 for 13C, 15 for 15N)
    pub isotope: u8,

    /// Which atoms are observed in this dimension
    pub atom_selection: AtomSelector,

    /// Residue offset (intra, inter, or both)
    pub residue_offset: ResidueOffset,

    /// Type of magnetization transfer
    pub transfer_type: TransferType,
}

impl DimensionDescriptor {
    /// Create a new dimension descriptor
    pub fn new(
        index: usize,
        nucleus: Nucleus,
        atom_selection: AtomSelector,
        residue_offset: ResidueOffset,
    ) -> Self {
        Self {
            index,
            isotope: nucleus.isotope(),
            nucleus,
            atom_selection,
            residue_offset,
            transfer_type: TransferType::OneBond,
        }
    }

    /// Builder method to set transfer type
    pub fn with_transfer_type(mut self, transfer_type: TransferType) -> Self {
        self.transfer_type = transfer_type;
        self
    }

    /// Check if this dimension observes intra-residue atoms
    pub fn has_intra(&self) -> bool {
        self.residue_offset.has_intra()
    }

    /// Check if this dimension observes inter-residue atoms
    pub fn has_inter(&self) -> bool {
        self.residue_offset.has_inter()
    }

    /// Get the atoms selected by this dimension (if specific)
    pub fn get_atoms(&self) -> Option<&[AtomName]> {
        self.atom_selection.atoms()
    }
}

/// Amino acid filter for experiment applicability
#[derive(Debug, Clone, Default)]
pub struct AminoAcidFilter {
    /// If set, only these amino acids are included
    pub included: Option<HashSet<AminoAcid>>,

    /// If set, these amino acids are excluded
    pub excluded: Option<HashSet<AminoAcid>>,
}

impl AminoAcidFilter {
    /// Create a new empty filter (all amino acids allowed)
    pub fn new() -> Self {
        Self::default()
    }

    /// Create a filter that only includes specific amino acids
    pub fn only(amino_acids: impl IntoIterator<Item = AminoAcid>) -> Self {
        Self {
            included: Some(amino_acids.into_iter().collect()),
            excluded: None,
        }
    }

    /// Create a filter that excludes specific amino acids
    pub fn exclude(amino_acids: impl IntoIterator<Item = AminoAcid>) -> Self {
        Self {
            included: None,
            excluded: Some(amino_acids.into_iter().collect()),
        }
    }

    /// Check if an amino acid passes this filter
    pub fn allows(&self, aa: AminoAcid) -> bool {
        // If included is set, aa must be in it
        if let Some(ref included) = self.included {
            if !included.contains(&aa) {
                return false;
            }
        }

        // If excluded is set, aa must not be in it
        if let Some(ref excluded) = self.excluded {
            if excluded.contains(&aa) {
                return false;
            }
        }

        true
    }

    /// Check if this filter is empty (allows all)
    pub fn is_empty(&self) -> bool {
        self.included.is_none() && self.excluded.is_none()
    }
}

/// Sign pattern for experiments like HNCACB
///
/// In HNCACB, CA peaks are positive and CB peaks are negative.
/// This allows automatic discrimination.
#[derive(Debug, Clone)]
pub struct SignPattern {
    /// Which dimension has the sign pattern
    pub dimension: usize,

    /// Atoms with positive sign (same phase as reference)
    pub positive: Vec<AtomName>,

    /// Atoms with negative sign (inverted phase)
    pub negative: Vec<AtomName>,
}

impl SignPattern {
    /// Create a new sign pattern
    pub fn new(dimension: usize, positive: Vec<AtomName>, negative: Vec<AtomName>) -> Self {
        Self {
            dimension,
            positive,
            negative,
        }
    }

    /// Get the expected sign for an atom (+1, -1, or 0 if unknown)
    pub fn get_sign(&self, atom: &AtomName) -> i8 {
        if self.positive.iter().any(|a| a.matches(atom)) {
            1
        } else if self.negative.iter().any(|a| a.matches(atom)) {
            -1
        } else {
            0
        }
    }
}

/// Step in magnetization pathway
#[derive(Debug, Clone)]
pub struct MagnetizationStep {
    /// Atom involved in this step
    pub atom: AtomName,

    /// Type of coupling to next atom (None for last step)
    pub coupling_type: Option<TransferType>,
}

impl MagnetizationStep {
    /// Create a new magnetization step
    pub fn new(atom: AtomName) -> Self {
        Self {
            atom,
            coupling_type: None,
        }
    }

    /// Builder to set coupling type
    pub fn with_coupling(mut self, coupling: TransferType) -> Self {
        self.coupling_type = Some(coupling);
        self
    }
}

/// Complete experiment definition
#[derive(Debug, Clone)]
pub struct ExperimentDefinition {
    /// Short name (e.g., "HNCA")
    pub name: String,

    /// Full descriptive name (e.g., "3D HNCA")
    pub full_name: String,

    /// Dimension descriptors
    pub dimensions: Vec<DimensionDescriptor>,

    /// Optional amino acid filter
    pub amino_acid_filter: Option<AminoAcidFilter>,

    /// Optional sign pattern (for HNCACB-type experiments)
    pub sign_pattern: Option<SignPattern>,

    /// Minimum labeling required
    pub minimum_labeling: LabelingScheme,

    /// Magnetization pathway through the spin system
    pub magnetization_pathway: Vec<MagnetizationStep>,
}

impl ExperimentDefinition {
    /// Create a new experiment definition
    pub fn new(name: impl Into<String>, dimensions: Vec<DimensionDescriptor>) -> Self {
        let name = name.into();
        let full_name = format!("{}D {}", dimensions.len(), &name);
        Self {
            name,
            full_name,
            dimensions,
            amino_acid_filter: None,
            sign_pattern: None,
            minimum_labeling: LabelingScheme::Natural,
            magnetization_pathway: Vec::new(),
        }
    }

    /// Builder to set full name
    pub fn with_full_name(mut self, full_name: impl Into<String>) -> Self {
        self.full_name = full_name.into();
        self
    }

    /// Builder to set amino acid filter
    pub fn with_filter(mut self, filter: AminoAcidFilter) -> Self {
        self.amino_acid_filter = Some(filter);
        self
    }

    /// Builder to set sign pattern
    pub fn with_sign_pattern(mut self, pattern: SignPattern) -> Self {
        self.sign_pattern = Some(pattern);
        self
    }

    /// Builder to set minimum labeling
    pub fn with_labeling(mut self, labeling: LabelingScheme) -> Self {
        self.minimum_labeling = labeling;
        self
    }

    /// Builder to set magnetization pathway
    pub fn with_pathway(mut self, pathway: Vec<MagnetizationStep>) -> Self {
        self.magnetization_pathway = pathway;
        self
    }

    /// Get the number of dimensions
    pub fn dimensionality(&self) -> usize {
        self.dimensions.len()
    }

    /// Check if this experiment is applicable to a given amino acid
    pub fn is_applicable_to(&self, aa: AminoAcid) -> bool {
        match &self.amino_acid_filter {
            Some(filter) => filter.allows(aa),
            None => true,
        }
    }

    /// Get all intra-residue atoms observed by this experiment
    pub fn get_intra_atoms(&self) -> Vec<&AtomName> {
        let mut atoms = Vec::new();
        for dim in &self.dimensions {
            if dim.has_intra() {
                if let Some(dim_atoms) = dim.get_atoms() {
                    atoms.extend(dim_atoms.iter());
                }
            }
        }
        atoms
    }

    /// Get all inter-residue atoms observed by this experiment
    pub fn get_inter_atoms(&self) -> Vec<&AtomName> {
        let mut atoms = Vec::new();
        for dim in &self.dimensions {
            if dim.has_inter() {
                if let Some(dim_atoms) = dim.get_atoms() {
                    atoms.extend(dim_atoms.iter());
                }
            }
        }
        atoms
    }

    /// Get the expected sign for an atom in this experiment
    pub fn get_sign(&self, atom: &AtomName) -> Option<i8> {
        self.sign_pattern.as_ref().map(|sp| sp.get_sign(atom))
    }

    /// Check if a labeling scheme satisfies this experiment's requirements
    pub fn requires_labeling(&self, available: LabelingScheme) -> bool {
        available.satisfies(self.minimum_labeling)
    }

    /// Get a dimension by index
    pub fn get_dimension(&self, index: usize) -> Option<&DimensionDescriptor> {
        self.dimensions.get(index)
    }

    /// Check if this experiment has a sign pattern
    pub fn has_sign_pattern(&self) -> bool {
        self.sign_pattern.is_some()
    }

    /// Check if this experiment observes any intra-residue atoms
    pub fn has_intra_atoms(&self) -> bool {
        self.dimensions.iter().any(|d| d.has_intra())
    }

    /// Check if this experiment observes any inter-residue atoms
    pub fn has_inter_atoms(&self) -> bool {
        self.dimensions.iter().any(|d| d.has_inter())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::AtomSelector;

    fn create_test_hnca() -> ExperimentDefinition {
        let dims = vec![
            DimensionDescriptor::new(
                0,
                Nucleus::H,
                AtomSelector::Specific(vec![AtomName::H]),
                ResidueOffset::Intra,
            ),
            DimensionDescriptor::new(
                1,
                Nucleus::N,
                AtomSelector::Specific(vec![AtomName::N]),
                ResidueOffset::Intra,
            ),
            DimensionDescriptor::new(
                2,
                Nucleus::C,
                AtomSelector::Specific(vec![AtomName::CA]),
                ResidueOffset::Both { intra_weight: 0.7 },
            )
            .with_transfer_type(TransferType::Relay),
        ];

        ExperimentDefinition::new("HNCA", dims)
            .with_full_name("3D HNCA")
            .with_labeling(LabelingScheme::N15C13)
    }

    fn create_test_hncacb() -> ExperimentDefinition {
        let dims = vec![
            DimensionDescriptor::new(
                0,
                Nucleus::H,
                AtomSelector::Specific(vec![AtomName::H]),
                ResidueOffset::Intra,
            ),
            DimensionDescriptor::new(
                1,
                Nucleus::N,
                AtomSelector::Specific(vec![AtomName::N]),
                ResidueOffset::Intra,
            ),
            DimensionDescriptor::new(
                2,
                Nucleus::C,
                AtomSelector::Specific(vec![AtomName::CA, AtomName::cb()]),
                ResidueOffset::Both { intra_weight: 0.6 },
            ),
        ];

        let sign_pattern = SignPattern::new(
            2,
            vec![AtomName::CA],
            vec![AtomName::cb()],
        );

        ExperimentDefinition::new("HNCACB", dims)
            .with_full_name("3D HNCACB / CBCANH")
            .with_labeling(LabelingScheme::N15C13)
            .with_sign_pattern(sign_pattern)
    }

    #[test]
    fn test_dimension_descriptor() {
        let dim = DimensionDescriptor::new(
            0,
            Nucleus::H,
            AtomSelector::Specific(vec![AtomName::H]),
            ResidueOffset::Intra,
        );

        assert_eq!(dim.index, 0);
        assert_eq!(dim.nucleus, Nucleus::H);
        assert_eq!(dim.isotope, 1);
        assert!(dim.has_intra());
        assert!(!dim.has_inter());
    }

    #[test]
    fn test_amino_acid_filter() {
        // Test empty filter allows all
        let filter = AminoAcidFilter::new();
        assert!(filter.allows(AminoAcid::Ala));
        assert!(filter.allows(AminoAcid::Pro));

        // Test inclusion filter
        let aromatic_only = AminoAcidFilter::only([AminoAcid::Phe, AminoAcid::Tyr, AminoAcid::Trp]);
        assert!(aromatic_only.allows(AminoAcid::Phe));
        assert!(!aromatic_only.allows(AminoAcid::Ala));

        // Test exclusion filter
        let no_pro = AminoAcidFilter::exclude([AminoAcid::Pro]);
        assert!(no_pro.allows(AminoAcid::Ala));
        assert!(!no_pro.allows(AminoAcid::Pro));
    }

    #[test]
    fn test_sign_pattern() {
        let pattern = SignPattern::new(
            2,
            vec![AtomName::CA],
            vec![AtomName::cb()],
        );

        assert_eq!(pattern.get_sign(&AtomName::CA), 1);
        assert_eq!(pattern.get_sign(&AtomName::cb()), -1);
        assert_eq!(pattern.get_sign(&AtomName::N), 0);
    }

    #[test]
    fn test_experiment_definition_hnca() {
        let hnca = create_test_hnca();

        assert_eq!(hnca.name, "HNCA");
        assert_eq!(hnca.dimensionality(), 3);
        assert!(hnca.is_applicable_to(AminoAcid::Ala));
        assert!(hnca.has_intra_atoms());
        assert!(hnca.has_inter_atoms());
        assert!(!hnca.has_sign_pattern());
    }

    #[test]
    fn test_experiment_definition_hncacb() {
        let hncacb = create_test_hncacb();

        assert_eq!(hncacb.name, "HNCACB");
        assert!(hncacb.has_sign_pattern());
        assert_eq!(hncacb.get_sign(&AtomName::CA), Some(1));
        assert_eq!(hncacb.get_sign(&AtomName::cb()), Some(-1));
    }

    #[test]
    fn test_get_intra_inter_atoms() {
        let hnca = create_test_hnca();

        let intra = hnca.get_intra_atoms();
        assert!(intra.iter().any(|a| **a == AtomName::H));
        assert!(intra.iter().any(|a| **a == AtomName::N));
        assert!(intra.iter().any(|a| **a == AtomName::CA));

        let inter = hnca.get_inter_atoms();
        assert!(inter.iter().any(|a| **a == AtomName::CA));
    }

    #[test]
    fn test_labeling_requirements() {
        let hnca = create_test_hnca();

        assert!(hnca.requires_labeling(LabelingScheme::N15C13));
        assert!(hnca.requires_labeling(LabelingScheme::TripleLabel));
        assert!(!hnca.requires_labeling(LabelingScheme::N15));
    }
}
