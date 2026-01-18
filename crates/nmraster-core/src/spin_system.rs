//! Spin system representation

use std::collections::HashMap;

use crate::{AminoAcid, AtomName, PeakId, ResidueId, ShiftObservation, SpinSystemId};

/// A spin system represents all chemical shifts belonging to one residue
///
/// A spin system is the fundamental unit of assignment - it groups all
/// observed chemical shifts that originate from a single residue position.
/// The key distinction is between:
/// - **Intra shifts**: Chemical shifts from atoms in the same residue (position i)
/// - **Inter shifts**: Chemical shifts from atoms in the previous residue (position i-1)
///
/// This separation is crucial because experiments like HNCA observe both
/// the CA of the current residue (stronger) and the CA of the previous
/// residue (weaker), enabling sequential connectivity.
#[derive(Debug, Clone)]
pub struct SpinSystem {
    /// Unique identifier for this spin system
    pub id: SpinSystemId,

    /// Root H chemical shift (from HSQC)
    /// This is the primary identifier for grouping peaks
    pub h_shift: f64,

    /// Root N chemical shift (from HSQC)
    /// Together with H, defines the H-N "root" for this spin system
    pub n_shift: f64,

    /// Intra-residue chemical shifts (atoms at position i)
    /// Key: atom name (CA, CB, etc.)
    /// Value: observed shift with uncertainty and source peak
    pub intra_shifts: HashMap<AtomName, ShiftObservation>,

    /// Inter-residue chemical shifts (atoms at position i-1)
    /// These are observed through the H-N of residue i but belong to residue i-1
    /// Key: atom name (CA, CB, etc.)
    /// Value: observed shift with uncertainty and source peak
    pub inter_shifts: HashMap<AtomName, ShiftObservation>,

    /// Probability distribution over amino acid types
    /// Derived from KDE evaluation of observed chemical shifts
    /// Key: amino acid type
    /// Value: probability (should sum to 1.0)
    pub type_probabilities: HashMap<AminoAcid, f64>,

    /// Assigned residue position (if assigned)
    pub assigned_residue: Option<ResidueId>,

    /// Confidence in the assignment (0.0 to 1.0)
    pub assignment_confidence: f64,

    /// All peaks that contributed to this spin system
    pub source_peaks: Vec<PeakId>,
}

impl SpinSystem {
    /// Create a new spin system with H-N root shifts
    pub fn new(id: SpinSystemId, h_shift: f64, n_shift: f64) -> Self {
        Self {
            id,
            h_shift,
            n_shift,
            intra_shifts: HashMap::new(),
            inter_shifts: HashMap::new(),
            type_probabilities: HashMap::new(),
            assigned_residue: None,
            assignment_confidence: 0.0,
            source_peaks: Vec::new(),
        }
    }

    /// Add an intra-residue shift observation
    pub fn add_intra_shift(&mut self, atom: AtomName, observation: ShiftObservation) {
        self.source_peaks.push(observation.source_peak);
        self.intra_shifts.insert(atom, observation);
    }

    /// Add an inter-residue shift observation
    pub fn add_inter_shift(&mut self, atom: AtomName, observation: ShiftObservation) {
        self.source_peaks.push(observation.source_peak);
        self.inter_shifts.insert(atom, observation);
    }

    /// Get the intra CA shift if available
    pub fn intra_ca(&self) -> Option<f64> {
        self.intra_shifts.get(&AtomName::ca()).map(|obs| obs.value)
    }

    /// Get the intra CB shift if available
    pub fn intra_cb(&self) -> Option<f64> {
        self.intra_shifts.get(&AtomName::cb()).map(|obs| obs.value)
    }

    /// Get the inter CA shift if available (from i-1 residue)
    pub fn inter_ca(&self) -> Option<f64> {
        self.inter_shifts.get(&AtomName::ca()).map(|obs| obs.value)
    }

    /// Get the inter CB shift if available (from i-1 residue)
    pub fn inter_cb(&self) -> Option<f64> {
        self.inter_shifts.get(&AtomName::cb()).map(|obs| obs.value)
    }

    /// Get the most probable amino acid type
    pub fn most_probable_type(&self) -> Option<(AminoAcid, f64)> {
        self.type_probabilities
            .iter()
            .max_by(|a, b| a.1.partial_cmp(b.1).unwrap())
            .map(|(&aa, &prob)| (aa, prob))
    }

    /// Check if this spin system has been assigned
    pub fn is_assigned(&self) -> bool {
        self.assigned_residue.is_some()
    }

    /// Get all observed atom names (both intra and inter)
    pub fn observed_atoms(&self) -> impl Iterator<Item = &AtomName> {
        self.intra_shifts.keys().chain(self.inter_shifts.keys())
    }

    /// Count the number of observed shifts (both intra and inter)
    pub fn shift_count(&self) -> usize {
        self.intra_shifts.len() + self.inter_shifts.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::PeakId;

    #[test]
    fn test_spin_system_creation() {
        let ss = SpinSystem::new(SpinSystemId::new(1), 8.45, 120.3);

        assert_eq!(ss.id.as_u32(), 1);
        assert_eq!(ss.h_shift, 8.45);
        assert_eq!(ss.n_shift, 120.3);
        assert!(ss.intra_shifts.is_empty());
        assert!(ss.inter_shifts.is_empty());
        assert!(!ss.is_assigned());
    }

    #[test]
    fn test_add_shifts() {
        let mut ss = SpinSystem::new(SpinSystemId::new(1), 8.45, 120.3);

        ss.add_intra_shift(
            AtomName::ca(),
            ShiftObservation::new(55.2, PeakId::new(100)),
        );
        ss.add_intra_shift(
            AtomName::cb(),
            ShiftObservation::new(38.7, PeakId::new(101)),
        );
        ss.add_inter_shift(
            AtomName::ca(),
            ShiftObservation::new(62.1, PeakId::new(102)),
        );

        assert_eq!(ss.intra_ca(), Some(55.2));
        assert_eq!(ss.intra_cb(), Some(38.7));
        assert_eq!(ss.inter_ca(), Some(62.1));
        assert_eq!(ss.inter_cb(), None);
        assert_eq!(ss.shift_count(), 3);
        assert_eq!(ss.source_peaks.len(), 3);
    }

    #[test]
    fn test_type_probabilities() {
        let mut ss = SpinSystem::new(SpinSystemId::new(1), 8.45, 120.3);

        ss.type_probabilities.insert(AminoAcid::Phe, 0.45);
        ss.type_probabilities.insert(AminoAcid::Tyr, 0.30);
        ss.type_probabilities.insert(AminoAcid::Trp, 0.15);
        ss.type_probabilities.insert(AminoAcid::Val, 0.10);

        let (best_aa, best_prob) = ss.most_probable_type().unwrap();
        assert_eq!(best_aa, AminoAcid::Phe);
        assert_eq!(best_prob, 0.45);
    }

    #[test]
    fn test_assignment() {
        let mut ss = SpinSystem::new(SpinSystemId::new(1), 8.45, 120.3);
        assert!(!ss.is_assigned());

        ss.assigned_residue = Some(ResidueId::new(42));
        ss.assignment_confidence = 0.95;

        assert!(ss.is_assigned());
        assert_eq!(ss.assigned_residue, Some(ResidueId::new(42)));
    }
}
