//! Sequential connectivity between spin systems

use crate::{AtomName, SpinSystemId};

/// A potential sequential link between two spin systems
///
/// Sequential links are discovered by matching inter-residue shifts
/// of one spin system with intra-residue shifts of another.
///
/// If spin system B has inter-residue CA at 55.2 ppm and spin system A
/// has intra-residue CA at 55.1 ppm, then A might precede B in sequence:
/// `A (position i) -> B (position i+1)`
#[derive(Debug, Clone)]
pub struct SequentialLink {
    /// The predecessor spin system (at position i)
    /// Its intra-residue shifts should match the successor's inter-residue shifts
    pub predecessor: SpinSystemId,

    /// The successor spin system (at position i+1)
    /// Its inter-residue shifts should match the predecessor's intra-residue shifts
    pub successor: SpinSystemId,

    /// Overall score for this sequential link (higher = more confident)
    /// Typically derived from chemical shift agreement
    pub score: f64,

    /// Individual atom matches that support this link
    pub atom_matches: Vec<AtomMatch>,
}

impl SequentialLink {
    /// Create a new sequential link
    pub fn new(predecessor: SpinSystemId, successor: SpinSystemId) -> Self {
        Self {
            predecessor,
            successor,
            score: 0.0,
            atom_matches: Vec::new(),
        }
    }

    /// Add an atom match to this link
    pub fn add_match(&mut self, atom_match: AtomMatch) {
        self.atom_matches.push(atom_match);
    }

    /// Calculate the overall score from atom matches
    ///
    /// Uses a simple scoring scheme based on chemical shift deltas
    pub fn calculate_score(&mut self) {
        if self.atom_matches.is_empty() {
            self.score = 0.0;
            return;
        }

        // Score based on number of matching atoms and shift agreement
        let total_delta: f64 = self.atom_matches.iter().map(|m| m.delta.abs()).sum();
        let n_matches = self.atom_matches.len() as f64;

        // More matches and smaller deltas = higher score
        // This is a simple heuristic; real scoring would use KDE-derived tolerances
        self.score = n_matches / (1.0 + total_delta);
    }

    /// Get the number of supporting atom matches
    pub fn match_count(&self) -> usize {
        self.atom_matches.len()
    }

    /// Get the average delta across all matches
    pub fn average_delta(&self) -> Option<f64> {
        if self.atom_matches.is_empty() {
            None
        } else {
            let sum: f64 = self.atom_matches.iter().map(|m| m.delta.abs()).sum();
            Some(sum / self.atom_matches.len() as f64)
        }
    }
}

/// A single atom match contributing to a sequential link
///
/// Records the agreement between an inter-residue shift from the
/// successor spin system and an intra-residue shift from the predecessor.
#[derive(Debug, Clone)]
pub struct AtomMatch {
    /// The atom being matched (e.g., CA, CB)
    pub atom: AtomName,

    /// Inter-residue shift from the successor spin system (ppm)
    pub inter_shift: f64,

    /// Intra-residue shift from the predecessor spin system (ppm)
    pub intra_shift: f64,

    /// Difference: inter_shift - intra_shift
    pub delta: f64,
}

impl AtomMatch {
    /// Create a new atom match
    pub fn new(atom: AtomName, inter_shift: f64, intra_shift: f64) -> Self {
        Self {
            atom,
            inter_shift,
            intra_shift,
            delta: inter_shift - intra_shift,
        }
    }

    /// Check if this match is within a given tolerance
    pub fn within_tolerance(&self, tolerance: f64) -> bool {
        self.delta.abs() <= tolerance
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_atom_match() {
        let m = AtomMatch::new(AtomName::ca(), 55.15, 55.20);

        assert_eq!(m.atom, AtomName::ca());
        assert_eq!(m.inter_shift, 55.15);
        assert_eq!(m.intra_shift, 55.20);
        assert!((m.delta - (-0.05)).abs() < 1e-10);
        assert!(m.within_tolerance(0.1));
        assert!(!m.within_tolerance(0.01));
    }

    #[test]
    fn test_sequential_link_creation() {
        let link = SequentialLink::new(SpinSystemId::new(1), SpinSystemId::new(2));

        assert_eq!(link.predecessor.as_u32(), 1);
        assert_eq!(link.successor.as_u32(), 2);
        assert_eq!(link.score, 0.0);
        assert!(link.atom_matches.is_empty());
    }

    #[test]
    fn test_sequential_link_with_matches() {
        let mut link = SequentialLink::new(SpinSystemId::new(1), SpinSystemId::new(2));

        link.add_match(AtomMatch::new(AtomName::ca(), 55.15, 55.20));
        link.add_match(AtomMatch::new(AtomName::cb(), 38.68, 38.70));

        assert_eq!(link.match_count(), 2);

        let avg = link.average_delta().unwrap();
        // Average of |0.05| and |0.02| = 0.035
        assert!((avg - 0.035).abs() < 1e-10);
    }

    #[test]
    fn test_score_calculation() {
        let mut link = SequentialLink::new(SpinSystemId::new(1), SpinSystemId::new(2));

        // Good matches with small deltas
        link.add_match(AtomMatch::new(AtomName::ca(), 55.0, 55.0));
        link.add_match(AtomMatch::new(AtomName::cb(), 38.0, 38.0));

        link.calculate_score();

        // With zero delta, score = n_matches / (1 + 0) = 2.0
        assert_eq!(link.score, 2.0);
    }

    #[test]
    fn test_score_calculation_with_deltas() {
        let mut link = SequentialLink::new(SpinSystemId::new(1), SpinSystemId::new(2));

        link.add_match(AtomMatch::new(AtomName::ca(), 55.1, 55.0)); // delta = 0.1
        link.add_match(AtomMatch::new(AtomName::cb(), 38.2, 38.0)); // delta = 0.2

        link.calculate_score();

        // score = 2 / (1 + 0.3) = 2 / 1.3 ≈ 1.538
        assert!((link.score - (2.0 / 1.3)).abs() < 1e-10);
    }
}
