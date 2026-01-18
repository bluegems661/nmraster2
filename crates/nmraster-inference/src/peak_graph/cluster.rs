//! Spin system cluster implementation

use nmraster_core::{AminoAcid, AtomName, PeakId, ResidueId};
use std::collections::HashMap;

use super::consensus::ConsensusShift;
use super::types::ClusterId;

/// A cluster represents a probable spin system
///
/// Clusters are formed from multiple peaks (possibly from different experiments)
/// that are believed to originate from the same residue. Unlike traditional
/// spin systems with hard H-N roots, clusters:
/// - Have soft membership (peaks belong with probabilities)
/// - Aggregate multiple observations with dilution correction
/// - Can be seeded from backbone OR sidechain experiments
/// - Can split or merge during inference
///
/// # Example
///
/// ```
/// use nmraster_inference::peak_graph::{SpinSystemCluster, ClusterId};
/// use nmraster_core::PeakId;
///
/// let cluster_id = ClusterId::new(0);
/// let mut cluster = SpinSystemCluster::new(cluster_id);
///
/// // Add peaks with membership probabilities
/// cluster.add_member_peak(PeakId::new(1), 0.9);
/// cluster.add_member_peak(PeakId::new(5), 0.7);
///
/// assert_eq!(cluster.n_members(), 2);
/// ```
#[derive(Debug, Clone)]
pub struct SpinSystemCluster {
    /// Unique cluster identifier
    pub id: ClusterId,

    /// Peaks contributing to this cluster with membership probabilities
    /// Soft clustering: peak can belong to multiple clusters
    pub member_peaks: Vec<(PeakId, f64)>,

    /// Aggregated chemical shifts with dilution correction
    /// When multiple peaks observe the same atom, we compute consensus
    pub inferred_shifts: HashMap<AtomName, ConsensusShift>,

    /// Intra-residue shifts (i) - shifts from this spin system's own residue
    /// Used for sequential connectivity: compared against next spin system's inter_shifts
    pub intra_shifts: HashMap<AtomName, ConsensusShift>,

    /// Inter-residue shifts (i-1) - shifts from the preceding residue
    /// Used for sequential connectivity: compared against previous spin system's intra_shifts
    pub inter_shifts: HashMap<AtomName, ConsensusShift>,

    /// Amino acid type probabilities from KDE typing
    /// Updated as new shifts are added to the cluster
    pub type_probabilities: HashMap<AminoAcid, f64>,

    /// Sequence assignment (if assigned)
    pub assigned_residue: Option<ResidueId>,

    /// Assignment confidence [0, 1]
    pub assignment_confidence: f64,
}

impl SpinSystemCluster {
    /// Create a new empty cluster
    pub fn new(id: ClusterId) -> Self {
        Self {
            id,
            member_peaks: Vec::new(),
            inferred_shifts: HashMap::new(),
            intra_shifts: HashMap::new(),
            inter_shifts: HashMap::new(),
            type_probabilities: HashMap::new(),
            assigned_residue: None,
            assignment_confidence: 0.0,
        }
    }

    /// Add a peak to this cluster with membership probability
    ///
    /// # Arguments
    ///
    /// * `peak_id` - The peak to add
    /// * `membership_prob` - Probability [0, 1] that this peak belongs to cluster
    pub fn add_member_peak(&mut self, peak_id: PeakId, membership_prob: f64) {
        // Check if peak already exists
        if let Some(existing) = self.member_peaks.iter_mut().find(|(id, _)| *id == peak_id) {
            existing.1 = membership_prob;
        } else {
            self.member_peaks.push((peak_id, membership_prob));
        }
    }

    /// Remove a peak from this cluster
    pub fn remove_member_peak(&mut self, peak_id: PeakId) {
        self.member_peaks.retain(|(id, _)| *id != peak_id);
    }

    /// Get number of member peaks
    pub fn n_members(&self) -> usize {
        self.member_peaks.len()
    }

    /// Get total membership (sum of all membership probabilities)
    ///
    /// This represents the "effective size" of the cluster
    pub fn total_membership(&self) -> f64 {
        self.member_peaks.iter().map(|(_, prob)| prob).sum()
    }

    /// Get peaks sorted by membership probability (highest first)
    pub fn members_by_confidence(&self) -> Vec<(PeakId, f64)> {
        let mut sorted = self.member_peaks.clone();
        sorted.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
        sorted
    }

    /// Check if a peak is a member of this cluster
    pub fn contains_peak(&self, peak_id: PeakId) -> bool {
        self.member_peaks.iter().any(|(id, _)| *id == peak_id)
    }

    /// Get membership probability for a specific peak
    pub fn get_membership(&self, peak_id: PeakId) -> Option<f64> {
        self.member_peaks
            .iter()
            .find(|(id, _)| *id == peak_id)
            .map(|(_, prob)| *prob)
    }

    /// Add or update an inferred chemical shift
    pub fn set_inferred_shift(&mut self, atom: AtomName, shift: ConsensusShift) {
        self.inferred_shifts.insert(atom, shift);
    }

    /// Add or update an intra-residue (i) chemical shift
    pub fn set_intra_shift(&mut self, atom: AtomName, shift: ConsensusShift) {
        self.intra_shifts.insert(atom, shift);
    }

    /// Add or update an inter-residue (i-1) chemical shift
    pub fn set_inter_shift(&mut self, atom: AtomName, shift: ConsensusShift) {
        self.inter_shifts.insert(atom, shift);
    }

    /// Get an inferred chemical shift
    pub fn get_inferred_shift(&self, atom: &AtomName) -> Option<&ConsensusShift> {
        self.inferred_shifts.get(atom)
    }

    /// Get an intra-residue (i) chemical shift
    pub fn get_intra_shift(&self, atom: &AtomName) -> Option<&ConsensusShift> {
        self.intra_shifts.get(atom)
    }

    /// Get an inter-residue (i-1) chemical shift
    pub fn get_inter_shift(&self, atom: &AtomName) -> Option<&ConsensusShift> {
        self.inter_shifts.get(atom)
    }

    /// Get all observed atom types
    pub fn observed_atoms(&self) -> Vec<&AtomName> {
        self.inferred_shifts.keys().collect()
    }

    /// Count number of observed shifts
    pub fn n_observed_shifts(&self) -> usize {
        self.inferred_shifts.len()
    }

    /// Update amino acid type probabilities
    pub fn set_type_probabilities(&mut self, probs: HashMap<AminoAcid, f64>) {
        self.type_probabilities = probs;
    }

    /// Get most probable amino acid type
    pub fn most_probable_type(&self) -> Option<(AminoAcid, f64)> {
        self.type_probabilities
            .iter()
            .max_by(|a, b| a.1.partial_cmp(b.1).unwrap())
            .map(|(&aa, &prob)| (aa, prob))
    }

    /// Check if this cluster is well-formed
    ///
    /// A well-formed cluster has:
    /// - At least one member peak
    /// - At least one inferred shift
    /// - Total membership > threshold
    pub fn is_well_formed(&self, min_membership: f64) -> bool {
        !self.member_peaks.is_empty()
            && !self.inferred_shifts.is_empty()
            && self.total_membership() >= min_membership
    }

    /// Assign this cluster to a sequence position
    pub fn assign(&mut self, residue_id: ResidueId, confidence: f64) {
        self.assigned_residue = Some(residue_id);
        self.assignment_confidence = confidence;
    }

    /// Check if this cluster has been assigned
    pub fn is_assigned(&self) -> bool {
        self.assigned_residue.is_some()
    }

    /// Compute overlap with another cluster
    ///
    /// Returns fraction of shared peaks (weighted by membership)
    pub fn overlap_with(&self, other: &SpinSystemCluster) -> f64 {
        let mut shared_weight = 0.0;
        let mut total_weight = 0.0;

        for (peak_id, prob1) in &self.member_peaks {
            total_weight += prob1;
            if let Some(prob2) = other.get_membership(*peak_id) {
                shared_weight += prob1.min(prob2);
            }
        }

        for (peak_id, prob2) in &other.member_peaks {
            if !self.contains_peak(*peak_id) {
                total_weight += prob2;
            }
        }

        if total_weight == 0.0 {
            0.0
        } else {
            shared_weight / total_weight
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cluster_creation() {
        let cluster = SpinSystemCluster::new(ClusterId::new(0));
        assert_eq!(cluster.id.as_u32(), 0);
        assert_eq!(cluster.n_members(), 0);
    }

    #[test]
    fn test_add_member_peaks() {
        let mut cluster = SpinSystemCluster::new(ClusterId::new(0));

        cluster.add_member_peak(PeakId::new(1), 0.9);
        cluster.add_member_peak(PeakId::new(2), 0.7);
        cluster.add_member_peak(PeakId::new(3), 0.5);

        assert_eq!(cluster.n_members(), 3);
        assert_eq!(cluster.total_membership(), 0.9 + 0.7 + 0.5);
    }

    #[test]
    fn test_update_membership() {
        let mut cluster = SpinSystemCluster::new(ClusterId::new(0));

        cluster.add_member_peak(PeakId::new(1), 0.5);
        assert_eq!(cluster.get_membership(PeakId::new(1)), Some(0.5));

        // Update membership
        cluster.add_member_peak(PeakId::new(1), 0.9);
        assert_eq!(cluster.get_membership(PeakId::new(1)), Some(0.9));
        assert_eq!(cluster.n_members(), 1); // Still just one peak
    }

    #[test]
    fn test_remove_member() {
        let mut cluster = SpinSystemCluster::new(ClusterId::new(0));

        cluster.add_member_peak(PeakId::new(1), 0.9);
        cluster.add_member_peak(PeakId::new(2), 0.7);
        assert_eq!(cluster.n_members(), 2);

        cluster.remove_member_peak(PeakId::new(1));
        assert_eq!(cluster.n_members(), 1);
        assert!(!cluster.contains_peak(PeakId::new(1)));
        assert!(cluster.contains_peak(PeakId::new(2)));
    }

    #[test]
    fn test_members_by_confidence() {
        let mut cluster = SpinSystemCluster::new(ClusterId::new(0));

        cluster.add_member_peak(PeakId::new(1), 0.5);
        cluster.add_member_peak(PeakId::new(2), 0.9);
        cluster.add_member_peak(PeakId::new(3), 0.7);

        let sorted = cluster.members_by_confidence();
        assert_eq!(sorted[0].0, PeakId::new(2)); // Highest confidence
        assert_eq!(sorted[1].0, PeakId::new(3));
        assert_eq!(sorted[2].0, PeakId::new(1)); // Lowest confidence
    }

    #[test]
    fn test_inferred_shifts() {
        let mut cluster = SpinSystemCluster::new(ClusterId::new(0));

        let shift = ConsensusShift::from_observations(&vec![(52.1, 1.0)]);
        cluster.set_inferred_shift(AtomName::ca(), shift);

        assert_eq!(cluster.n_observed_shifts(), 1);
        assert!(cluster.get_inferred_shift(&AtomName::ca()).is_some());
        assert!(cluster.get_inferred_shift(&AtomName::cb()).is_none());
    }

    #[test]
    fn test_type_probabilities() {
        let mut cluster = SpinSystemCluster::new(ClusterId::new(0));

        let mut probs = HashMap::new();
        probs.insert(AminoAcid::Ala, 0.45);
        probs.insert(AminoAcid::Val, 0.30);
        probs.insert(AminoAcid::Gly, 0.25);

        cluster.set_type_probabilities(probs);

        let (best_aa, best_prob) = cluster.most_probable_type().unwrap();
        assert_eq!(best_aa, AminoAcid::Ala);
        assert_eq!(best_prob, 0.45);
    }

    #[test]
    fn test_is_well_formed() {
        let mut cluster = SpinSystemCluster::new(ClusterId::new(0));

        // Empty cluster is not well-formed
        assert!(!cluster.is_well_formed(1.0));

        // Add peak but no shifts
        cluster.add_member_peak(PeakId::new(1), 0.9);
        assert!(!cluster.is_well_formed(0.5));

        // Add shift
        let shift = ConsensusShift::from_observations(&vec![(52.1, 1.0)]);
        cluster.set_inferred_shift(AtomName::ca(), shift);
        assert!(cluster.is_well_formed(0.5));

        // Too low membership
        assert!(!cluster.is_well_formed(1.5));
    }

    #[test]
    fn test_assignment() {
        let mut cluster = SpinSystemCluster::new(ClusterId::new(0));

        assert!(!cluster.is_assigned());

        cluster.assign(ResidueId::new(5), 0.95);

        assert!(cluster.is_assigned());
        assert_eq!(cluster.assigned_residue, Some(ResidueId::new(5)));
        assert_eq!(cluster.assignment_confidence, 0.95);
    }

    #[test]
    fn test_overlap_calculation() {
        let mut cluster1 = SpinSystemCluster::new(ClusterId::new(0));
        let mut cluster2 = SpinSystemCluster::new(ClusterId::new(1));

        // No overlap
        cluster1.add_member_peak(PeakId::new(1), 1.0);
        cluster2.add_member_peak(PeakId::new(2), 1.0);
        assert_eq!(cluster1.overlap_with(&cluster2), 0.0);

        // Complete overlap
        cluster2.add_member_peak(PeakId::new(1), 1.0);
        let overlap = cluster1.overlap_with(&cluster2);
        assert!(overlap > 0.3); // Some overlap

        // Partial overlap
        let mut cluster3 = SpinSystemCluster::new(ClusterId::new(2));
        cluster3.add_member_peak(PeakId::new(1), 0.8);
        cluster3.add_member_peak(PeakId::new(3), 0.6);
        let overlap = cluster1.overlap_with(&cluster3);
        assert!(overlap > 0.0 && overlap < 1.0);
    }
}
