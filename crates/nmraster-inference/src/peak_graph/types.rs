//! Core types for the peak graph

use nmraster_core::{AminoAcid, ExperimentId, Peak, PeakId, ResidueId};
use nmraster_experiments::ExperimentDefinition;
use serde::{Deserialize, Serialize};
use sprs::CsMat;
use std::collections::HashMap;

use super::cluster::SpinSystemCluster;

/// Unique identifier for a cluster (proto-spin-system)
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct ClusterId(pub u32);

impl ClusterId {
    pub fn new(id: u32) -> Self {
        Self(id)
    }

    pub fn as_u32(&self) -> u32 {
        self.0
    }
}

/// Identifies a specific dimension within a peak
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct PeakDimension {
    pub peak_id: PeakId,
    pub dimension: usize,
}

impl PeakDimension {
    pub fn new(peak_id: PeakId, dimension: usize) -> Self {
        Self { peak_id, dimension }
    }
}

/// Unified peak graph with soft clustering
///
/// This is the central data structure that holds all peaks and tracks
/// their relationships through affinity matrices and soft cluster memberships.
#[derive(Debug, Clone)]
pub struct PeakGraph {
    /// All peaks from all experiments
    pub peaks: Vec<Peak>,

    /// Which experiment each peak came from
    pub peak_experiments: Vec<ExperimentId>,

    /// Pairwise "same spin system" affinity
    /// Sparse matrix: peaks × peaks
    /// Value: probability [0, 1] that two peaks belong to same spin system
    pub ss_affinity: CsMat<f64>,

    /// Pairwise "same atom" affinity
    /// Maps (peak1, dim1) × (peak2, dim2) → probability
    /// Value: probability that two peak dimensions represent the same atom
    pub atom_affinity: HashMap<(PeakDimension, PeakDimension), f64>,

    /// Soft cluster assignments
    /// Each peak can belong to multiple clusters with different probabilities
    /// Maps PeakId → Vec<(ClusterId, membership_probability)>
    pub cluster_membership: HashMap<PeakId, Vec<(ClusterId, f64)>>,

    /// Derived clusters (proto-spin-systems)
    /// These are formed from peaks and evolve during inference
    pub clusters: HashMap<ClusterId, SpinSystemCluster>,

    /// Protein sequence information
    pub sequence: Vec<(ResidueId, AminoAcid)>,

    /// Amino acid counts in sequence (for Bayesian priors)
    pub aa_counts: HashMap<AminoAcid, usize>,

    /// Experiment definitions for proper dimension interpretation
    /// Maps experiment name to definition (includes residue_offset info)
    pub experiment_definitions: HashMap<String, ExperimentDefinition>,

    /// Next cluster ID to assign
    next_cluster_id: u32,
}

impl PeakGraph {
    /// Create a new empty peak graph
    pub fn new() -> Self {
        Self {
            peaks: Vec::new(),
            peak_experiments: Vec::new(),
            ss_affinity: CsMat::empty(sprs::CSR, 0),
            atom_affinity: HashMap::new(),
            cluster_membership: HashMap::new(),
            clusters: HashMap::new(),
            sequence: Vec::new(),
            aa_counts: HashMap::new(),
            experiment_definitions: HashMap::new(),
            next_cluster_id: 0,
        }
    }

    /// Set the protein sequence
    pub fn set_sequence(&mut self, sequence: &str) -> Result<(), String> {
        self.sequence.clear();
        self.aa_counts.clear();

        for (i, aa_char) in sequence.chars().enumerate() {
            let aa = AminoAcid::from_one_letter(aa_char)
                .map_err(|e| format!("Invalid amino acid '{}': {}", aa_char, e))?;

            let residue_id = ResidueId::new((i + 1) as i32);
            self.sequence.push((residue_id, aa));

            *self.aa_counts.entry(aa).or_insert(0) += 1;
        }

        Ok(())
    }

    /// Add a peak to the graph
    pub fn add_peak(&mut self, peak: Peak, experiment_id: ExperimentId) -> PeakId {
        let peak_id = peak.id;
        self.peaks.push(peak);
        self.peak_experiments.push(experiment_id);
        peak_id
    }

    /// Allocate a new cluster ID
    pub fn new_cluster_id(&mut self) -> ClusterId {
        let id = ClusterId::new(self.next_cluster_id);
        self.next_cluster_id += 1;
        id
    }

    /// Get the number of peaks in the graph
    pub fn n_peaks(&self) -> usize {
        self.peaks.len()
    }

    /// Get the number of clusters
    pub fn n_clusters(&self) -> usize {
        self.clusters.len()
    }

    /// Get sequence length
    pub fn sequence_length(&self) -> usize {
        self.sequence.len()
    }

    /// Get peak by ID
    pub fn get_peak(&self, peak_id: PeakId) -> Option<&Peak> {
        self.peaks.iter().find(|p| p.id == peak_id)
    }

    /// Get experiment ID for a peak
    pub fn get_peak_experiment(&self, peak_id: PeakId) -> Option<ExperimentId> {
        self.peaks
            .iter()
            .position(|p| p.id == peak_id)
            .and_then(|idx| self.peak_experiments.get(idx).copied())
    }

    /// Get cluster membership for a peak
    pub fn get_cluster_membership(&self, peak_id: PeakId) -> Option<&Vec<(ClusterId, f64)>> {
        self.cluster_membership.get(&peak_id)
    }

    /// Get the most probable cluster for a peak
    pub fn get_primary_cluster(&self, peak_id: PeakId) -> Option<(ClusterId, f64)> {
        self.cluster_membership
            .get(&peak_id)
            .and_then(|memberships| {
                memberships
                    .iter()
                    .max_by(|a, b| a.1.partial_cmp(&b.1).unwrap())
                    .copied()
            })
    }

    /// Update cluster membership for a peak
    pub fn update_cluster_membership(
        &mut self,
        peak_id: PeakId,
        memberships: Vec<(ClusterId, f64)>,
    ) {
        self.cluster_membership.insert(peak_id, memberships);
    }
}

impl Default for PeakGraph {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use nmraster_core::ExperimentId;

    #[test]
    fn test_peak_graph_creation() {
        let graph = PeakGraph::new();
        assert_eq!(graph.n_peaks(), 0);
        assert_eq!(graph.n_clusters(), 0);
    }

    #[test]
    fn test_set_sequence() {
        let mut graph = PeakGraph::new();
        graph.set_sequence("MQIFV").unwrap();

        assert_eq!(graph.sequence_length(), 5);
        assert_eq!(graph.aa_counts[&AminoAcid::Met], 1);
        assert_eq!(graph.aa_counts[&AminoAcid::Gln], 1);
        assert_eq!(graph.aa_counts[&AminoAcid::Ile], 1);
    }

    #[test]
    fn test_add_peak() {
        let mut graph = PeakGraph::new();

        let peak = Peak {
            id: PeakId::new(1),
            experiment_id: ExperimentId::new(0),
            shifts: vec![8.45, 120.3],
            intensity: 1000.0,
            volume: Some(500.0),
            sign: 1,
        };

        let peak_id = graph.add_peak(peak, ExperimentId::new(0));
        assert_eq!(graph.n_peaks(), 1);
        assert_eq!(peak_id, PeakId::new(1));
    }

    #[test]
    fn test_cluster_id_generation() {
        let mut graph = PeakGraph::new();

        let id1 = graph.new_cluster_id();
        let id2 = graph.new_cluster_id();
        let id3 = graph.new_cluster_id();

        assert_eq!(id1.as_u32(), 0);
        assert_eq!(id2.as_u32(), 1);
        assert_eq!(id3.as_u32(), 2);
    }

    #[test]
    fn test_cluster_membership() {
        let mut graph = PeakGraph::new();

        let peak_id = PeakId::new(1);
        let cluster1 = ClusterId::new(0);
        let cluster2 = ClusterId::new(1);

        graph.update_cluster_membership(
            peak_id,
            vec![(cluster1, 0.8), (cluster2, 0.2)],
        );

        let memberships = graph.get_cluster_membership(peak_id).unwrap();
        assert_eq!(memberships.len(), 2);
        assert_eq!(memberships[0].0, cluster1);
        assert_eq!(memberships[0].1, 0.8);

        let (primary_cluster, prob) = graph.get_primary_cluster(peak_id).unwrap();
        assert_eq!(primary_cluster, cluster1);
        assert_eq!(prob, 0.8);
    }
}
