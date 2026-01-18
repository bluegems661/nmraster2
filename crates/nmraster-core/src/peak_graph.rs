//! The Peak Graph: central unified data structure for NMR assignment

use std::collections::HashMap;

use crate::{
    AminoAcid, ExperimentId, Peak, PeakId, ResidueId, SequentialLink, SpinSystem, SpinSystemId,
};

/// Key for grouping peaks by H-N coordinates
///
/// Uses discretized H and N shifts for efficient lookup.
/// The precision is chosen to group peaks that should belong
/// to the same spin system while separating distinct residues.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct HNKey {
    /// Discretized H shift (multiplied by precision factor and rounded)
    h_key: i32,
    /// Discretized N shift (multiplied by precision factor and rounded)
    n_key: i32,
}

impl HNKey {
    /// Precision for H dimension (inverse of bin size in ppm)
    /// 0.02 ppm bins -> precision = 50
    const H_PRECISION: f64 = 50.0;

    /// Precision for N dimension (inverse of bin size in ppm)
    /// 0.2 ppm bins -> precision = 5
    const N_PRECISION: f64 = 5.0;

    /// Create an HNKey from H and N chemical shifts
    pub fn new(h_shift: f64, n_shift: f64) -> Self {
        Self {
            h_key: (h_shift * Self::H_PRECISION).round() as i32,
            n_key: (n_shift * Self::N_PRECISION).round() as i32,
        }
    }

    /// Get approximate H shift
    pub fn h_shift(&self) -> f64 {
        self.h_key as f64 / Self::H_PRECISION
    }

    /// Get approximate N shift
    pub fn n_shift(&self) -> f64 {
        self.n_key as f64 / Self::N_PRECISION
    }
}

/// Basic experiment information
///
/// This is a placeholder that will be expanded in the experiments crate.
/// For now it just holds the experiment name and dimensionality.
#[derive(Debug, Clone)]
pub struct ExperimentInfo {
    /// Experiment identifier
    pub id: ExperimentId,

    /// Name of the experiment (e.g., "HSQC", "HNCA", "HNCACB")
    pub name: String,

    /// Number of dimensions
    pub dimensionality: usize,
}

impl ExperimentInfo {
    /// Create new experiment info
    pub fn new(id: ExperimentId, name: impl Into<String>, dimensionality: usize) -> Self {
        Self {
            id,
            name: name.into(),
            dimensionality,
        }
    }
}

/// The Peak Graph: central data structure for NMR assignment
///
/// This unified structure holds all experimental data and derived
/// information needed for assignment:
/// - Raw peaks from all experiments
/// - Grouped spin systems
/// - Potential sequential links
/// - Sequence information
/// - Assignment state and marginal probabilities
///
/// The Peak Graph is the single source of truth during assignment.
#[derive(Debug, Clone)]
pub struct PeakGraph {
    // ==================== Raw Data ====================
    /// All observed peaks indexed by their ID
    pub peaks: HashMap<PeakId, Peak>,

    /// Experiment definitions
    pub experiments: HashMap<ExperimentId, ExperimentInfo>,

    // ==================== Derived Structure ====================
    /// Spin systems derived from peak grouping
    pub spin_systems: HashMap<SpinSystemId, SpinSystem>,

    /// Potential sequential links between spin systems
    pub sequential_links: Vec<SequentialLink>,

    // ==================== Sequence Information ====================
    /// Protein sequence as (residue_id, amino_acid) pairs
    /// Supports non-standard numbering (negative, gaps, etc.)
    pub sequence: Vec<(ResidueId, AminoAcid)>,

    /// Count of each amino acid type in the sequence
    pub aa_counts: HashMap<AminoAcid, usize>,

    // ==================== Assignment State ====================
    /// Current assignments: spin_system -> residue
    pub assignments: HashMap<SpinSystemId, ResidueId>,

    /// Marginal probabilities from belief propagation
    /// For each spin system, probability distribution over possible residues
    pub marginals: HashMap<SpinSystemId, HashMap<ResidueId, f64>>,

    // ==================== Indexing ====================
    /// Peaks grouped by experiment for fast lookup
    pub peaks_by_experiment: HashMap<ExperimentId, Vec<PeakId>>,

    /// Peaks grouped by H-N coordinate for spin system formation
    pub hn_groups: HashMap<HNKey, Vec<PeakId>>,

    // ==================== ID Counters ====================
    next_peak_id: u32,
    next_spin_system_id: u32,
    next_experiment_id: u32,
}

impl Default for PeakGraph {
    fn default() -> Self {
        Self::new()
    }
}

impl PeakGraph {
    /// Create a new empty PeakGraph
    pub fn new() -> Self {
        Self {
            peaks: HashMap::new(),
            experiments: HashMap::new(),
            spin_systems: HashMap::new(),
            sequential_links: Vec::new(),
            sequence: Vec::new(),
            aa_counts: HashMap::new(),
            assignments: HashMap::new(),
            marginals: HashMap::new(),
            peaks_by_experiment: HashMap::new(),
            hn_groups: HashMap::new(),
            next_peak_id: 1,
            next_spin_system_id: 1,
            next_experiment_id: 1,
        }
    }

    // ==================== ID Generation ====================

    /// Generate a new unique PeakId
    pub fn next_peak_id(&mut self) -> PeakId {
        let id = PeakId::new(self.next_peak_id);
        self.next_peak_id += 1;
        id
    }

    /// Generate a new unique SpinSystemId
    pub fn next_spin_system_id(&mut self) -> SpinSystemId {
        let id = SpinSystemId::new(self.next_spin_system_id);
        self.next_spin_system_id += 1;
        id
    }

    /// Generate a new unique ExperimentId
    pub fn next_experiment_id(&mut self) -> ExperimentId {
        let id = ExperimentId::new(self.next_experiment_id);
        self.next_experiment_id += 1;
        id
    }

    // ==================== Sequence Management ====================

    /// Set the protein sequence from a string of one-letter codes
    ///
    /// Sequence numbering starts at 1 by default.
    pub fn set_sequence(&mut self, sequence_str: &str) -> Result<(), crate::amino_acid::AminoAcidError> {
        self.sequence.clear();
        self.aa_counts.clear();

        for (i, c) in sequence_str.chars().enumerate() {
            let aa = AminoAcid::from_one_letter(c)?;
            let res_id = ResidueId::new((i + 1) as i32);
            self.sequence.push((res_id, aa));
            *self.aa_counts.entry(aa).or_insert(0) += 1;
        }

        Ok(())
    }

    /// Set the protein sequence with custom residue numbering
    pub fn set_sequence_with_numbering(
        &mut self,
        residues: Vec<(i32, AminoAcid)>,
    ) {
        self.sequence.clear();
        self.aa_counts.clear();

        for (num, aa) in residues {
            self.sequence.push((ResidueId::new(num), aa));
            *self.aa_counts.entry(aa).or_insert(0) += 1;
        }
    }

    /// Get the amino acid at a given residue position
    pub fn get_residue(&self, res_id: ResidueId) -> Option<AminoAcid> {
        self.sequence
            .iter()
            .find(|(id, _)| *id == res_id)
            .map(|(_, aa)| *aa)
    }

    /// Get the sequence length
    pub fn sequence_length(&self) -> usize {
        self.sequence.len()
    }

    // ==================== Peak Management ====================

    /// Add a peak to the graph
    pub fn add_peak(&mut self, peak: Peak) {
        let id = peak.id;
        let exp_id = peak.experiment_id;

        // Update experiment index
        self.peaks_by_experiment
            .entry(exp_id)
            .or_default()
            .push(id);

        // Update H-N index if this is at least 2D (has H and N)
        if peak.shifts.len() >= 2 {
            let hn_key = HNKey::new(peak.shifts[0], peak.shifts[1]);
            self.hn_groups.entry(hn_key).or_default().push(id);
        }

        self.peaks.insert(id, peak);
    }

    /// Get peaks for an experiment
    pub fn peaks_for_experiment(&self, exp_id: ExperimentId) -> Vec<&Peak> {
        self.peaks_by_experiment
            .get(&exp_id)
            .map(|ids| ids.iter().filter_map(|id| self.peaks.get(id)).collect())
            .unwrap_or_default()
    }

    // ==================== Experiment Management ====================

    /// Register an experiment
    pub fn add_experiment(&mut self, info: ExperimentInfo) {
        self.experiments.insert(info.id, info);
    }

    // ==================== Spin System Management ====================

    /// Add a spin system to the graph
    pub fn add_spin_system(&mut self, spin_system: SpinSystem) {
        self.spin_systems.insert(spin_system.id, spin_system);
    }

    /// Get a spin system by ID
    pub fn get_spin_system(&self, id: SpinSystemId) -> Option<&SpinSystem> {
        self.spin_systems.get(&id)
    }

    /// Get a mutable reference to a spin system
    pub fn get_spin_system_mut(&mut self, id: SpinSystemId) -> Option<&mut SpinSystem> {
        self.spin_systems.get_mut(&id)
    }

    // ==================== Assignment Management ====================

    /// Assign a spin system to a residue
    pub fn assign(&mut self, ss_id: SpinSystemId, res_id: ResidueId, confidence: f64) {
        self.assignments.insert(ss_id, res_id);
        if let Some(ss) = self.spin_systems.get_mut(&ss_id) {
            ss.assigned_residue = Some(res_id);
            ss.assignment_confidence = confidence;
        }
    }

    /// Clear all assignments
    pub fn clear_assignments(&mut self) {
        self.assignments.clear();
        for ss in self.spin_systems.values_mut() {
            ss.assigned_residue = None;
            ss.assignment_confidence = 0.0;
        }
        self.marginals.clear();
    }

    /// Get assignment statistics
    pub fn assignment_stats(&self) -> AssignmentStats {
        let total_spin_systems = self.spin_systems.len();
        let assigned = self.assignments.len();
        let total_residues = self.sequence.len();

        let avg_confidence = if assigned > 0 {
            self.spin_systems
                .values()
                .filter(|ss| ss.is_assigned())
                .map(|ss| ss.assignment_confidence)
                .sum::<f64>()
                / assigned as f64
        } else {
            0.0
        };

        AssignmentStats {
            total_spin_systems,
            assigned_spin_systems: assigned,
            total_residues,
            average_confidence: avg_confidence,
        }
    }

    // ==================== Sequential Links ====================

    /// Add a sequential link
    pub fn add_sequential_link(&mut self, link: SequentialLink) {
        self.sequential_links.push(link);
    }

    /// Clear all sequential links
    pub fn clear_sequential_links(&mut self) {
        self.sequential_links.clear();
    }

    /// Get links where a spin system is the predecessor
    pub fn links_from(&self, ss_id: SpinSystemId) -> Vec<&SequentialLink> {
        self.sequential_links
            .iter()
            .filter(|link| link.predecessor == ss_id)
            .collect()
    }

    /// Get links where a spin system is the successor
    pub fn links_to(&self, ss_id: SpinSystemId) -> Vec<&SequentialLink> {
        self.sequential_links
            .iter()
            .filter(|link| link.successor == ss_id)
            .collect()
    }
}

/// Statistics about the current assignment state
#[derive(Debug, Clone)]
pub struct AssignmentStats {
    /// Total number of spin systems
    pub total_spin_systems: usize,
    /// Number of assigned spin systems
    pub assigned_spin_systems: usize,
    /// Total number of residues in sequence
    pub total_residues: usize,
    /// Average assignment confidence
    pub average_confidence: f64,
}

impl AssignmentStats {
    /// Fraction of spin systems that are assigned
    pub fn assignment_fraction(&self) -> f64 {
        if self.total_spin_systems == 0 {
            0.0
        } else {
            self.assigned_spin_systems as f64 / self.total_spin_systems as f64
        }
    }

    /// Fraction of residues covered by assignments
    pub fn coverage_fraction(&self) -> f64 {
        if self.total_residues == 0 {
            0.0
        } else {
            self.assigned_spin_systems as f64 / self.total_residues as f64
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_hn_key() {
        let key1 = HNKey::new(8.45, 120.3);
        let key2 = HNKey::new(8.45, 120.3);
        let key3 = HNKey::new(8.50, 120.3);

        assert_eq!(key1, key2);
        assert_ne!(key1, key3);

        // Check round-trip approximation (within bin size)
        // H: 8.45 * 50 = 422.5 -> 422 / 50 = 8.44
        // N: 120.3 * 5 = 601.5 -> 602 / 5 = 120.4
        assert!((key1.h_shift() - 8.44).abs() < 0.02);
        assert!((key1.n_shift() - 120.4).abs() < 0.2);
    }

    #[test]
    fn test_peak_graph_creation() {
        let graph = PeakGraph::new();
        assert!(graph.peaks.is_empty());
        assert!(graph.spin_systems.is_empty());
        assert!(graph.sequence.is_empty());
    }

    #[test]
    fn test_set_sequence() {
        let mut graph = PeakGraph::new();
        graph.set_sequence("MQIFVK").unwrap();

        assert_eq!(graph.sequence_length(), 6);
        assert_eq!(graph.get_residue(ResidueId::new(1)), Some(AminoAcid::Met));
        assert_eq!(graph.get_residue(ResidueId::new(4)), Some(AminoAcid::Phe));
        assert_eq!(graph.aa_counts.get(&AminoAcid::Met), Some(&1));
    }

    #[test]
    fn test_id_generation() {
        let mut graph = PeakGraph::new();

        let id1 = graph.next_peak_id();
        let id2 = graph.next_peak_id();

        assert_eq!(id1.as_u32(), 1);
        assert_eq!(id2.as_u32(), 2);
    }

    #[test]
    fn test_add_peak() {
        let mut graph = PeakGraph::new();

        let exp_id = graph.next_experiment_id();
        graph.add_experiment(ExperimentInfo::new(exp_id, "HSQC", 2));

        let peak_id = graph.next_peak_id();
        let peak = Peak::new(peak_id, exp_id, vec![8.45, 120.3], 1000.0);
        graph.add_peak(peak);

        assert_eq!(graph.peaks.len(), 1);
        assert_eq!(graph.peaks_for_experiment(exp_id).len(), 1);
    }

    #[test]
    fn test_spin_system_management() {
        let mut graph = PeakGraph::new();

        let ss_id = graph.next_spin_system_id();
        let ss = SpinSystem::new(ss_id, 8.45, 120.3);
        graph.add_spin_system(ss);

        assert!(graph.get_spin_system(ss_id).is_some());
        assert_eq!(graph.get_spin_system(ss_id).unwrap().h_shift, 8.45);
    }

    #[test]
    fn test_assignment() {
        let mut graph = PeakGraph::new();
        graph.set_sequence("MQIF").unwrap();

        let ss_id = graph.next_spin_system_id();
        let ss = SpinSystem::new(ss_id, 8.45, 120.3);
        graph.add_spin_system(ss);

        graph.assign(ss_id, ResidueId::new(2), 0.95);

        let stats = graph.assignment_stats();
        assert_eq!(stats.assigned_spin_systems, 1);
        assert!((stats.average_confidence - 0.95).abs() < 1e-10);

        let ss = graph.get_spin_system(ss_id).unwrap();
        assert!(ss.is_assigned());
        assert_eq!(ss.assigned_residue, Some(ResidueId::new(2)));
    }

    #[test]
    fn test_sequential_links() {
        let mut graph = PeakGraph::new();

        let ss1 = graph.next_spin_system_id();
        let ss2 = graph.next_spin_system_id();

        graph.add_spin_system(SpinSystem::new(ss1, 8.0, 120.0));
        graph.add_spin_system(SpinSystem::new(ss2, 8.5, 121.0));

        let link = SequentialLink::new(ss1, ss2);
        graph.add_sequential_link(link);

        assert_eq!(graph.sequential_links.len(), 1);
        assert_eq!(graph.links_from(ss1).len(), 1);
        assert_eq!(graph.links_to(ss2).len(), 1);
        assert_eq!(graph.links_from(ss2).len(), 0);
    }
}
