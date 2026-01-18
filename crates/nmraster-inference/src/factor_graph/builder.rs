//! Builder for constructing factor graphs from peak graphs

use nmraster_core::{AminoAcid, AtomName, ResidueId};
use nmraster_statistics::typing::SpinSystemTyper;
use std::collections::HashMap;

use crate::peak_graph::consensus::ConsensusShift;
use crate::peak_graph::types::{ClusterId, PeakGraph};

use super::graph::AssignmentFactorGraph;
use super::types::{Factor, Variable};

/// A link between two clusters based on sequential connectivity
///
/// Links are formed when one cluster's intra-residue shifts (i) match
/// another cluster's inter-residue shifts (i-1).
#[derive(Debug, Clone)]
pub struct ClusterLink {
    /// The predecessor cluster (has matching intra shifts for residue i)
    pub predecessor: ClusterId,

    /// The successor cluster (has matching inter shifts for residue i-1)
    pub successor: ClusterId,

    /// Link score [0, 1] based on Gaussian similarity of shift differences
    pub score: f64,
}

/// Builder for constructing assignment factor graphs
///
/// The builder converts a PeakGraph (with soft clusters) into a factor graph
/// suitable for belief propagation. It creates:
/// - Variables for each cluster
/// - Type likelihood factors from KDE typing
/// - Sequential connectivity factors from cluster links
/// - Uniqueness and count factors for global constraints
///
/// # Example
///
/// ```no_run
/// use nmraster_inference::factor_graph::FactorGraphBuilder;
/// use nmraster_inference::peak_graph::PeakGraph;
/// use nmraster_statistics::typing::SpinSystemTyper;
///
/// # fn example(peak_graph: PeakGraph, typer: SpinSystemTyper) -> Result<(), String> {
/// let builder = FactorGraphBuilder::new(typer);
/// let factor_graph = builder.build(&peak_graph)?;
///
/// println!("Built factor graph with {} variables and {} factors",
///     factor_graph.n_variables(),
///     factor_graph.n_factors()
/// );
/// # Ok(())
/// # }
/// ```
pub struct FactorGraphBuilder {
    /// Spin system typer for computing type likelihoods
    typer: SpinSystemTyper,

    /// Minimum type probability to consider for variable domain
    min_type_prob: f64,

    /// Minimum link score to create connectivity factor
    min_link_score: f64,

    /// Whether to include type count factors
    use_type_counts: bool,

    /// Whether to include position uniqueness factors
    use_uniqueness: bool,

    /// Carbon tolerance for sequential connectivity matching (ppm)
    /// This should match the current annealing stage tolerance
    c_tolerance: f64,
}

impl FactorGraphBuilder {
    /// Convert cluster shifts to format expected by typer
    fn extract_shifts(inferred_shifts: &HashMap<AtomName, ConsensusShift>) -> HashMap<String, f64> {
        inferred_shifts
            .iter()
            .map(|(atom, consensus)| (atom.to_string(), consensus.value))
            .collect()
    }

    /// Create a new builder with default settings
    ///
    /// Note: `use_uniqueness` defaults to false because uniqueness is already
    /// enforced by the Hungarian algorithm in extract_final_assignment().
    /// Having BP uniqueness factors adds redundant computation and can
    /// over-penalize via the product(1-p) approximation.
    pub fn new(typer: SpinSystemTyper) -> Self {
        Self {
            typer,
            min_type_prob: 0.01,  // Include positions with >1% type probability
            min_link_score: 0.1,  // Include links with >0.1 score
            use_type_counts: true,
            use_uniqueness: false,  // Disabled: Hungarian algorithm handles uniqueness
            c_tolerance: 0.5,  // Default carbon tolerance (ppm)
        }
    }

    /// Set carbon tolerance for sequential connectivity matching
    /// This should match the current annealing stage tolerance
    pub fn with_c_tolerance(mut self, tolerance: f64) -> Self {
        self.c_tolerance = tolerance;
        self
    }

    /// Set minimum type probability threshold
    pub fn with_min_type_prob(mut self, min_prob: f64) -> Self {
        self.min_type_prob = min_prob;
        self
    }

    /// Set minimum link score threshold
    pub fn with_min_link_score(mut self, min_score: f64) -> Self {
        self.min_link_score = min_score;
        self
    }

    /// Enable/disable type count factors
    pub fn with_type_counts(mut self, enable: bool) -> Self {
        self.use_type_counts = enable;
        self
    }

    /// Enable/disable uniqueness factors
    pub fn with_uniqueness(mut self, enable: bool) -> Self {
        self.use_uniqueness = enable;
        self
    }

    /// Build factor graph from peak graph
    pub fn build(&self, peak_graph: &PeakGraph) -> Result<AssignmentFactorGraph, String> {
        let mut graph = AssignmentFactorGraph::new();

        // Set sequence map for TypeCount factor
        let sequence_map: HashMap<ResidueId, AminoAcid> = peak_graph
            .sequence
            .iter()
            .map(|(res_id, aa)| (*res_id, *aa))
            .collect();
        graph.set_sequence_map(sequence_map);

        // Step 1: Create variables for each cluster
        self.add_variables(&mut graph, peak_graph)?;

        // Step 2: Add type likelihood factors
        self.add_type_factors(&mut graph, peak_graph)?;

        // Step 3: Add sequential connectivity factors
        self.add_connectivity_factors(&mut graph, peak_graph)?;

        // Step 4: Add position uniqueness factors
        if self.use_uniqueness {
            self.add_uniqueness_factors(&mut graph, peak_graph)?;
        }

        // Step 5: Add type count factors
        if self.use_type_counts {
            self.add_type_count_factors(&mut graph, peak_graph)?;
        }

        // Initialize all messages
        graph.initialize_messages();

        Ok(graph)
    }

    /// Create variables for each cluster
    ///
    /// Each variable's domain includes ALL sequence positions. Type evidence is
    /// handled softly via TypeLikelihood factors rather than hard domain pruning.
    /// This prevents permanently excluding correct positions when typing is uncertain.
    fn add_variables(
        &self,
        graph: &mut AssignmentFactorGraph,
        peak_graph: &PeakGraph,
    ) -> Result<(), String> {
        for (&cluster_id, _cluster) in &peak_graph.clusters {
            // Include all positions in domain - let TypeLikelihood factors handle
            // type evidence softly rather than hard pruning
            let possible_positions: Vec<ResidueId> = peak_graph
                .sequence
                .iter()
                .map(|(res_id, _)| *res_id)
                .collect();

            let variable = Variable::new(cluster_id, possible_positions);
            graph.add_variable(variable);
        }

        Ok(())
    }

    /// Add type likelihood factors
    fn add_type_factors(
        &self,
        graph: &mut AssignmentFactorGraph,
        peak_graph: &PeakGraph,
    ) -> Result<(), String> {
        for (&cluster_id, cluster) in &peak_graph.clusters {
            // Type the cluster using INTRA shifts (from the spin system's own residue)
            // Fall back to unified shifts if intra_shifts is empty
            let shifts = if cluster.intra_shifts.is_empty() {
                Self::extract_shifts(&cluster.inferred_shifts)
            } else {
                Self::extract_shifts(&cluster.intra_shifts)
            };

            // Check if this cluster has H or N shifts - if so, it CANNOT be a proline
            // Prolines lack the amide NH, so a cluster with H/N must be a non-proline
            let has_amide_h = shifts.contains_key("H") || cluster.inferred_shifts.contains_key(&AtomName::h());
            let has_amide_n = shifts.contains_key("N") || cluster.inferred_shifts.contains_key(&AtomName::n());
            let cluster_has_nh = has_amide_h || has_amide_n;

            let type_probs = match self.typer.type_from_shifts(&shifts, &peak_graph.aa_counts) {
                Ok(probs) => probs,
                Err(_) => HashMap::new(),
            };

            // Build position log probabilities
            let mut position_log_probs = HashMap::new();

            let variable = graph
                .get_variable(cluster_id)
                .ok_or_else(|| format!("Variable not found for cluster {}", cluster_id.0))?;

            for &position in &variable.possible_positions {
                // Find amino acid at this position
                if let Some(&amino_acid) = peak_graph
                    .sequence
                    .iter()
                    .find(|(res_id, _)| *res_id == position)
                    .map(|(_, aa)| aa)
                {
                    // Get type probability for this amino acid
                    let mut prob = type_probs.get(&amino_acid).copied().unwrap_or(1e-10);

                    // Hard constraint: clusters with H/N cannot be prolines
                    // Prolines have no amide NH, so if a cluster has H/N shifts,
                    // it cannot be assigned to a proline position
                    if cluster_has_nh && amino_acid == AminoAcid::Pro {
                        prob = 1e-20; // Essentially impossible
                    }

                    position_log_probs.insert(position, prob.ln());
                }
            }

            // Create factor
            let factor = Factor::TypeLikelihood {
                cluster: cluster_id,
                position_log_probs,
            };

            graph.add_factor(factor);
        }

        Ok(())
    }

    /// Compute sequential links between clusters based on intra/inter shift matching
    ///
    /// For each pair of clusters (c1, c2), compares c1's intra shifts against c2's inter shifts.
    /// If c1.intra[CA] matches c2.inter[CA] (and similarly for CB), then c1 is the predecessor
    /// of c2 in the sequence (c1 is residue i, c2 observes i-1 shifts from c1).
    ///
    /// Uses spatial bucketing to reduce complexity from O(n²) to O(n × k) where k is
    /// the average number of clusters per bucket.
    fn compute_cluster_links(&self, peak_graph: &PeakGraph) -> Vec<ClusterLink> {
        use std::collections::BTreeMap;

        // Use the configured carbon tolerance for shift matching
        let c_tolerance = self.c_tolerance;

        // Build spatial index: bucket successor clusters by their inter CA shift
        // We compare pred.intra_shifts vs succ.inter_shifts, so index by inter shifts
        let mut ca_buckets: BTreeMap<i32, Vec<ClusterId>> = BTreeMap::new();
        let mut clusters_without_inter_ca: Vec<ClusterId> = Vec::new();

        for (&cluster_id, cluster) in &peak_graph.clusters {
            if let Some(inter_ca) = cluster.get_inter_shift(&AtomName::ca()) {
                let bucket = (inter_ca.value / c_tolerance) as i32;
                ca_buckets.entry(bucket).or_default().push(cluster_id);
            } else {
                // Clusters without inter CA need to be checked against all predecessors
                clusters_without_inter_ca.push(cluster_id);
            }
        }

        let mut links = Vec::new();

        // For each potential predecessor, find candidate successors in nearby buckets
        for (&pred_id, pred) in &peak_graph.clusters {
            let pred_ca = pred.get_intra_shift(&AtomName::ca());

            if let Some(pred_ca) = pred_ca {
                let bucket = (pred_ca.value / c_tolerance) as i32;

                // Check clusters in adjacent buckets (within tolerance)
                for delta in -1..=1 {
                    if let Some(candidates) = ca_buckets.get(&(bucket + delta)) {
                        for &succ_id in candidates {
                            if pred_id != succ_id {
                                let succ = &peak_graph.clusters[&succ_id];
                                let score = self.compute_link_score(pred, succ, c_tolerance);
                                if score >= self.min_link_score {
                                    links.push(ClusterLink {
                                        predecessor: pred_id,
                                        successor: succ_id,
                                        score,
                                    });
                                }
                            }
                        }
                    }
                }

                // Also check clusters without inter CA (fallback for incomplete data)
                for &succ_id in &clusters_without_inter_ca {
                    if pred_id != succ_id {
                        let succ = &peak_graph.clusters[&succ_id];
                        let score = self.compute_link_score(pred, succ, c_tolerance);
                        if score >= self.min_link_score {
                            links.push(ClusterLink {
                                predecessor: pred_id,
                                successor: succ_id,
                                score,
                            });
                        }
                    }
                }
            } else {
                // Predecessor has no intra CA - check all possible successors (rare case)
                for (&succ_id, succ) in &peak_graph.clusters {
                    if pred_id != succ_id {
                        let score = self.compute_link_score(pred, succ, c_tolerance);
                        if score >= self.min_link_score {
                            links.push(ClusterLink {
                                predecessor: pred_id,
                                successor: succ_id,
                                score,
                            });
                        }
                    }
                }
            }
        }

        links
    }

    /// Compute link score between predecessor and successor clusters
    ///
    /// Compares predecessor's intra shifts against successor's inter shifts
    /// using Gaussian similarity: exp(-(delta/tolerance)^2)
    fn compute_link_score(
        &self,
        predecessor: &crate::peak_graph::cluster::SpinSystemCluster,
        successor: &crate::peak_graph::cluster::SpinSystemCluster,
        tolerance: f64,
    ) -> f64 {
        let mut scores = Vec::new();

        // Compare CA shifts
        if let (Some(pred_ca), Some(succ_ca)) = (
            predecessor.get_intra_shift(&AtomName::ca()),
            successor.get_inter_shift(&AtomName::ca()),
        ) {
            let delta = (pred_ca.value - succ_ca.value).abs();
            let score = (-delta * delta / (tolerance * tolerance)).exp();
            scores.push(score);
        }

        // Compare CB shifts
        if let (Some(pred_cb), Some(succ_cb)) = (
            predecessor.get_intra_shift(&AtomName::cb()),
            successor.get_inter_shift(&AtomName::cb()),
        ) {
            let delta = (pred_cb.value - succ_cb.value).abs();
            let score = (-delta * delta / (tolerance * tolerance)).exp();
            scores.push(score);
        }

        // Compare C' shifts (from HNCO)
        let c_atom = AtomName::parse("C");
        if let (Some(pred_c), Some(succ_c)) = (
            predecessor.get_intra_shift(&c_atom),
            successor.get_inter_shift(&c_atom),
        ) {
            let delta = (pred_c.value - succ_c.value).abs();
            let score = (-delta * delta / (tolerance * tolerance)).exp();
            scores.push(score);
        }

        // If no matching shifts found, return 0
        if scores.is_empty() {
            return 0.0;
        }

        // Return geometric mean (product^(1/n)) - requires ALL shifts to match well
        // This is better than arithmetic mean because if CA matches but CB doesn't,
        // the link should be weak (product pulls down), not average (still passes)
        let product: f64 = scores.iter().product();
        product.powf(1.0 / scores.len() as f64)
    }

    /// Add sequential connectivity factors
    ///
    /// Creates factors linking clusters based on sequential shift matching.
    /// When cluster A's intra shifts match cluster B's inter shifts, they are
    /// likely sequential in the backbone (A precedes B).
    ///
    /// Uses soft constraints in BP: sequential positions get a bonus,
    /// non-sequential get a penalty but aren't excluded.
    fn add_connectivity_factors(
        &self,
        graph: &mut AssignmentFactorGraph,
        peak_graph: &PeakGraph,
    ) -> Result<(), String> {
        let links = self.compute_cluster_links(peak_graph);

        // Add sequential connectivity factors with soft constraints
        for link in links {
            if link.score >= self.min_link_score {
                let factor = Factor::SequentialConnectivity {
                    predecessor: link.predecessor,
                    successor: link.successor,
                    link_score: link.score,
                };
                graph.add_factor(factor);
            }
        }

        Ok(())
    }

    /// Add position uniqueness factors
    fn add_uniqueness_factors(
        &self,
        graph: &mut AssignmentFactorGraph,
        _peak_graph: &PeakGraph,
    ) -> Result<(), String> {
        // For each position, find all clusters that could assign to it
        let mut position_to_clusters: HashMap<ResidueId, Vec<ClusterId>> = HashMap::new();

        for (&cluster_id, variable) in &graph.variables {
            for &position in &variable.possible_positions {
                position_to_clusters
                    .entry(position)
                    .or_insert_with(Vec::new)
                    .push(cluster_id);
            }
        }

        // Create uniqueness factor for positions with multiple competing clusters
        for (position, competing_clusters) in position_to_clusters {
            if competing_clusters.len() > 1 {
                let factor = Factor::PositionUniqueness {
                    position,
                    competing_clusters,
                };
                graph.add_factor(factor);
            }
        }

        Ok(())
    }

    /// Add type count factors
    fn add_type_count_factors(
        &self,
        graph: &mut AssignmentFactorGraph,
        peak_graph: &PeakGraph,
    ) -> Result<(), String> {
        // For each amino acid type, find clusters with significant type probability
        let mut aa_to_clusters: HashMap<AminoAcid, Vec<ClusterId>> = HashMap::new();

        for (&cluster_id, cluster) in &peak_graph.clusters {
            // Use INTRA shifts for amino acid typing
            let shifts = if cluster.intra_shifts.is_empty() {
                Self::extract_shifts(&cluster.inferred_shifts)
            } else {
                Self::extract_shifts(&cluster.intra_shifts)
            };
            let type_probs = self.typer.type_from_shifts(
                &shifts,
                &peak_graph.aa_counts,
            ).unwrap_or_else(|_| HashMap::new());

            // Find dominant type (highest probability)
            if let Some((&dominant_aa, &prob)) = type_probs
                .iter()
                .max_by(|a, b| a.1.partial_cmp(b.1).unwrap())
            {
                if prob >= self.min_type_prob {
                    aa_to_clusters
                        .entry(dominant_aa)
                        .or_insert_with(Vec::new)
                        .push(cluster_id);
                }
            }
        }

        // Create type count factor for each amino acid
        for (amino_acid, candidate_clusters) in aa_to_clusters {
            let expected_count = peak_graph.aa_counts.get(&amino_acid).copied().unwrap_or(0);

            if expected_count > 0 && !candidate_clusters.is_empty() {
                let factor = Factor::TypeCount {
                    amino_acid,
                    expected_count,
                    candidate_clusters,
                };
                graph.add_factor(factor);
            }
        }

        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use nmraster_statistics::kde::{KDELibrary, UnivariateKDE};
    use std::collections::HashMap;

    fn create_test_typer() -> SpinSystemTyper {
        // Create minimal KDE library for testing
        let kde_lib = KDELibrary::new();

        // Simple univariate KDE for CA shifts
        let ala_ca_data = vec![52.0, 52.1, 52.2, 51.9, 52.3];
        let gly_ca_data = vec![45.0, 45.1, 44.9, 45.2, 45.0];

        let ala_ca_kde = UnivariateKDE::train(ala_ca_data);
        let gly_ca_kde = UnivariateKDE::train(gly_ca_data);

        let mut ala_kdes = HashMap::new();
        ala_kdes.insert("CA".to_string(), ala_ca_kde);

        let mut gly_kdes = HashMap::new();
        gly_kdes.insert("CA".to_string(), gly_ca_kde);

        // Use the default empty library - actual typing isn't critical for these tests
        SpinSystemTyper::new(kde_lib)
    }

    #[test]
    fn test_builder_creation() {
        let typer = create_test_typer();
        let builder = FactorGraphBuilder::new(typer);
        assert_eq!(builder.min_type_prob, 0.01);
        assert_eq!(builder.min_link_score, 0.1);
    }

    #[test]
    fn test_builder_with_settings() {
        let typer = create_test_typer();
        let builder = FactorGraphBuilder::new(typer)
            .with_min_type_prob(0.05)
            .with_min_link_score(0.2)
            .with_type_counts(false)
            .with_uniqueness(false);

        assert_eq!(builder.min_type_prob, 0.05);
        assert_eq!(builder.min_link_score, 0.2);
        assert!(!builder.use_type_counts);
        assert!(!builder.use_uniqueness);
    }

    #[test]
    fn test_build_empty_graph() {
        let typer = create_test_typer();
        let builder = FactorGraphBuilder::new(typer);
        let peak_graph = PeakGraph::new();

        let result = builder.build(&peak_graph);
        assert!(result.is_ok());

        let factor_graph = result.unwrap();
        assert_eq!(factor_graph.n_variables(), 0);
        assert_eq!(factor_graph.n_factors(), 0);
    }
}
