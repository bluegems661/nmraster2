//! Peak graph builder with multiple initialization strategies

use nmraster_core::{AtomName, ExperimentId, Peak, PeakId};
use nmraster_experiments::ExperimentDefinition;
use nmraster_statistics::typing::SpinSystemTyper;
use std::collections::HashMap;

use super::affinity::{AffinityMatrix, ToleranceSet};
use super::cluster::SpinSystemCluster;
use super::consensus::ConsensusShift;
use super::types::PeakGraph;

/// Initialization strategy for cluster formation
#[derive(Debug, Clone, Copy)]
pub enum InitializationStrategy {
    /// Traditional: HSQC anchors all clusters
    HSQCAnchored,

    /// Sidechain-first: seed from HCCH-TOCSY, find backbone
    SidechainFirst,

    /// Spectral clustering on affinity matrix
    SpectralClustering,

    /// Connected components in affinity graph
    ConnectedComponents,
}

/// Builder for constructing peak graphs with soft clustering
pub struct PeakGraphBuilder {
    /// Initialization strategy
    strategy: InitializationStrategy,

    /// Initial tolerance for affinity computation
    tolerance: ToleranceSet,

    /// Spin system typer for amino acid typing
    typer: Option<SpinSystemTyper>,
}

impl PeakGraphBuilder {
    /// Create a new builder with default settings
    pub fn new() -> Self {
        Self {
            strategy: InitializationStrategy::ConnectedComponents,
            tolerance: ToleranceSet::loose(),
            typer: None,
        }
    }

    /// Set initialization strategy
    pub fn with_strategy(mut self, strategy: InitializationStrategy) -> Self {
        self.strategy = strategy;
        self
    }

    /// Set initial tolerance
    pub fn with_tolerance(mut self, tolerance: ToleranceSet) -> Self {
        self.tolerance = tolerance;
        self
    }

    /// Set spin system typer
    pub fn with_typer(mut self, typer: SpinSystemTyper) -> Self {
        self.typer = Some(typer);
        self
    }

    /// Build peak graph from peak lists
    ///
    /// # Arguments
    ///
    /// * `peaks_by_experiment` - Map from experiment name to peak lists
    /// * `experiments` - Experiment definitions
    /// * `sequence` - Protein sequence (one-letter codes)
    ///
    /// # Returns
    ///
    /// PeakGraph with initialized clusters
    pub fn build(
        &self,
        peaks_by_experiment: HashMap<String, Vec<Peak>>,
        experiments: &HashMap<String, ExperimentDefinition>,
        sequence: &str,
    ) -> Result<PeakGraph, String> {

        let mut graph = PeakGraph::new();
        graph.set_sequence(sequence)?;

        // Store experiment definitions for later use (e.g., during annealing)
        graph.experiment_definitions = experiments.clone();

        // Step 1: Load all peaks with globally unique IDs
        let mut global_peak_id: u32 = 0;
        for (exp_name, peaks) in peaks_by_experiment {
            let _exp_def = experiments
                .get(&exp_name)
                .ok_or_else(|| format!("Unknown experiment: {}", exp_name))?;

            let exp_id = ExperimentId::new(exp_name.chars().fold(0u32, |acc, c| {
                acc.wrapping_add(c as u32)
            }));

            for mut peak in peaks {
                // Reassign globally unique peak ID to avoid collisions
                peak.id = PeakId::new(global_peak_id);
                global_peak_id += 1;
                graph.add_peak(peak, exp_id);
            }
        }

        // Step 2: Compute affinity matrices
        let exp_map: HashMap<PeakId, &ExperimentDefinition> = graph
            .peaks
            .iter()
            .filter_map(|p| {
                let exp_id = graph.get_peak_experiment(p.id)?;
                experiments
                    .values()
                    .find(|e| {
                        ExperimentId::new(e.name.chars().fold(0u32, |acc, c| {
                            acc.wrapping_add(c as u32)
                        })) == exp_id
                    })
                    .map(|e| (p.id, e))
            })
            .collect();

        // Use carbon-aware affinity for better separation of H/N-degenerate peaks
        graph.ss_affinity =
            AffinityMatrix::compute_ss_affinity_with_carbon(&graph.peaks, experiments, &self.tolerance);

        graph.atom_affinity =
            AffinityMatrix::compute_atom_affinity(&graph.peaks, &exp_map, &self.tolerance);

        // Step 3: Initialize clusters based on strategy
        self.initialize_clusters(&mut graph)?;

        // Step 3b: Split clusters with divergent carbon values
        // This handles H/N-degenerate peaks that got bridged together
        let _splits = super::affinity::split_clusters_by_carbon_divergence(&mut graph, &self.tolerance);

        // Step 3c: Apply soft memberships based on affinity to cluster centroids
        let soft_temperature = 1.0; // Temperature=1.0 means use raw affinities
        super::affinity::apply_soft_memberships(&mut graph, &self.tolerance, soft_temperature);

        // Step 4: Compute inferred shifts for each cluster
        self.compute_cluster_shifts(&mut graph, experiments);

        // Step 5: Type clusters if typer available
        if let Some(ref typer) = self.typer {
            self.type_clusters(&mut graph, typer);
        }

        Ok(graph)
    }

    /// Compute inferred shifts for all clusters from their member peaks
    ///
    /// This populates three sets of shifts:
    /// - `inferred_shifts`: All observations (unified, for backward compatibility)
    /// - `intra_shifts`: Only intra-residue (i) observations
    /// - `inter_shifts`: Only inter-residue (i-1) observations
    fn compute_cluster_shifts(
        &self,
        graph: &mut PeakGraph,
        experiments: &HashMap<String, ExperimentDefinition>,
    ) {
        use super::types::ClusterId;

        // Create a map from experiment ID to definition for quick lookup
        let exp_id_to_def: HashMap<ExperimentId, &ExperimentDefinition> = experiments
            .values()
            .map(|exp| {
                let id = ExperimentId::new(exp.name.chars().fold(0u32, |acc, c| {
                    acc.wrapping_add(c as u32)
                }));
                (id, exp)
            })
            .collect();

        // Collect peaks by ID for quick lookup
        let peaks_by_id: HashMap<PeakId, &Peak> = graph.peaks.iter().map(|p| (p.id, p)).collect();

        // Structure to hold all three types of observations per cluster
        struct ClusterObservations {
            unified: HashMap<AtomName, Vec<(f64, f64)>>,
            intra: HashMap<AtomName, Vec<(f64, f64)>>,
            inter: HashMap<AtomName, Vec<(f64, f64)>>,
        }

        // First pass: collect all data we need (avoiding borrow conflicts)
        let mut cluster_observations: HashMap<ClusterId, ClusterObservations> = HashMap::new();

        // For dimensions with "both" residue_offset, we need to separate intra/inter by intensity
        // Collect observations with intensity information first
        struct ObservationWithIntensity {
            shift: f64,
            membership_prob: f64,
            intensity: f64,  // absolute intensity value
        }

        for (cluster_id, cluster) in &graph.clusters {
            let mut obs = ClusterObservations {
                unified: HashMap::new(),
                intra: HashMap::new(),
                inter: HashMap::new(),
            };

            // For "both" dimensions, collect observations with intensity to separate later
            let mut both_observations: HashMap<AtomName, Vec<ObservationWithIntensity>> = HashMap::new();

            for (peak_id, membership_prob) in &cluster.member_peaks {
                if let Some(peak) = peaks_by_id.get(peak_id) {
                    // Get the experiment for this peak
                    if let Some(exp_id) = graph.get_peak_experiment(*peak_id) {
                        if let Some(exp_def) = exp_id_to_def.get(&exp_id) {
                            // Map each dimension to its atom name
                            for (dim_idx, shift_value) in peak.shifts.iter().enumerate() {
                                if let Some(dim_def) = exp_def.dimensions.get(dim_idx) {
                                    // Get atom name(s) for this dimension
                                    let atom_names = get_atom_names_for_dimension_smart(
                                        dim_def,
                                        exp_def,
                                        peak.sign,
                                        *shift_value,
                                        dim_idx,
                                    );

                                    for atom_name in atom_names {
                                        let observation = (*shift_value, *membership_prob);

                                        // Always add to unified
                                        obs.unified
                                            .entry(atom_name.clone())
                                            .or_insert_with(Vec::new)
                                            .push(observation);

                                        // Check if this is a "both" dimension (has both intra and inter)
                                        let is_both = dim_def.residue_offset.has_intra() && dim_def.residue_offset.has_inter();

                                        if is_both {
                                            // Collect with intensity for later separation
                                            both_observations
                                                .entry(atom_name.clone())
                                                .or_insert_with(Vec::new)
                                                .push(ObservationWithIntensity {
                                                    shift: *shift_value,
                                                    membership_prob: *membership_prob,
                                                    intensity: peak.intensity.abs(),
                                                });
                                        } else {
                                            // Pure intra or inter - add directly
                                            if dim_def.residue_offset.has_intra() {
                                                obs.intra
                                                    .entry(atom_name.clone())
                                                    .or_insert_with(Vec::new)
                                                    .push(observation);
                                            }
                                            if dim_def.residue_offset.has_inter() {
                                                obs.inter
                                                    .entry(atom_name.clone())
                                                    .or_insert_with(Vec::new)
                                                    .push(observation);
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            // Now separate "both" observations by intensity:
            // - Stronger peaks (higher intensity) → intra
            // - Weaker peaks (lower intensity) → inter
            for (atom_name, mut observations) in both_observations {
                if observations.is_empty() {
                    continue;
                }

                // Sort by intensity descending (strongest first)
                observations.sort_by(|a, b| b.intensity.partial_cmp(&a.intensity).unwrap_or(std::cmp::Ordering::Equal));

                // Find intensity threshold
                // When we have multiple observations with different intensities, use the midpoint
                // When we have only one observation (or all same intensity), use a fixed threshold
                // based on typical HNCACB intensities: intra ~1000000, inter ~600000
                let max_intensity = observations.first().map(|o| o.intensity).unwrap_or(1.0);
                let min_intensity = observations.last().map(|o| o.intensity).unwrap_or(1.0);
                let threshold = if (max_intensity - min_intensity).abs() < 1.0 {
                    // Single observation or all same intensity - use fixed threshold
                    // Midpoint between typical intra (1000000) and inter (600000)
                    800_000.0
                } else {
                    // Multiple different intensities - use their midpoint
                    (max_intensity + min_intensity) / 2.0
                };

                for obs_item in observations {
                    let observation = (obs_item.shift, obs_item.membership_prob);

                    if obs_item.intensity >= threshold {
                        // Stronger peak → intra
                        obs.intra
                            .entry(atom_name.clone())
                            .or_insert_with(Vec::new)
                            .push(observation);
                    } else {
                        // Weaker peak → inter
                        obs.inter
                            .entry(atom_name.clone())
                            .or_insert_with(Vec::new)
                            .push(observation);
                    }
                }
            }

            cluster_observations.insert(*cluster_id, obs);
        }

        // Second pass: apply the computed shifts
        for (cluster_id, obs) in cluster_observations {
            if let Some(cluster) = graph.clusters.get_mut(&cluster_id) {
                // Unified shifts (backward compatibility)
                for (atom_name, observations) in obs.unified {
                    if !observations.is_empty() {
                        let consensus = ConsensusShift::from_observations(&observations);
                        cluster.set_inferred_shift(atom_name, consensus);
                    }
                }

                // Intra shifts (i)
                for (atom_name, observations) in obs.intra {
                    if !observations.is_empty() {
                        let consensus = ConsensusShift::from_observations(&observations);
                        cluster.set_intra_shift(atom_name, consensus);
                    }
                }

                // Inter shifts (i-1)
                for (atom_name, observations) in obs.inter {
                    if !observations.is_empty() {
                        let consensus = ConsensusShift::from_observations(&observations);
                        cluster.set_inter_shift(atom_name, consensus);
                    }
                }
            }
        }
    }

    /// Initialize clusters based on selected strategy
    fn initialize_clusters(&self, graph: &mut PeakGraph) -> Result<(), String> {
        match self.strategy {
            InitializationStrategy::ConnectedComponents => {
                self.init_connected_components(graph)
            }
            InitializationStrategy::HSQCAnchored => {
                // TODO: Implement HSQC anchoring
                self.init_connected_components(graph)
            }
            InitializationStrategy::SidechainFirst => {
                // TODO: Implement sidechain-first
                self.init_connected_components(graph)
            }
            InitializationStrategy::SpectralClustering => {
                // TODO: Implement spectral clustering
                self.init_connected_components(graph)
            }
        }
    }

    /// Initialize clusters using connected components
    fn init_connected_components(&self, graph: &mut PeakGraph) -> Result<(), String> {
        // Simple strategy: peaks with high affinity form clusters
        // Use high threshold to avoid merging distant spin systems
        let threshold = 0.7; // Affinity threshold for clustering

        let n_peaks = graph.n_peaks();
        let mut visited = vec![false; n_peaks];
        let mut cluster_assignments: Vec<Vec<usize>> = Vec::new();

        // DFS to find connected components
        for start_idx in 0..n_peaks {
            if visited[start_idx] {
                continue;
            }

            let mut component = Vec::new();
            let mut stack = vec![start_idx];
            let mut iterations = 0;

            while let Some(idx) = stack.pop() {
                iterations += 1;
                if iterations % 100 == 0 {
                }

                if visited[idx] {
                    continue;
                }

                visited[idx] = true;
                component.push(idx);

                // Find neighbors with high affinity
                for neighbor_idx in 0..n_peaks {
                    if visited[neighbor_idx] {
                        continue;
                    }

                    // Check affinity in sparse matrix
                    let affinity = graph.ss_affinity.get(idx, neighbor_idx).unwrap_or(&0.0);

                    if *affinity >= threshold {
                        stack.push(neighbor_idx);
                    }
                }
            }

            if !component.is_empty() {
                cluster_assignments.push(component);
            }
        }


        // Create clusters from components
        for component in cluster_assignments {
            let cluster_id = graph.new_cluster_id();
            let mut cluster = SpinSystemCluster::new(cluster_id);

            for &peak_idx in &component {
                if let Some(peak) = graph.peaks.get(peak_idx) {
                    cluster.add_member_peak(peak.id, 1.0); // Hard membership initially

                    // Update graph's cluster membership
                    graph.update_cluster_membership(peak.id, vec![(cluster_id, 1.0)]);
                }
            }

            graph.clusters.insert(cluster_id, cluster);
        }

        Ok(())
    }

    /// Type all clusters using the typer
    fn type_clusters(&self, graph: &mut PeakGraph, typer: &SpinSystemTyper) {
        // TODO: Implement cluster typing
        // This requires extracting shifts from member peaks and calling typer
        // For now, just a placeholder
        let _ = (graph, typer);
    }
}

/// Get atom names for a dimension from its definition (simple version)
fn get_atom_names_for_dimension(dim_def: &nmraster_experiments::DimensionDescriptor) -> Vec<AtomName> {
    if let Some(atoms) = dim_def.get_atoms() {
        atoms.to_vec()
    } else {
        // Fallback: infer from nucleus
        match dim_def.nucleus {
            nmraster_experiments::Nucleus::H => vec![AtomName::h()],
            nmraster_experiments::Nucleus::N => vec![AtomName::n()],
            nmraster_experiments::Nucleus::C => vec![AtomName::ca()], // Default to CA
        }
    }
}

/// Get atom names for a dimension with sign-based CA/CB discrimination
///
/// Uses peak sign combined with experiment's SignPattern to discriminate
/// between atoms like CA (positive) and CB (negative) in HNCACB.
fn get_atom_names_for_dimension_smart(
    dim_def: &nmraster_experiments::DimensionDescriptor,
    exp_def: &ExperimentDefinition,
    peak_sign: i8,
    shift_value: f64,
    dim_idx: usize,
) -> Vec<AtomName> {
    // First, get the atoms this dimension can observe
    let atoms = if let Some(atoms) = dim_def.get_atoms() {
        atoms.to_vec()
    } else {
        // Fallback: infer from nucleus
        match dim_def.nucleus {
            nmraster_experiments::Nucleus::H => return vec![AtomName::h()],
            nmraster_experiments::Nucleus::N => return vec![AtomName::n()],
            nmraster_experiments::Nucleus::C => return vec![AtomName::ca()],
        }
    };

    // If only one atom type, return it directly
    if atoms.len() <= 1 {
        return atoms;
    }

    // Check if this dimension has a sign pattern for discrimination
    if let Some(ref sign_pattern) = exp_def.sign_pattern {
        if sign_pattern.dimension == dim_idx {
            // Use sign pattern to discriminate
            // If peak sign is positive, assign to positive atoms (e.g., CA)
            // If peak sign is negative, assign to negative atoms (e.g., CB)

            if peak_sign > 0 && !sign_pattern.positive.is_empty() {
                return sign_pattern.positive.clone();
            } else if peak_sign < 0 && !sign_pattern.negative.is_empty() {
                return sign_pattern.negative.clone();
            }
            // Sign is 0 (unknown): fall through to return all atoms
        }
    }

    // Default: return all atoms (no discrimination possible without sign info)
    atoms
}

impl Default for PeakGraphBuilder {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_builder_creation() {
        let builder = PeakGraphBuilder::new();
        assert!(matches!(
            builder.strategy,
            InitializationStrategy::ConnectedComponents
        ));
    }

    #[test]
    fn test_builder_with_options() {
        let builder = PeakGraphBuilder::new()
            .with_strategy(InitializationStrategy::HSQCAnchored)
            .with_tolerance(ToleranceSet::tight());

        assert!(matches!(
            builder.strategy,
            InitializationStrategy::HSQCAnchored
        ));
    }
}
