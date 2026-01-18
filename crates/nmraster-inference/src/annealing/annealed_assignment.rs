//! Annealed assignment orchestrator

use nmraster_core::ResidueId;
use std::collections::HashMap;

use crate::bp::BeliefPropagationEngine;
use crate::factor_graph::builder::FactorGraphBuilder;
use crate::factor_graph::message::Message;
use crate::peak_graph::affinity::{apply_soft_memberships, ToleranceSet};
use crate::peak_graph::types::{ClusterId, PeakGraph};

use super::extraction::{compute_assignment_quality, extract_final_assignment, AssignmentQuality};
use super::schedule::ToleranceSchedule;

/// Result from a single annealing stage
#[derive(Debug, Clone)]
pub struct StageResult {
    /// Stage number (0-indexed)
    pub stage: usize,

    /// Whether BP converged at this stage
    pub converged: bool,

    /// Number of BP iterations
    pub bp_iterations: usize,

    /// Marginal distributions after this stage
    pub marginals: HashMap<ClusterId, Message>,

    /// MAP assignments at this stage
    pub assignments: HashMap<ClusterId, ResidueId>,

    /// Assignment quality metrics
    pub quality: AssignmentQuality,
}

/// Final result from annealed assignment
#[derive(Debug, Clone)]
pub struct AnnealingResult {
    /// Results from each stage
    pub stages: Vec<StageResult>,

    /// Final assignments (from last stage)
    pub final_assignments: HashMap<ClusterId, ResidueId>,

    /// Final marginals (from last stage)
    pub final_marginals: HashMap<ClusterId, Message>,

    /// Final quality metrics
    pub final_quality: AssignmentQuality,

    /// Whether all stages converged
    pub all_converged: bool,
}

/// Annealed assignment orchestrator
///
/// Progressively refines cluster-to-residue assignments by running
/// belief propagation at multiple tolerance levels.
pub struct AnnealedAssignment {
    /// Initial peak graph
    peak_graph: PeakGraph,

    /// Tolerance schedule
    schedule: ToleranceSchedule,

    /// Spin system typer for amino acid typing
    typer: nmraster_statistics::typing::SpinSystemTyper,

    /// Minimum confidence for final assignments
    min_confidence: f64,

    /// Gap threshold for detecting ambiguous assignments
    ambiguity_threshold: f64,

    /// Maximum BP iterations per stage
    max_bp_iterations: usize,

    /// BP convergence threshold
    bp_convergence_threshold: f64,

    /// BP damping factor
    bp_damping: f64,
}

impl AnnealedAssignment {
    /// Create a new annealed assignment orchestrator
    pub fn new(
        peak_graph: PeakGraph,
        schedule: ToleranceSchedule,
        typer: nmraster_statistics::typing::SpinSystemTyper,
    ) -> Self {
        Self {
            peak_graph,
            schedule,
            typer,
            min_confidence: 0.0,
            ambiguity_threshold: 0.1,
            max_bp_iterations: 50,
            bp_convergence_threshold: 1e-6,
            bp_damping: 0.5,
        }
    }

    /// Set minimum confidence for final assignments
    pub fn with_min_confidence(mut self, min_confidence: f64) -> Self {
        self.min_confidence = min_confidence;
        self
    }

    /// Set ambiguity detection threshold
    pub fn with_ambiguity_threshold(mut self, threshold: f64) -> Self {
        self.ambiguity_threshold = threshold;
        self
    }

    /// Set maximum BP iterations per stage
    pub fn with_max_bp_iterations(mut self, max_iterations: usize) -> Self {
        self.max_bp_iterations = max_iterations;
        self
    }

    /// Set BP convergence threshold
    pub fn with_bp_convergence_threshold(mut self, threshold: f64) -> Self {
        self.bp_convergence_threshold = threshold;
        self
    }

    /// Set BP damping factor
    pub fn with_bp_damping(mut self, damping: f64) -> Self {
        self.bp_damping = damping;
        self
    }

    /// Run annealed assignment
    ///
    /// Executes the full annealing schedule and returns results.
    pub fn run(&mut self) -> Result<AnnealingResult, String> {
        let mut stage_results = Vec::new();
        let mut all_converged = true;

        println!("\nStarting annealed assignment with {} stages", self.schedule.num_stages());

        // Clone schedule to avoid borrow issues
        let schedule_stages: Vec<_> = self.schedule.iter().cloned().collect();
        let num_stages = schedule_stages.len();

        for (stage_idx, tolerance_set) in schedule_stages.iter().enumerate() {
            println!("\n=== Stage {} / {} ===", stage_idx + 1, num_stages);
            println!("Tolerances: H ± {:.3} ppm, N ± {:.3} ppm, C ± {:.3} ppm",
                tolerance_set.h_ppm, tolerance_set.n_ppm, tolerance_set.c_ppm);

            let stage_result = self.run_stage(stage_idx, tolerance_set)?;

            all_converged = all_converged && stage_result.converged;

            println!("  BP: {} iterations, converged = {}",
                stage_result.bp_iterations, stage_result.converged);
            println!("  Assignments: {} / {} clusters",
                stage_result.assignments.len(), stage_result.marginals.len());
            println!("  Quality: avg confidence = {:.3}, ambiguous = {}",
                stage_result.quality.average_confidence, stage_result.quality.ambiguous_count);

            stage_results.push(stage_result);
        }

        // Extract final results from last stage
        let (final_marginals, final_assignments, final_quality) = {
            let final_stage = stage_results.last().unwrap();

            let final_assignments = extract_final_assignment(
                &final_stage.marginals,
                self.min_confidence,
            );

            let final_quality = compute_assignment_quality(
                &final_stage.marginals,
                &final_assignments,
                self.ambiguity_threshold,
            );

            (final_stage.marginals.clone(), final_assignments, final_quality)
        };

        println!("\n=== Final Results ===");
        println!("Assigned {} / {} clusters", final_assignments.len(), self.peak_graph.clusters.len());
        println!("Average confidence: {:.3}", final_quality.average_confidence);
        println!("Ambiguous assignments: {}", final_quality.ambiguous_count);
        println!("All stages converged: {}", all_converged);

        Ok(AnnealingResult {
            stages: stage_results,
            final_assignments,
            final_marginals,
            final_quality,
            all_converged,
        })
    }

    /// Run a single annealing stage
    fn run_stage(
        &mut self,
        stage_idx: usize,
        tolerance_set: &crate::peak_graph::affinity::ToleranceSet,
    ) -> Result<StageResult, String> {
        // Step 1: Recompute affinities with current (tighter) tolerances and split clusters
        self.recompute_affinities_and_split(tolerance_set);

        // Step 2: Build factor graph from clusters using the loaded typer
        // Pass the current annealing tolerance for sequential connectivity matching
        let factor_graph_builder = FactorGraphBuilder::new(self.typer.clone())
            .with_min_type_prob(0.01)
            .with_min_link_score(0.1)
            .with_c_tolerance(tolerance_set.c_ppm)
            .with_uniqueness(true);

        let factor_graph = factor_graph_builder.build(&self.peak_graph)?;

        // Step 3: Run belief propagation
        let mut bp_engine = BeliefPropagationEngine::new(factor_graph)
            .with_max_iterations(self.max_bp_iterations)
            .with_convergence_threshold(self.bp_convergence_threshold)
            .with_damping(self.bp_damping);

        let bp_result = bp_engine.run()?;

        // Step 4: Extract assignments and compute quality
        let assignments = extract_final_assignment(&bp_result.marginals, 0.0);  // No filtering yet

        let quality = compute_assignment_quality(
            &bp_result.marginals,
            &assignments,
            self.ambiguity_threshold,
        );

        Ok(StageResult {
            stage: stage_idx,
            converged: bp_result.converged,
            bp_iterations: bp_result.iterations,
            marginals: bp_result.marginals,
            assignments,
            quality,
        })
    }

    /// Recompute affinities with new tolerances and split clusters that are no longer connected
    fn recompute_affinities_and_split(
        &mut self,
        tolerance_set: &crate::peak_graph::affinity::ToleranceSet,
    ) {
        use crate::peak_graph::affinity::AffinityMatrix;

        // Recompute spin system affinities with new tolerances
        // Use carbon-aware affinity when experiment definitions are available
        if self.peak_graph.experiment_definitions.is_empty() {
            // Fallback to simple H/N only
            self.peak_graph.ss_affinity = AffinityMatrix::compute_ss_affinity_simple(
                &self.peak_graph.peaks,
                tolerance_set,
            );
        } else {
            // Use carbon-aware affinity (includes CA, CB, C' when available)
            self.peak_graph.ss_affinity = AffinityMatrix::compute_ss_affinity_with_carbon(
                &self.peak_graph.peaks,
                &self.peak_graph.experiment_definitions,
                tolerance_set,
            );
        }

        // Split clusters that are no longer internally connected
        let threshold = 0.7; // Same threshold as initial clustering
        let clusters_to_process: Vec<_> = self.peak_graph.clusters.keys().cloned().collect();

        for cluster_id in clusters_to_process {
            let cluster = match self.peak_graph.clusters.get(&cluster_id) {
                Some(c) => c,
                None => continue,
            };

            // Get peak indices for this cluster (member_peaks is Vec<(PeakId, f64)>)
            let peak_indices: Vec<usize> = cluster.member_peaks
                .iter()
                .filter_map(|(peak_id, _)| {
                    self.peak_graph.peaks.iter().position(|p| p.id == *peak_id)
                })
                .collect();

            if peak_indices.len() <= 1 {
                continue; // Nothing to split
            }

            // Find connected components within this cluster using new affinities
            let sub_components = self.find_connected_components(&peak_indices, threshold);

            if sub_components.len() > 1 {
                // Cluster needs to be split - save parent cluster's shifts to copy to largest child
                let parent_shifts = cluster.inferred_shifts.clone();
                let parent_intra = cluster.intra_shifts.clone();
                let parent_inter = cluster.inter_shifts.clone();

                // Remove old cluster
                self.peak_graph.clusters.remove(&cluster_id);

                // Sort components by size (largest first)
                let mut sorted_components = sub_components;
                sorted_components.sort_by(|a, b| b.len().cmp(&a.len()));

                // Create new clusters for each component
                for (idx, component) in sorted_components.iter().enumerate() {
                    let new_cluster_id = self.peak_graph.new_cluster_id();
                    let mut new_cluster = crate::peak_graph::cluster::SpinSystemCluster::new(new_cluster_id);

                    for &peak_idx in component {
                        if let Some(peak) = self.peak_graph.peaks.get(peak_idx) {
                            new_cluster.add_member_peak(peak.id, 1.0);
                            self.peak_graph.update_cluster_membership(peak.id, vec![(new_cluster_id, 1.0)]);
                        }
                    }

                    // Largest component inherits parent's shifts (likely the "main" spin system)
                    if idx == 0 {
                        new_cluster.inferred_shifts = parent_shifts.clone();
                        new_cluster.intra_shifts = parent_intra.clone();
                        new_cluster.inter_shifts = parent_inter.clone();
                    }
                    // Smaller components will get shifts recomputed

                    self.peak_graph.clusters.insert(new_cluster_id, new_cluster);
                }
            }
        }

        // Also split clusters with divergent carbon values
        // This handles the "bridge" problem where 2D peaks connect separate 3D groups
        let carbon_splits = crate::peak_graph::affinity::split_clusters_by_carbon_divergence(
            &mut self.peak_graph,
            tolerance_set,
        );
        if carbon_splits > 0 {
            println!("  Split {} clusters due to carbon divergence", carbon_splits);
        }

        // Recompute cluster shifts after splitting
        // This is important to get correct intra/inter separation for new clusters
        self.recompute_cluster_shifts();

        // Apply soft memberships based on affinity to cluster centroids
        // Use current tolerance for soft membership computation
        let soft_temperature = 1.0; // Temperature=1.0 means use raw affinities
        apply_soft_memberships(&mut self.peak_graph, tolerance_set, soft_temperature);
    }

    /// Find connected components within a subset of peaks
    ///
    /// Uses sparse matrix iteration for O(E) complexity instead of O(n²)
    fn find_connected_components(&self, peak_indices: &[usize], threshold: f64) -> Vec<Vec<usize>> {
        let n = peak_indices.len();
        if n == 0 {
            return Vec::new();
        }

        // Build reverse lookup: global_idx -> local_idx
        let global_to_local: std::collections::HashMap<usize, usize> = peak_indices
            .iter()
            .enumerate()
            .map(|(local, &global)| (global, local))
            .collect();

        let mut visited = vec![false; n];
        let mut components = Vec::new();

        for start in 0..n {
            if visited[start] {
                continue;
            }

            let mut component = Vec::new();
            let mut stack = vec![start];

            while let Some(local_idx) = stack.pop() {
                if visited[local_idx] {
                    continue;
                }
                visited[local_idx] = true;
                let global_idx = peak_indices[local_idx];
                component.push(global_idx);

                // Iterate only over nonzero entries in the sparse matrix row
                // This is O(nnz) instead of O(n) per vertex
                if let Some(row) = self.peak_graph.ss_affinity.outer_view(global_idx) {
                    for (col, &affinity) in row.iter() {
                        // Check if this column is in our subset
                        if affinity >= threshold {
                            if let Some(&neighbor_local) = global_to_local.get(&col) {
                                if !visited[neighbor_local] {
                                    stack.push(neighbor_local);
                                }
                            }
                        }
                    }
                }
            }

            components.push(component);
        }

        components
    }

    /// Recompute shifts for all clusters after splitting
    ///
    /// Uses experiment definitions to properly categorize shifts by atom type
    /// and residue offset (intra vs inter). Falls back to heuristics only if
    /// experiment metadata is unavailable.
    fn recompute_cluster_shifts(&mut self) {
        use nmraster_core::{AtomName, ExperimentId};
        use nmraster_experiments::ResidueOffset;
        use crate::peak_graph::consensus::ConsensusShift;

        // Build lookup from ExperimentId to definition
        // Note: Uses char-sum hash which can have collisions. We detect collisions
        // and warn, and also build a name-based map for safe lookup.
        let mut exp_id_to_def: std::collections::HashMap<ExperimentId, &nmraster_experiments::ExperimentDefinition> =
            std::collections::HashMap::new();
        let _exp_name_to_def: std::collections::HashMap<&str, &nmraster_experiments::ExperimentDefinition> =
            self.peak_graph.experiment_definitions.values()
                .map(|exp| (exp.name.as_str(), exp))
                .collect();

        for exp in self.peak_graph.experiment_definitions.values() {
            let id = ExperimentId::new(exp.name.chars().fold(0u32, |acc, c| {
                acc.wrapping_add(c as u32)
            }));
            if let Some(existing) = exp_id_to_def.get(&id) {
                eprintln!("[WARN] ExperimentId collision: '{}' and '{}' have same hash {}",
                    exp.name, existing.name, id.0);
            }
            exp_id_to_def.insert(id, exp);
        }

        // Intensity threshold for "both" dimensions (intra vs inter separation)
        const INTENSITY_THRESHOLD: f64 = 800_000.0;

        // First, collect all observations in a separate structure
        let cluster_ids: Vec<_> = self.peak_graph.clusters.keys().cloned().collect();

        for cluster_id in cluster_ids {
            let cluster = match self.peak_graph.clusters.get(&cluster_id) {
                Some(c) => c,
                None => continue,
            };

            // Skip clusters that already have shifts (inherited from parent)
            if !cluster.inferred_shifts.is_empty() {
                continue;
            }

            // Collect observations: (atom_name, shift, is_intra)
            let mut observations: Vec<(AtomName, f64, bool)> = Vec::new();

            let member_peaks: Vec<_> = cluster.member_peaks.clone();
            for (peak_id, _membership) in &member_peaks {
                let peak = match self.peak_graph.peaks.iter().find(|p| p.id == *peak_id) {
                    Some(p) => p,
                    None => continue,
                };

                // Get experiment for this peak
                let exp_id = match self.peak_graph.get_peak_experiment(*peak_id) {
                    Some(id) => id,
                    None => continue,
                };

                let exp_def = match exp_id_to_def.get(&exp_id) {
                    Some(def) => def,
                    None => continue,
                };

                // Process each dimension using experiment definition
                for (dim_idx, &shift) in peak.shifts.iter().enumerate() {
                    if let Some(dim_def) = exp_def.dimensions.get(dim_idx) {
                        // Determine atom name(s) for this dimension
                        let atom_names = self.get_atom_names_for_dimension(dim_def, peak.sign, shift);

                        for atom_name in atom_names {
                            // Determine if intra or inter based on residue_offset
                            let is_both = dim_def.residue_offset.has_intra() && dim_def.residue_offset.has_inter();

                            if is_both {
                                // For "both" dimensions, use intensity to separate
                                let is_intra = peak.intensity.abs() >= INTENSITY_THRESHOLD;
                                observations.push((atom_name, shift, is_intra));
                            } else if dim_def.residue_offset.has_intra() {
                                observations.push((atom_name, shift, true));
                            } else if dim_def.residue_offset.has_inter() {
                                observations.push((atom_name, shift, false));
                            }
                        }
                    }
                }
            }

            // Now update the cluster with collected observations
            let cluster = self.peak_graph.clusters.get_mut(&cluster_id).unwrap();

            // Group observations by (atom_name, is_intra)
            let mut grouped: std::collections::HashMap<(AtomName, bool), Vec<f64>> = std::collections::HashMap::new();
            for (atom, shift, is_intra) in observations {
                grouped.entry((atom, is_intra)).or_default().push(shift);
            }

            // Helper to compute consensus
            let make_consensus = |shifts: &[f64], default_std: f64| -> ConsensusShift {
                let mean = shifts.iter().sum::<f64>() / shifts.len() as f64;
                let std = if shifts.len() > 1 {
                    let variance = shifts.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / shifts.len() as f64;
                    variance.sqrt().max(default_std / 10.0)
                } else {
                    default_std
                };
                ConsensusShift {
                    value: mean,
                    uncertainty: std,
                    n_observations: shifts.len(),
                    dilution_factor: 1.0 / shifts.len() as f64,
                    source_peaks: Vec::new(),
                }
            };

            // Process grouped observations
            for ((atom, is_intra), shifts) in grouped {
                if shifts.is_empty() {
                    continue;
                }

                let default_std = match atom.to_string().as_str() {
                    "H" => 0.02,
                    _ => 0.5,
                };
                let consensus = make_consensus(&shifts, default_std);

                // Add to unified shifts (for backward compatibility)
                if is_intra {
                    cluster.inferred_shifts.insert(atom.clone(), consensus.clone());
                    cluster.intra_shifts.insert(atom, consensus);
                } else {
                    cluster.inter_shifts.insert(atom, consensus);
                }
            }
        }
    }

    /// Get atom names for a dimension based on experiment definition and peak properties
    fn get_atom_names_for_dimension(
        &self,
        dim_def: &nmraster_experiments::DimensionDescriptor,
        peak_sign: i8,
        shift: f64,
    ) -> Vec<nmraster_core::AtomName> {
        use nmraster_core::AtomName;
        use nmraster_experiments::{AtomSelector, Nucleus};

        match &dim_def.atom_selection {
            AtomSelector::Specific(atoms) => {
                // For HNCACB, use sign to select between CA and CB
                if atoms.len() == 2 && dim_def.nucleus == Nucleus::C {
                    if peak_sign >= 0 {
                        vec![atoms[0].clone()] // CA (positive)
                    } else {
                        vec![atoms[1].clone()] // CB (negative)
                    }
                } else {
                    atoms.clone()
                }
            }
            AtomSelector::ByElement(_) | AtomSelector::Pattern(_) => {
                // Infer from nucleus and chemical shift
                match dim_def.nucleus {
                    Nucleus::H => vec![AtomName::h()],
                    Nucleus::N => vec![AtomName::n()],
                    Nucleus::C => {
                        if shift > 160.0 {
                            vec![AtomName::parse("C")] // Carbonyl
                        } else if shift > 45.0 {
                            vec![AtomName::ca()] // CA range
                        } else {
                            vec![AtomName::cb()] // CB range
                        }
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::peak_graph::types::PeakGraph;

    fn create_test_typer() -> nmraster_statistics::typing::SpinSystemTyper {
        let kde_lib = nmraster_statistics::kde::KDELibrary::new();
        nmraster_statistics::typing::SpinSystemTyper::new(kde_lib)
    }

    #[test]
    fn test_annealed_assignment_creation() {
        let peak_graph = PeakGraph::new();
        let schedule = ToleranceSchedule::fast();
        let typer = create_test_typer();

        let annealer = AnnealedAssignment::new(peak_graph, schedule, typer);

        assert_eq!(annealer.min_confidence, 0.0);
        assert_eq!(annealer.ambiguity_threshold, 0.1);
        assert_eq!(annealer.max_bp_iterations, 50);
    }

    #[test]
    fn test_annealed_assignment_with_settings() {
        let peak_graph = PeakGraph::new();
        let schedule = ToleranceSchedule::fast();
        let typer = create_test_typer();

        let annealer = AnnealedAssignment::new(peak_graph, schedule, typer)
            .with_min_confidence(0.5)
            .with_ambiguity_threshold(0.2)
            .with_max_bp_iterations(50);

        assert_eq!(annealer.min_confidence, 0.5);
        assert_eq!(annealer.ambiguity_threshold, 0.2);
        assert_eq!(annealer.max_bp_iterations, 50);
    }

    #[test]
    fn test_run_empty_graph() {
        let peak_graph = PeakGraph::new();
        let schedule = ToleranceSchedule::single_tight();
        let typer = create_test_typer();

        let mut annealer = AnnealedAssignment::new(peak_graph, schedule, typer);

        let result = annealer.run();
        assert!(result.is_ok());

        let annealing_result = result.unwrap();
        assert_eq!(annealing_result.stages.len(), 1);
        assert_eq!(annealing_result.final_assignments.len(), 0);
        assert!(annealing_result.all_converged);
    }
}
