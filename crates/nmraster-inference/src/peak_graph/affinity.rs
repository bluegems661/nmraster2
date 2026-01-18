//! Affinity matrix computation for soft clustering
//!
//! Affinities represent the probability that two peaks (or peak dimensions)
//! are related. Two types of affinity:
//! 1. **Spin system affinity**: probability two peaks belong to same spin system
//! 2. **Atom affinity**: probability two peak dimensions represent same atom

use nmraster_core::{AtomName, ExperimentId, Peak, PeakId};
use nmraster_experiments::{ExperimentDefinition, Nucleus};
use rayon::prelude::*;
use sprs::{CsMat, TriMat};
use std::collections::HashMap;

use super::types::PeakDimension;

/// Tolerance set for peak matching
#[derive(Debug, Clone)]
pub struct ToleranceSet {
    /// H tolerance in ppm
    pub h_ppm: f64,
    /// N tolerance in ppm
    pub n_ppm: f64,
    /// C tolerance in ppm (CA, CB, C')
    pub c_ppm: f64,
}

impl ToleranceSet {
    /// Create a custom tolerance set
    pub fn new(h_ppm: f64, n_ppm: f64, c_ppm: f64) -> Self {
        Self { h_ppm, n_ppm, c_ppm }
    }

    /// Loose tolerance - starting point for annealing
    /// Based on typical chemical shift ranges, not arbitrary multiples of sigma
    pub fn loose() -> Self {
        Self {
            h_ppm: 0.10,  // H: allows ~0.2 ppm range overlap
            n_ppm: 0.40,  // N: allows ~0.8 ppm range overlap
            c_ppm: 0.30,  // C: allows ~0.6 ppm range overlap
        }
    }

    /// Medium tolerance - intermediate stage
    pub fn medium() -> Self {
        Self {
            h_ppm: 0.05,
            n_ppm: 0.25,
            c_ppm: 0.20,
        }
    }

    /// Tight tolerance - based on NMR linewidths
    /// These are the minimum tolerances that don't exclude correct correlations
    /// due to inherent signal linewidth at typical field strengths (~600 MHz 1H)
    ///
    /// - 1H: ~15 Hz linewidth at 600 MHz → ~0.025 ppm
    /// - 15N: ~10 Hz linewidth at 60 MHz → ~0.15 ppm
    /// - 13C: ~18 Hz linewidth at 150 MHz → ~0.12 ppm
    pub fn tight() -> Self {
        Self {
            h_ppm: 0.025,
            n_ppm: 0.15,
            c_ppm: 0.12,
        }
    }

    /// Get tolerance for a nucleus type
    pub fn get_tolerance(&self, nucleus: &Nucleus) -> f64 {
        match nucleus {
            Nucleus::H => self.h_ppm,
            Nucleus::N => self.n_ppm,
            Nucleus::C => self.c_ppm,
        }
    }
}

/// Extract carbon chemical shifts from a peak, keyed by atom name
///
/// Uses peak.sign + experiment.sign_pattern to discriminate CA/CB/C'.
/// Works with any 3D carbon experiment (HNCACB, HNCA, HNCO, etc.)
///
/// # Returns
/// HashMap mapping atom names (e.g., CA, CB, C) to their chemical shift values
pub fn extract_peak_carbon_shifts(
    peak: &Peak,
    exp_def: Option<&ExperimentDefinition>,
) -> HashMap<AtomName, f64> {
    let mut carbons = HashMap::new();

    let exp = match exp_def {
        Some(e) => e,
        None => {
            // Debug: print when no experiment definition
            // println!("DEBUG extract: peak {} has no exp_def", peak.id.0);
            return carbons; // No experiment info, no carbon extraction
        }
    };

    for (dim_idx, &shift) in peak.shifts.iter().enumerate() {
        if let Some(dim_def) = exp.dimensions.get(dim_idx) {
            // Only process carbon dimensions
            if dim_def.nucleus != Nucleus::C {
                continue;
            }

            // Get atom names using sign-based discrimination
            let atom_names = get_carbon_atoms_for_dimension(dim_def, exp, peak.sign, dim_idx);

            // Store shift for each identified atom
            for atom in atom_names {
                carbons.insert(atom.clone(), shift);
            }
        }
    }

    carbons
}

/// Get carbon atom names for a dimension with sign-based discrimination
///
/// Uses peak sign combined with experiment's SignPattern to discriminate
/// between atoms like CA (positive) and CB (negative) in HNCACB.
fn get_carbon_atoms_for_dimension(
    dim_def: &nmraster_experiments::DimensionDescriptor,
    exp_def: &ExperimentDefinition,
    peak_sign: i8,
    dim_idx: usize,
) -> Vec<AtomName> {
    // Get the atoms this dimension can observe
    let atoms = if let Some(atoms) = dim_def.get_atoms() {
        atoms.to_vec()
    } else {
        // Fallback for carbon: CA
        return vec![AtomName::ca()];
    };

    // If only one atom type, return it directly
    if atoms.len() <= 1 {
        return atoms;
    }

    // Check if this dimension has a sign pattern for discrimination
    if let Some(ref sign_pattern) = exp_def.sign_pattern {
        if sign_pattern.dimension == dim_idx {
            // Use sign pattern to discriminate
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

/// Compute carbon affinity between two peaks based on matching atom types
///
/// Compares carbon shifts for atoms present in both peaks (CA↔CA, CB↔CB, etc.)
/// Returns 1.0 (neutral) if no common carbon atoms, otherwise returns
/// geometric mean of Gaussian affinities for matching atoms.
fn compute_carbon_affinity(
    carbons_i: &HashMap<AtomName, f64>,
    carbons_j: &HashMap<AtomName, f64>,
    c_tolerance: f64,
) -> f64 {
    // Find atoms present in both peaks
    let common_atoms: Vec<&AtomName> = carbons_i
        .keys()
        .filter(|a| carbons_j.contains_key(*a))
        .collect();

    if common_atoms.is_empty() {
        return 1.0; // No common carbons, neutral (don't penalize)
    }

    // Compute affinity for each matching atom type
    let mut product = 1.0;
    for atom in &common_atoms {
        let shift_i = carbons_i[*atom];
        let shift_j = carbons_j[*atom];
        let delta = (shift_i - shift_j).abs();
        let affinity = (-((delta / c_tolerance).powi(2))).exp();
        product *= affinity;
    }

    // Geometric mean over number of common atoms
    product.powf(1.0 / common_atoms.len() as f64)
}

/// Affinity matrix builder
pub struct AffinityMatrix;

impl AffinityMatrix {
    /// Compute spin system affinity matrix
    ///
    /// Returns sparse matrix where entry (i, j) is the probability that
    /// peaks i and j belong to the same spin system.
    ///
    /// Affinity is based on:
    /// - Anchor dimension matching (e.g., both have similar H, N)
    /// - Experiment compatibility
    /// - Chemical shift similarity
    pub fn compute_ss_affinity(
        peaks: &[Peak],
        experiments: &HashMap<PeakId, &ExperimentDefinition>,
        tolerance: &ToleranceSet,
    ) -> CsMat<f64> {
        let n_peaks = peaks.len();
        let mut triplets = TriMat::new((n_peaks, n_peaks));

        for (i, peak_i) in peaks.iter().enumerate() {
            for (j, peak_j) in peaks.iter().enumerate() {
                if i >= j {
                    continue; // Only compute upper triangle
                }

                let affinity = Self::compute_peak_affinity(
                    peak_i,
                    peak_j,
                    experiments.get(&peak_i.id),
                    experiments.get(&peak_j.id),
                    tolerance,
                );

                if affinity > 0.01 {
                    // Sparse: only store significant affinities
                    triplets.add_triplet(i, j, affinity);
                    triplets.add_triplet(j, i, affinity); // Symmetric
                }
            }
        }

        triplets.to_csr()
    }

    /// Compute spin system affinity using only H and N dimensions
    ///
    /// Simplified version that doesn't require experiment definitions.
    /// Assumes dimension 0 is H and dimension 1 is N for all peaks.
    /// Uses parallel computation for O(n²) peak comparisons.
    pub fn compute_ss_affinity_simple(
        peaks: &[Peak],
        tolerance: &ToleranceSet,
    ) -> CsMat<f64> {
        let n_peaks = peaks.len();

        // Parallel computation of affinity entries
        // Each row i computes affinities to all j > i
        let entries: Vec<(usize, usize, f64)> = (0..n_peaks)
            .into_par_iter()
            .flat_map(|i| {
                let peak_i = &peaks[i];
                let h_tol = tolerance.h_ppm;
                let n_tol = tolerance.n_ppm;

                (i + 1..n_peaks)
                    .filter_map(move |j| {
                        let peak_j = &peaks[j];

                        // Compute H/N similarity directly
                        // Assume dim 0 = H, dim 1 = N
                        let affinity = if peak_i.shifts.len() >= 2 && peak_j.shifts.len() >= 2 {
                            let h_delta = (peak_i.shifts[0] - peak_j.shifts[0]).abs();
                            let n_delta = (peak_i.shifts[1] - peak_j.shifts[1]).abs();

                            let h_affinity = (-((h_delta / h_tol).powi(2))).exp();
                            let n_affinity = (-((n_delta / n_tol).powi(2))).exp();

                            // Combined affinity (geometric mean)
                            (h_affinity * n_affinity).sqrt()
                        } else {
                            0.0
                        };

                        if affinity > 0.01 {
                            Some((i, j, affinity))
                        } else {
                            None
                        }
                    })
                    .collect::<Vec<_>>()
            })
            .collect();

        // Build sparse matrix from collected entries
        let mut triplets = TriMat::new((n_peaks, n_peaks));
        for (i, j, affinity) in entries {
            triplets.add_triplet(i, j, affinity);
            triplets.add_triplet(j, i, affinity); // Symmetric
        }

        triplets.to_csr()
    }

    /// Compute spin system affinity using H, N, and carbon dimensions
    ///
    /// Enhanced version that includes carbon chemical shifts (CA, CB, C') when available.
    /// Uses experiment definitions to properly identify carbon atoms via sign patterns.
    /// Falls back to H/N only when carbon data is not available for a peak.
    ///
    /// # Arguments
    /// * `peaks` - All peaks in the graph
    /// * `experiment_definitions` - Map from experiment name to definition
    /// * `tolerance` - Tolerance set for affinity computation
    ///
    /// # Returns
    /// Sparse affinity matrix where entry (i, j) is the probability peaks i and j
    /// belong to the same spin system.
    pub fn compute_ss_affinity_with_carbon(
        peaks: &[Peak],
        experiment_definitions: &HashMap<String, ExperimentDefinition>,
        tolerance: &ToleranceSet,
    ) -> CsMat<f64> {
        let n_peaks = peaks.len();

        // Build a map from experiment ID to definition for quick lookup
        let exp_id_to_def: HashMap<ExperimentId, &ExperimentDefinition> = experiment_definitions
            .values()
            .map(|exp| {
                let id = ExperimentId::new(exp.name.chars().fold(0u32, |acc, c| {
                    acc.wrapping_add(c as u32)
                }));
                (id, exp)
            })
            .collect();

        // Pre-compute carbon shifts for all peaks (parallel)
        let peak_carbons: Vec<HashMap<AtomName, f64>> = peaks
            .par_iter()
            .map(|p| {
                let exp_def = exp_id_to_def.get(&p.experiment_id).copied();
                extract_peak_carbon_shifts(p, exp_def)
            })
            .collect();

        // Parallel computation of affinity entries
        let h_tol = tolerance.h_ppm;
        let n_tol = tolerance.n_ppm;
        let c_tol = tolerance.c_ppm;

        // Use reference to avoid move issues in nested closures
        let peak_carbons_ref = &peak_carbons;

        let entries: Vec<(usize, usize, f64)> = (0..n_peaks)
            .into_par_iter()
            .flat_map(|i| {
                let peak_i = &peaks[i];
                let carbons_i = &peak_carbons_ref[i];

                (i + 1..n_peaks)
                    .filter_map(|j| {
                        let peak_j = &peaks[j];
                        let carbons_j = &peak_carbons_ref[j];

                        // Compute H/N similarity
                        let affinity = if peak_i.shifts.len() >= 2 && peak_j.shifts.len() >= 2 {
                            let h_delta = (peak_i.shifts[0] - peak_j.shifts[0]).abs();
                            let n_delta = (peak_i.shifts[1] - peak_j.shifts[1]).abs();

                            let h_affinity = (-((h_delta / h_tol).powi(2))).exp();
                            let n_affinity = (-((n_delta / n_tol).powi(2))).exp();

                            // Compute carbon affinity (1.0 if no common carbons)
                            let c_affinity = compute_carbon_affinity(carbons_i, carbons_j, c_tol);

                            // Combine H/N/C with geometric mean
                            // Count dimensions with actual data to avoid over-penalizing
                            let has_carbon = c_affinity < 1.0;
                            if has_carbon {
                                // Include carbon: geometric mean of 3 dimensions
                                (h_affinity * n_affinity * c_affinity).powf(1.0 / 3.0)
                            } else {
                                // H/N only: geometric mean of 2 dimensions
                                (h_affinity * n_affinity).sqrt()
                            }
                        } else {
                            0.0
                        };

                        if affinity > 0.01 {
                            Some((i, j, affinity))
                        } else {
                            None
                        }
                    })
                    .collect::<Vec<_>>()
            })
            .collect();

        // Build sparse matrix from collected entries
        let mut triplets = TriMat::new((n_peaks, n_peaks));
        for (i, j, affinity) in entries {
            triplets.add_triplet(i, j, affinity);
            triplets.add_triplet(j, i, affinity); // Symmetric
        }

        triplets.to_csr()
    }

    /// Compute affinity between two peaks
    fn compute_peak_affinity(
        peak_i: &Peak,
        peak_j: &Peak,
        exp_i: Option<&&ExperimentDefinition>,
        exp_j: Option<&&ExperimentDefinition>,
        tolerance: &ToleranceSet,
    ) -> f64 {
        // Check experiment compatibility
        if let (Some(ei), Some(ej)) = (exp_i, exp_j) {
            if !Self::experiments_compatible(ei, ej) {
                return 0.0;
            }
        }

        // Find anchor dimensions (dimensions that should match)
        let anchor_dims = Self::find_anchor_dimensions(exp_i, exp_j);

        if anchor_dims.is_empty() {
            return 0.0; // No common anchors
        }

        // Compute affinity based on anchor matches
        let mut total_affinity = 0.0;
        let mut n_matches = 0;

        for (dim_i, dim_j, nucleus) in anchor_dims {
            if dim_i >= peak_i.shifts.len() || dim_j >= peak_j.shifts.len() {
                continue;
            }

            let shift_i = peak_i.shifts[dim_i];
            let shift_j = peak_j.shifts[dim_j];
            let tol = tolerance.get_tolerance(&nucleus);

            // Gaussian affinity: exp(-(delta/tol)^2)
            let delta = (shift_i - shift_j).abs();
            let affinity = (-((delta / tol).powi(2))).exp();

            total_affinity += affinity;
            n_matches += 1;
        }

        if n_matches == 0 {
            0.0
        } else {
            total_affinity / n_matches as f64
        }
    }

    /// Check if two experiments are compatible for same spin system
    ///
    /// Compatible experiments share anchor nuclei (typically H, N for backbone)
    fn experiments_compatible(exp_i: &ExperimentDefinition, exp_j: &ExperimentDefinition) -> bool {
        // For now, simple heuristic: both should have H and N dimensions
        // In future, use actual experiment definitions
        let has_hn_i = exp_i.dimensions.iter().any(|d| d.nucleus == Nucleus::H)
            && exp_i.dimensions.iter().any(|d| d.nucleus == Nucleus::N);
        let has_hn_j = exp_j.dimensions.iter().any(|d| d.nucleus == Nucleus::H)
            && exp_j.dimensions.iter().any(|d| d.nucleus == Nucleus::N);

        has_hn_i && has_hn_j
    }

    /// Find anchor dimensions between two experiments
    ///
    /// Returns Vec<(dim_i, dim_j, nucleus)> of dimensions that should match
    fn find_anchor_dimensions(
        exp_i: Option<&&ExperimentDefinition>,
        exp_j: Option<&&ExperimentDefinition>,
    ) -> Vec<(usize, usize, Nucleus)> {
        let mut anchors = Vec::new();

        if let (Some(ei), Some(ej)) = (exp_i, exp_j) {
            // Find matching H dimensions
            if let (Some(h_i), Some(h_j)) = (
                ei.dimensions.iter().position(|d| d.nucleus == Nucleus::H),
                ej.dimensions.iter().position(|d| d.nucleus == Nucleus::H),
            ) {
                anchors.push((h_i, h_j, Nucleus::H));
            }

            // Find matching N dimensions
            if let (Some(n_i), Some(n_j)) = (
                ei.dimensions.iter().position(|d| d.nucleus == Nucleus::N),
                ej.dimensions.iter().position(|d| d.nucleus == Nucleus::N),
            ) {
                anchors.push((n_i, n_j, Nucleus::N));
            }
        }

        anchors
    }

    /// Compute atom affinity between peak dimensions
    ///
    /// Returns probability that two peak dimensions represent the same atom
    pub fn compute_atom_affinity(
        peaks: &[Peak],
        experiments: &HashMap<PeakId, &ExperimentDefinition>,
        tolerance: &ToleranceSet,
    ) -> HashMap<(PeakDimension, PeakDimension), f64> {
        let mut affinities = HashMap::new();

        for peak_i in peaks {
            for peak_j in peaks {
                if peak_i.id == peak_j.id {
                    continue;
                }

                let exp_i = experiments.get(&peak_i.id);
                let exp_j = experiments.get(&peak_j.id);

                // Find dimensions that might represent the same atom
                let matching_dims = Self::find_matching_atom_dimensions(exp_i, exp_j);

                for (dim_i, dim_j, nucleus) in matching_dims {
                    if dim_i >= peak_i.shifts.len() || dim_j >= peak_j.shifts.len() {
                        continue;
                    }

                    let shift_i = peak_i.shifts[dim_i];
                    let shift_j = peak_j.shifts[dim_j];
                    let tol = tolerance.get_tolerance(&nucleus);

                    // Gaussian affinity
                    let delta = (shift_i - shift_j).abs();
                    let affinity = (-((delta / tol).powi(2))).exp();

                    if affinity > 0.01 {
                        let pd_i = PeakDimension::new(peak_i.id, dim_i);
                        let pd_j = PeakDimension::new(peak_j.id, dim_j);
                        affinities.insert((pd_i, pd_j), affinity);
                    }
                }
            }
        }

        affinities
    }

    /// Find dimensions that might represent the same atom
    fn find_matching_atom_dimensions(
        exp_i: Option<&&ExperimentDefinition>,
        exp_j: Option<&&ExperimentDefinition>,
    ) -> Vec<(usize, usize, Nucleus)> {
        let mut matches = Vec::new();

        if let (Some(ei), Some(ej)) = (exp_i, exp_j) {
            // For each dimension in exp_i, find matching in exp_j
            for (dim_i, desc_i) in ei.dimensions.iter().enumerate() {
                for (dim_j, desc_j) in ej.dimensions.iter().enumerate() {
                    // Same nucleus type
                    if desc_i.nucleus == desc_j.nucleus {
                        // Same residue offset (intra vs inter)
                        if desc_i.residue_offset == desc_j.residue_offset {
                            matches.push((dim_i, dim_j, desc_i.nucleus));
                        }
                    }
                }
            }
        }

        matches
    }
}

/// Cluster centroid for soft membership computation
#[derive(Debug, Clone)]
pub struct ClusterCentroid {
    /// H shift (dimension 0)
    pub h_shift: Option<f64>,
    /// N shift (dimension 1)
    pub n_shift: Option<f64>,
}

impl ClusterCentroid {
    /// Create from a cluster's member peaks
    pub fn from_peaks(peaks: &[&Peak], weights: &[f64]) -> Self {
        let mut h_sum = 0.0;
        let mut h_weight = 0.0;
        let mut n_sum = 0.0;
        let mut n_weight = 0.0;

        for (peak, &weight) in peaks.iter().zip(weights.iter()) {
            if peak.shifts.len() >= 1 {
                h_sum += peak.shifts[0] * weight;
                h_weight += weight;
            }
            if peak.shifts.len() >= 2 {
                n_sum += peak.shifts[1] * weight;
                n_weight += weight;
            }
        }

        Self {
            h_shift: if h_weight > 0.0 { Some(h_sum / h_weight) } else { None },
            n_shift: if n_weight > 0.0 { Some(n_sum / n_weight) } else { None },
        }
    }

    /// Compute affinity of a peak to this centroid
    pub fn affinity_to_peak(&self, peak: &Peak, tolerance: &ToleranceSet) -> f64 {
        let mut affinity = 1.0;
        let mut n_dims = 0;

        // H affinity
        if let (Some(h_centroid), Some(&h_peak)) = (self.h_shift, peak.shifts.get(0)) {
            let h_delta = (h_peak - h_centroid).abs();
            let h_affinity = (-((h_delta / tolerance.h_ppm).powi(2))).exp();
            affinity *= h_affinity;
            n_dims += 1;
        }

        // N affinity
        if let (Some(n_centroid), Some(&n_peak)) = (self.n_shift, peak.shifts.get(1)) {
            let n_delta = (n_peak - n_centroid).abs();
            let n_affinity = (-((n_delta / tolerance.n_ppm).powi(2))).exp();
            affinity *= n_affinity;
            n_dims += 1;
        }

        // Geometric mean
        if n_dims > 1 {
            affinity.powf(1.0 / n_dims as f64)
        } else {
            affinity
        }
    }
}

/// Compute soft cluster memberships for all peaks
///
/// For each peak, computes its probability of belonging to each cluster
/// based on Gaussian affinity to cluster centroids, converted via softmax.
///
/// # Arguments
/// * `peaks` - All peaks in the graph
/// * `clusters` - Map of cluster ID to member peak indices
/// * `tolerance` - Tolerance for affinity computation
/// * `temperature` - Softmax temperature (higher = more uniform, lower = more peaked)
///
/// # Returns
/// Map of (peak_index, cluster_id) -> membership probability
pub fn compute_soft_memberships(
    peaks: &[Peak],
    clusters: &[(crate::peak_graph::types::ClusterId, Vec<usize>)],
    tolerance: &ToleranceSet,
    temperature: f64,
) -> std::collections::HashMap<(usize, crate::peak_graph::types::ClusterId), f64> {
    use crate::peak_graph::types::ClusterId;

    let mut memberships = std::collections::HashMap::new();

    if clusters.is_empty() {
        return memberships;
    }

    // Compute centroids for each cluster
    let centroids: Vec<(ClusterId, ClusterCentroid)> = clusters
        .iter()
        .map(|(cluster_id, peak_indices)| {
            let cluster_peaks: Vec<&Peak> = peak_indices
                .iter()
                .filter_map(|&idx| peaks.get(idx))
                .collect();
            let weights = vec![1.0; cluster_peaks.len()]; // Equal weights initially
            (*cluster_id, ClusterCentroid::from_peaks(&cluster_peaks, &weights))
        })
        .collect();

    // For each peak, compute affinity to each cluster and softmax
    for (peak_idx, peak) in peaks.iter().enumerate() {
        let mut log_affinities = Vec::new();

        for (cluster_id, centroid) in &centroids {
            let affinity = centroid.affinity_to_peak(peak, tolerance);
            // Avoid log(0) - use small minimum
            let log_affinity = (affinity.max(1e-10)).ln() / temperature;
            log_affinities.push((*cluster_id, log_affinity));
        }

        // Softmax normalization
        let max_log = log_affinities
            .iter()
            .map(|(_, la)| *la)
            .fold(f64::NEG_INFINITY, f64::max);

        let sum_exp: f64 = log_affinities
            .iter()
            .map(|(_, la)| (la - max_log).exp())
            .sum();

        for (cluster_id, log_affinity) in &log_affinities {
            let prob = ((log_affinity - max_log).exp() / sum_exp).max(1e-6);
            memberships.insert((peak_idx, *cluster_id), prob);
        }
    }

    memberships
}

/// Update cluster memberships in a PeakGraph using soft clustering
///
/// This function:
/// 1. Computes centroids for all clusters
/// 2. Computes soft memberships for all peaks
/// 3. Updates the cluster's member_peaks with new probabilities
/// 4. Updates the graph's cluster_membership map
pub fn apply_soft_memberships(
    graph: &mut super::types::PeakGraph,
    tolerance: &ToleranceSet,
    temperature: f64,
) {
    use super::cluster::SpinSystemCluster;

    // Build cluster info: (cluster_id, peak_indices)
    let clusters: Vec<_> = graph
        .clusters
        .iter()
        .map(|(&cluster_id, cluster)| {
            let peak_indices: Vec<usize> = cluster
                .member_peaks
                .iter()
                .filter_map(|(peak_id, _)| {
                    graph.peaks.iter().position(|p| p.id == *peak_id)
                })
                .collect();
            (cluster_id, peak_indices)
        })
        .collect();

    // Compute soft memberships
    let soft_memberships = compute_soft_memberships(&graph.peaks, &clusters, tolerance, temperature);

    // Update cluster member_peaks
    for (&cluster_id, cluster) in graph.clusters.iter_mut() {
        for (peak_id, membership) in cluster.member_peaks.iter_mut() {
            if let Some(peak_idx) = graph.peaks.iter().position(|p| p.id == *peak_id) {
                if let Some(&new_prob) = soft_memberships.get(&(peak_idx, cluster_id)) {
                    *membership = new_prob;
                }
            }
        }
    }

    // Update graph's cluster_membership map
    for (peak_idx, peak) in graph.peaks.iter().enumerate() {
        let mut peak_memberships: Vec<_> = clusters
            .iter()
            .filter_map(|(cluster_id, _)| {
                soft_memberships
                    .get(&(peak_idx, *cluster_id))
                    .map(|&prob| (*cluster_id, prob))
            })
            .filter(|(_, prob)| *prob > 0.01) // Only include significant memberships
            .collect();

        // Sort by probability (highest first)
        peak_memberships.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());

        if !peak_memberships.is_empty() {
            graph.cluster_membership.insert(peak.id, peak_memberships);
        }
    }
}

/// Split clusters that have divergent carbon values from 3D experiments
///
/// This handles the "bridge" problem where 2D peaks (HSQC) connect separate
/// 3D peak groups that have incompatible carbon chemical shifts.
///
/// # Algorithm
/// 1. For each cluster, extract carbon shifts from peaks with carbon data
/// 2. Group carbon-bearing peaks by carbon similarity (single-linkage clustering)
/// 3. If multiple groups exist, split the cluster
/// 4. Redistribute non-carbon peaks to closest sub-cluster by H/N proximity
///
/// # Arguments
/// * `graph` - The peak graph with clusters to potentially split
/// * `tolerance` - Tolerance set (uses c_ppm for carbon comparison)
///
/// # Returns
/// Number of clusters that were split
pub fn split_clusters_by_carbon_divergence(
    graph: &mut super::types::PeakGraph,
    tolerance: &ToleranceSet,
) -> usize {
    use super::cluster::SpinSystemCluster;
    use super::types::ClusterId;

    // Clone experiment definitions to avoid borrow issues
    let experiment_definitions = graph.experiment_definitions.clone();

    // Build experiment ID to definition map
    let exp_id_to_def: HashMap<ExperimentId, &ExperimentDefinition> = experiment_definitions
        .values()
        .map(|exp| {
            let id = ExperimentId::new(exp.name.chars().fold(0u32, |acc, c| {
                acc.wrapping_add(c as u32)
            }));
            (id, exp)
        })
        .collect();

    // Build PeakId -> ExperimentId mapping from graph's peak_experiments vector
    // This is needed because peak.experiment_id is not set; the graph stores it separately
    let peak_to_exp: HashMap<PeakId, ExperimentId> = graph.peaks
        .iter()
        .enumerate()
        .map(|(idx, peak)| (peak.id, graph.peak_experiments.get(idx).copied().unwrap_or(ExperimentId::new(0))))
        .collect();

    // Collect cluster IDs to process (avoid borrow issues)
    let cluster_ids: Vec<ClusterId> = graph.clusters.keys().cloned().collect();
    let mut splits_performed = 0;

    for cluster_id in cluster_ids {
        // First, collect all the data we need without mutating graph
        let (peak_carbons, peaks_without_carbon, old_memberships) = {
            let cluster = match graph.clusters.get(&cluster_id) {
                Some(c) => c,
                None => continue,
            };

            // Get peaks in this cluster
            let peak_ids: Vec<PeakId> = cluster.member_peaks.iter().map(|(id, _)| *id).collect();
            if peak_ids.len() <= 1 {
                continue;
            }

            // Extract carbon shifts for each peak, along with H/N anchor coordinates
            let mut peak_carbons: Vec<(PeakId, HashMap<AtomName, f64>, f64, f64)> = Vec::new();
            let mut peaks_without_carbon: Vec<PeakId> = Vec::new();

            for &peak_id in &peak_ids {
                if let Some(peak) = graph.peaks.iter().find(|p| p.id == peak_id) {
                    let exp_id = peak_to_exp.get(&peak.id).copied().unwrap_or(ExperimentId::new(0));
                    let exp_def = exp_id_to_def.get(&exp_id).copied();
                    let carbons = extract_peak_carbon_shifts(peak, exp_def);

                    // Get H and N shifts (typically dimensions 0 and 1)
                    let h_shift = peak.shifts.get(0).copied().unwrap_or(0.0);
                    let n_shift = peak.shifts.get(1).copied().unwrap_or(0.0);

                    if carbons.is_empty() {
                        peaks_without_carbon.push(peak_id);
                    } else {
                        peak_carbons.push((peak_id, carbons, h_shift, n_shift));
                    }
                }
            }

            // Store old memberships
            let old_memberships: HashMap<PeakId, f64> = cluster
                .member_peaks
                .iter()
                .cloned()
                .collect();

            (peak_carbons, peaks_without_carbon, old_memberships)
        };

        // Need at least 2 carbon-bearing peaks to potentially split
        if peak_carbons.len() < 2 {
            continue;
        }

        // Group carbon-bearing peaks by H/N anchor, then check carbon consistency
        // Use tight H/N tolerance to separate peaks from different spin systems
        let tight_h_tolerance = 0.02;  // 0.02 ppm H - very tight
        let tight_n_tolerance = 0.10;  // 0.10 ppm N - very tight
        let carbon_groups = group_peaks_by_carbon_similarity(
            &peak_carbons,
            tolerance.c_ppm,
            tight_h_tolerance,
            tight_n_tolerance,
        );

        // If only one group, no split needed
        if carbon_groups.len() <= 1 {
            continue;
        }

        // Split needed! Remove old cluster and create new ones
        graph.clusters.remove(&cluster_id);
        splits_performed += 1;

        // Create new clusters for each carbon group
        let mut new_clusters: Vec<SpinSystemCluster> = Vec::new();

        for group in &carbon_groups {
            let new_id = graph.new_cluster_id();
            let mut new_cluster = SpinSystemCluster::new(new_id);

            // Add carbon-bearing peaks from this group
            for &peak_id in group {
                let membership = old_memberships.get(&peak_id).copied().unwrap_or(1.0);
                new_cluster.add_member_peak(peak_id, membership);
            }

            new_clusters.push(new_cluster);
        }

        // Redistribute non-carbon peaks to closest sub-cluster by H/N
        for peak_id in peaks_without_carbon {
            if let Some(peak) = graph.peaks.iter().find(|p| p.id == peak_id) {
                let best_cluster_idx = find_closest_cluster_by_hn(
                    peak,
                    &new_clusters,
                    &graph.peaks,
                    tolerance,
                );

                let membership = old_memberships.get(&peak_id).copied().unwrap_or(1.0);
                new_clusters[best_cluster_idx].add_member_peak(peak_id, membership);
            }
        }

        // Add new clusters to graph
        for cluster in new_clusters {
            graph.clusters.insert(cluster.id, cluster);
        }
    }

    splits_performed
}

/// Group peaks by H/N anchor position first, then verify groups have consistent carbons.
///
/// The strategy:
/// 1. Group carbon-bearing peaks by their H/N anchor position (tight tolerance)
/// 2. For each H/N group, collect all carbon values
/// 3. Check if any two H/N groups can be proven DIFFERENT by their carbons
/// 4. Groups with divergent carbons become separate final groups
///
/// This handles HNCACB where each peak has only CA or CB (not both).
/// Peaks from the same spin system share the same H/N anchor.
fn group_peaks_by_carbon_similarity(
    peak_carbons: &[(PeakId, HashMap<AtomName, f64>, f64, f64)], // (id, carbons, H, N)
    c_tolerance: f64,
    h_tolerance: f64,
    n_tolerance: f64,
) -> Vec<Vec<PeakId>> {
    let n = peak_carbons.len();
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return vec![vec![peak_carbons[0].0]];
    }

    // Union-Find for clustering
    let mut parent: Vec<usize> = (0..n).collect();

    fn find(parent: &mut [usize], i: usize) -> usize {
        if parent[i] != i {
            parent[i] = find(parent, parent[i]);
        }
        parent[i]
    }

    fn union(parent: &mut [usize], i: usize, j: usize) {
        let pi = find(parent, i);
        let pj = find(parent, j);
        if pi != pj {
            parent[pi] = pj;
        }
    }

    // Step 1: Group by H/N anchor position (tight tolerance)
    // Peaks with similar H/N are likely from the same spin system
    for i in 0..n {
        for j in (i + 1)..n {
            let (_, _, h_i, n_i) = &peak_carbons[i];
            let (_, _, h_j, n_j) = &peak_carbons[j];

            let h_delta = (h_i - h_j).abs();
            let n_delta = (n_i - n_j).abs();

            // Use tight H/N tolerance to group peaks from same spin system
            if h_delta <= h_tolerance && n_delta <= n_tolerance {
                union(&mut parent, i, j);
            }
        }
    }

    // Collect H/N-based groups
    let mut hn_groups: HashMap<usize, Vec<usize>> = HashMap::new();
    for i in 0..n {
        let root = find(&mut parent, i);
        hn_groups.entry(root).or_default().push(i);
    }

    // Step 2: For each H/N group, collect all carbons
    let mut group_carbons: HashMap<usize, HashMap<AtomName, Vec<f64>>> = HashMap::new();
    for (root, indices) in &hn_groups {
        let carbons = group_carbons.entry(*root).or_default();
        for &idx in indices {
            for (atom, shift) in &peak_carbons[idx].1 {
                carbons.entry(atom.clone()).or_default().push(*shift);
            }
        }
    }

    // Step 3: Check if H/N groups can be merged or should stay separate
    // Two groups can be merged if their carbons are compatible
    // Reset parent for group-level clustering
    let group_roots: Vec<usize> = hn_groups.keys().cloned().collect();
    let num_groups = group_roots.len();
    let mut group_parent: Vec<usize> = (0..num_groups).collect();

    for gi in 0..num_groups {
        for gj in (gi + 1)..num_groups {
            let root_i = group_roots[gi];
            let root_j = group_roots[gj];

            let carbons_i = &group_carbons[&root_i];
            let carbons_j = &group_carbons[&root_j];

            // Check for carbon compatibility between groups
            if groups_carbons_compatible(carbons_i, carbons_j, c_tolerance) {
                union(&mut group_parent, gi, gj);
            }
        }
    }

    // Step 4: Collect final groups by merging compatible H/N groups
    let mut final_groups: HashMap<usize, Vec<PeakId>> = HashMap::new();
    for (gi, &root) in group_roots.iter().enumerate() {
        let group_root = find(&mut group_parent, gi);
        for &idx in &hn_groups[&root] {
            final_groups.entry(group_root).or_default().push(peak_carbons[idx].0);
        }
    }

    final_groups.into_values().collect()
}

/// Check if two groups' carbons are compatible (could be same spin system)
fn groups_carbons_compatible(
    carbons_i: &HashMap<AtomName, Vec<f64>>,
    carbons_j: &HashMap<AtomName, Vec<f64>>,
    c_tolerance: f64,
) -> bool {
    // Find common atom types
    let common_atoms: Vec<&AtomName> = carbons_i
        .keys()
        .filter(|a| carbons_j.contains_key(*a))
        .collect();

    if common_atoms.is_empty() {
        // No common carbon atoms - can't distinguish, assume compatible
        return true;
    }

    // For each common atom type, check if the values are compatible
    let divergence_threshold = 3.0 * c_tolerance;

    for atom in common_atoms {
        let shifts_i = &carbons_i[atom];
        let shifts_j = &carbons_j[atom];

        // Compare average shifts for this atom type
        let avg_i: f64 = shifts_i.iter().sum::<f64>() / shifts_i.len() as f64;
        let avg_j: f64 = shifts_j.iter().sum::<f64>() / shifts_j.len() as f64;

        let delta = (avg_i - avg_j).abs();

        if delta > divergence_threshold {
            return false; // Definitely different spin systems
        }
    }

    true
}

/// Check if two sets of carbon shifts are compatible (within tolerance)
fn carbons_are_compatible(
    carbons_i: &HashMap<AtomName, f64>,
    carbons_j: &HashMap<AtomName, f64>,
    c_tolerance: f64,
) -> bool {
    // Find common carbon atoms
    let common_atoms: Vec<&AtomName> = carbons_i
        .keys()
        .filter(|a| carbons_j.contains_key(*a))
        .collect();

    if common_atoms.is_empty() {
        // No common carbons - assume compatible (can't tell)
        return true;
    }

    // Check if ALL common carbons are within tolerance
    // Use 3 * tolerance as the threshold for "definitely different"
    let divergence_threshold = 3.0 * c_tolerance;

    for atom in common_atoms {
        let shift_i = carbons_i[atom];
        let shift_j = carbons_j[atom];
        let delta = (shift_i - shift_j).abs();

        if delta > divergence_threshold {
            return false; // Definitely different spin systems
        }
    }

    true
}

/// Find the closest cluster to a peak based on H/N chemical shifts
fn find_closest_cluster_by_hn(
    peak: &Peak,
    clusters: &[super::cluster::SpinSystemCluster],
    all_peaks: &[Peak],
    tolerance: &ToleranceSet,
) -> usize {
    if clusters.is_empty() {
        return 0;
    }
    if clusters.len() == 1 {
        return 0;
    }

    let peak_h = peak.shifts.get(0).copied().unwrap_or(0.0);
    let peak_n = peak.shifts.get(1).copied().unwrap_or(0.0);

    let mut best_idx = 0;
    let mut best_affinity = f64::NEG_INFINITY;

    for (idx, cluster) in clusters.iter().enumerate() {
        // Compute average H/N of cluster members
        let mut h_sum = 0.0;
        let mut n_sum = 0.0;
        let mut count = 0.0;

        for (member_id, membership) in &cluster.member_peaks {
            if let Some(member_peak) = all_peaks.iter().find(|p| p.id == *member_id) {
                if let (Some(&h), Some(&n)) = (member_peak.shifts.get(0), member_peak.shifts.get(1)) {
                    h_sum += h * membership;
                    n_sum += n * membership;
                    count += membership;
                }
            }
        }

        if count > 0.0 {
            let cluster_h = h_sum / count;
            let cluster_n = n_sum / count;

            let h_delta = (peak_h - cluster_h).abs();
            let n_delta = (peak_n - cluster_n).abs();

            let h_affinity = (-((h_delta / tolerance.h_ppm).powi(2))).exp();
            let n_affinity = (-((n_delta / tolerance.n_ppm).powi(2))).exp();
            let affinity = (h_affinity * n_affinity).sqrt();

            if affinity > best_affinity {
                best_affinity = affinity;
                best_idx = idx;
            }
        }
    }

    best_idx
}

#[cfg(test)]
mod tests {
    use super::*;
    use nmraster_core::ExperimentId;
    use nmraster_experiments::DimensionDescriptor;

    fn create_test_peak(id: u32, shifts: Vec<f64>) -> Peak {
        Peak {
            id: PeakId::new(id),
            experiment_id: ExperimentId::new(0),
            shifts,
            intensity: 1000.0,
            volume: Some(500.0),
            sign: 1,
        }
    }

    fn create_test_experiment(nuclei: Vec<Nucleus>) -> ExperimentDefinition {
        use nmraster_experiments::{AtomSelector, ResidueOffset};

        let dimensions: Vec<DimensionDescriptor> = nuclei
            .into_iter()
            .enumerate()
            .map(|(i, n)| {
                let atoms = match n {
                    Nucleus::H => vec![nmraster_core::AtomName::H],
                    Nucleus::N => vec![nmraster_core::AtomName::N],
                    Nucleus::C => vec![nmraster_core::AtomName::CA],
                };
                DimensionDescriptor::new(
                    i,
                    n,
                    AtomSelector::Specific(atoms),
                    ResidueOffset::Intra,
                )
            })
            .collect();

        ExperimentDefinition::new("TEST", dimensions)
    }

    #[test]
    fn test_tolerance_sets() {
        let loose = ToleranceSet::loose();
        assert!(loose.h_ppm >= 0.10);
        assert!(loose.n_ppm >= 0.40);

        let tight = ToleranceSet::tight();
        assert!(tight.h_ppm < loose.h_ppm);
        assert!(tight.n_ppm < loose.n_ppm);

        // Tight should be based on linewidth (not arbitrary small values)
        assert!(tight.h_ppm >= 0.02);  // Not too tight for typical 1H linewidths
        assert!(tight.n_ppm >= 0.10);  // Not too tight for typical 15N linewidths
    }

    #[test]
    fn test_compute_peak_affinity_similar_shifts() {
        let peak1 = create_test_peak(1, vec![8.45, 120.3]);
        let peak2 = create_test_peak(2, vec![8.46, 120.4]); // Very similar

        let exp = create_test_experiment(vec![Nucleus::H, Nucleus::N]);
        let mut experiments = HashMap::new();
        experiments.insert(PeakId::new(1), &exp);
        experiments.insert(PeakId::new(2), &exp);

        let tolerance = ToleranceSet::medium();

        let affinity = AffinityMatrix::compute_peak_affinity(
            &peak1,
            &peak2,
            Some(&&exp),
            Some(&&exp),
            &tolerance,
        );

        assert!(affinity > 0.9); // Should be high for similar shifts
    }

    #[test]
    fn test_compute_peak_affinity_different_shifts() {
        let peak1 = create_test_peak(1, vec![8.45, 120.3]);
        let peak2 = create_test_peak(2, vec![9.50, 125.0]); // Very different

        let exp = create_test_experiment(vec![Nucleus::H, Nucleus::N]);
        let tolerance = ToleranceSet::medium();

        let affinity = AffinityMatrix::compute_peak_affinity(
            &peak1,
            &peak2,
            Some(&&exp),
            Some(&&exp),
            &tolerance,
        );

        assert!(affinity < 0.1); // Should be low for different shifts
    }

    #[test]
    fn test_experiments_compatible() {
        let exp_hn = create_test_experiment(vec![Nucleus::H, Nucleus::N, Nucleus::C]);
        let exp_hn2 = create_test_experiment(vec![Nucleus::H, Nucleus::N]);
        let exp_hc = create_test_experiment(vec![Nucleus::H, Nucleus::C, Nucleus::C]);

        assert!(AffinityMatrix::experiments_compatible(&exp_hn, &exp_hn2));
        assert!(!AffinityMatrix::experiments_compatible(&exp_hn, &exp_hc));
    }

    #[test]
    fn test_find_anchor_dimensions() {
        let exp1 = create_test_experiment(vec![Nucleus::H, Nucleus::N, Nucleus::C]);
        let exp2 = create_test_experiment(vec![Nucleus::H, Nucleus::N, Nucleus::C]);

        let anchors = AffinityMatrix::find_anchor_dimensions(Some(&&exp1), Some(&&exp2));

        assert_eq!(anchors.len(), 2); // H and N
        assert!(anchors.iter().any(|(_, _, n)| *n == Nucleus::H));
        assert!(anchors.iter().any(|(_, _, n)| *n == Nucleus::N));
    }
}
