//! Final assignment extraction utilities

use nmraster_core::ResidueId;
use pathfinding::kuhn_munkres::kuhn_munkres_min;
use pathfinding::matrix::Matrix;
use std::collections::{HashMap, HashSet};

use crate::factor_graph::message::Message;
use crate::peak_graph::types::ClusterId;

/// Extract final discrete assignment from marginal probabilities
///
/// Uses Global MAP estimation via Hungarian algorithm (Kuhn-Munkres) to find
/// the optimal 1-to-1 assignment of clusters to residue positions.
///
/// This is fundamentally different from per-cluster argmax: it finds the globally
/// optimal assignment where each position can only be assigned once.
///
/// # Arguments
///
/// * `marginals` - Final marginal distributions from belief propagation
/// * `min_confidence` - Minimum probability to include in output (default: 0.0)
///
/// # Returns
///
/// HashMap mapping cluster IDs to residue IDs, filtered by confidence
pub fn extract_final_assignment(
    marginals: &HashMap<ClusterId, Message>,
    min_confidence: f64,
) -> HashMap<ClusterId, ResidueId> {
    if marginals.is_empty() {
        return HashMap::new();
    }

    // Collect all clusters and all possible positions
    // Sort for deterministic ordering (HashMap/HashSet iteration is non-deterministic)
    let mut clusters: Vec<ClusterId> = marginals.keys().cloned().collect();
    clusters.sort_by_key(|c| c.0);

    let mut all_positions: HashSet<ResidueId> = HashSet::new();
    for marginal in marginals.values() {
        for &pos in marginal.log_probs.keys() {
            all_positions.insert(pos);
        }
    }
    let mut positions: Vec<ResidueId> = all_positions.into_iter().collect();
    positions.sort_by_key(|r| r.0);

    let n_clusters = clusters.len();
    let n_positions = positions.len();

    // For Hungarian algorithm, we need a square matrix
    // If more clusters than positions, some clusters won't be assigned
    // If more positions than clusters, some positions won't be used
    let size = n_clusters.max(n_positions);

    // Build cost matrix: cost[i][j] = -log(P(cluster_i -> position_j))
    // We use negative log probability so minimizing cost = maximizing probability
    // Use a large value (not infinity) for impossible assignments
    const LARGE_COST: i64 = 1_000_000_000; // Large but finite
    const SCALE: f64 = 1_000_000.0; // Scale to convert to i64

    let mut cost_data = vec![LARGE_COST; size * size];

    for (i, cluster_id) in clusters.iter().enumerate() {
        if let Some(marginal) = marginals.get(cluster_id) {
            for (j, &pos) in positions.iter().enumerate() {
                if let Some(log_prob) = marginal.log_prob(pos) {
                    // Cost = -log(prob), scaled to integer
                    // Since log_prob is negative (prob < 1), -log_prob is positive
                    let cost = (-log_prob * SCALE) as i64;
                    cost_data[i * size + j] = cost.min(LARGE_COST - 1);
                }
            }
        }
    }

    // Add dummy rows/columns with high cost for padding
    // (already initialized to LARGE_COST)

    let cost_matrix = Matrix::from_vec(size, size, cost_data)
        .expect("Failed to create cost matrix");

    // Solve the assignment problem
    let (_total_cost, assignment) = kuhn_munkres_min(&cost_matrix);

    // Extract assignments from the result
    let mut assignments = HashMap::new();

    for (i, &j) in assignment.iter().enumerate() {
        // Skip if this is a dummy cluster (padding) or assigned to dummy position
        if i >= n_clusters || j >= n_positions {
            continue;
        }

        let cluster_id = clusters[i];
        let residue_id = positions[j];

        // Check if this is a valid assignment (not infinite cost)
        let cost = cost_matrix[(i, j)];
        if cost >= LARGE_COST - 1 {
            continue;
        }

        // Get the actual probability for confidence check
        let prob = marginals
            .get(&cluster_id)
            .and_then(|m| m.prob(residue_id))
            .unwrap_or(0.0);

        if prob >= min_confidence {
            assignments.insert(cluster_id, residue_id);
        }
    }

    assignments
}

/// Legacy per-cluster argmax extraction (for comparison/debugging)
///
/// This is the old method that doesn't enforce global uniqueness.
/// Multiple clusters can be assigned to the same position.
#[allow(dead_code)]
pub fn extract_per_cluster_argmax(
    marginals: &HashMap<ClusterId, Message>,
    min_confidence: f64,
) -> HashMap<ClusterId, ResidueId> {
    let mut assignments = HashMap::new();

    for (cluster_id, marginal) in marginals {
        if let Some((best_residue, probability)) = marginal.argmax() {
            if probability >= min_confidence {
                assignments.insert(*cluster_id, best_residue);
            }
        }
    }

    assignments
}

/// Compute assignment confidence scores
///
/// For each cluster assignment, compute a confidence score based on:
/// - Marginal probability of the assigned residue
/// - Entropy of the marginal distribution (lower = more confident)
/// - Gap between top probability and second-best (larger = more confident)
///
/// # Returns
///
/// HashMap mapping cluster IDs to confidence scores (0.0 to 1.0)
pub fn compute_assignment_confidence(
    marginals: &HashMap<ClusterId, Message>,
    assignments: &HashMap<ClusterId, ResidueId>,
) -> HashMap<ClusterId, f64> {
    let mut confidences = HashMap::new();

    for (cluster_id, assigned_residue) in assignments {
        if let Some(marginal) = marginals.get(cluster_id) {
            // Get probability of assigned residue
            let assigned_prob = marginal.prob(*assigned_residue).unwrap_or(0.0);

            // Compute entropy (uncertainty)
            let entropy = marginal.entropy();
            let max_entropy = (marginal.log_probs.len() as f64).ln();  // Maximum possible entropy

            // Normalized entropy: 0 (certain) to 1 (uniform)
            let normalized_entropy = if max_entropy > 0.0 {
                entropy / max_entropy
            } else {
                0.0
            };

            // Confidence = assigned probability × (1 - normalized_entropy)
            // This combines:
            // - High probability for assigned residue (good)
            // - Low entropy overall (confident, not spread out)
            let confidence = assigned_prob * (1.0 - normalized_entropy);

            confidences.insert(*cluster_id, confidence);
        }
    }

    confidences
}

/// Detect ambiguous assignments
///
/// Identifies clusters where the top assignment is not clearly better than alternatives.
///
/// # Arguments
///
/// * `marginals` - Marginal distributions
/// * `gap_threshold` - Minimum probability gap between top and second-best (default: 0.1)
///
/// # Returns
///
/// Vec of cluster IDs with ambiguous assignments
pub fn detect_ambiguous_assignments(
    marginals: &HashMap<ClusterId, Message>,
    gap_threshold: f64,
) -> Vec<ClusterId> {
    let mut ambiguous = Vec::new();

    for (cluster_id, marginal) in marginals {
        // Get top 2 probabilities
        let sorted = marginal.sorted_positions();
        if sorted.len() >= 2 {
            let (_, prob_1) = sorted[0];
            let (_, prob_2) = sorted[1];

            let gap = prob_1 - prob_2;
            if gap < gap_threshold {
                ambiguous.push(*cluster_id);
            }
        }
    }

    ambiguous
}

/// Summary statistics for assignment quality
#[derive(Debug, Clone)]
pub struct AssignmentQuality {
    /// Total number of clusters
    pub total_clusters: usize,

    /// Number of clusters with assignments
    pub assigned_clusters: usize,

    /// Number of ambiguous assignments
    pub ambiguous_count: usize,

    /// Average confidence score
    pub average_confidence: f64,

    /// Minimum confidence score
    pub min_confidence: f64,

    /// Maximum confidence score
    pub max_confidence: f64,
}

/// Compute overall assignment quality metrics
pub fn compute_assignment_quality(
    marginals: &HashMap<ClusterId, Message>,
    assignments: &HashMap<ClusterId, ResidueId>,
    gap_threshold: f64,
) -> AssignmentQuality {
    let confidences = compute_assignment_confidence(marginals, assignments);
    let ambiguous = detect_ambiguous_assignments(marginals, gap_threshold);

    let average_confidence = if confidences.is_empty() {
        0.0
    } else {
        confidences.values().sum::<f64>() / confidences.len() as f64
    };

    let min_confidence = confidences.values().copied().fold(f64::INFINITY, f64::min);
    let max_confidence = confidences.values().copied().fold(f64::NEG_INFINITY, f64::max);

    AssignmentQuality {
        total_clusters: marginals.len(),
        assigned_clusters: assignments.len(),
        ambiguous_count: ambiguous.len(),
        average_confidence,
        min_confidence: if min_confidence.is_finite() { min_confidence } else { 0.0 },
        max_confidence: if max_confidence.is_finite() { max_confidence } else { 0.0 },
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_marginal(probs: Vec<(ResidueId, f64)>) -> Message {
        let mut log_probs = HashMap::new();
        for (residue, prob) in probs {
            log_probs.insert(residue, prob.ln());
        }
        let mut msg = Message::new(log_probs);
        msg.normalize();
        msg
    }

    #[test]
    fn test_extract_final_assignment() {
        let mut marginals = HashMap::new();

        marginals.insert(
            ClusterId::new(0),
            make_marginal(vec![(ResidueId::new(1), 0.8), (ResidueId::new(2), 0.2)]),
        );

        marginals.insert(
            ClusterId::new(1),
            make_marginal(vec![(ResidueId::new(3), 0.6), (ResidueId::new(4), 0.4)]),
        );

        let assignments = extract_final_assignment(&marginals, 0.0);

        assert_eq!(assignments.len(), 2);
        assert_eq!(assignments[&ClusterId::new(0)], ResidueId::new(1));
        assert_eq!(assignments[&ClusterId::new(1)], ResidueId::new(3));
    }

    #[test]
    fn test_extract_with_min_confidence() {
        let mut marginals = HashMap::new();

        marginals.insert(
            ClusterId::new(0),
            make_marginal(vec![(ResidueId::new(1), 0.9), (ResidueId::new(2), 0.1)]),
        );

        marginals.insert(
            ClusterId::new(1),
            make_marginal(vec![(ResidueId::new(3), 0.4), (ResidueId::new(4), 0.6)]),
        );

        // Only keep assignments with prob >= 0.8
        let assignments = extract_final_assignment(&marginals, 0.8);

        assert_eq!(assignments.len(), 1);
        assert_eq!(assignments[&ClusterId::new(0)], ResidueId::new(1));
        assert!(!assignments.contains_key(&ClusterId::new(1)));  // 0.6 < 0.8
    }

    #[test]
    fn test_compute_assignment_confidence() {
        let mut marginals = HashMap::new();
        let mut assignments = HashMap::new();

        // High confidence: 90% probability, low entropy
        marginals.insert(
            ClusterId::new(0),
            make_marginal(vec![(ResidueId::new(1), 0.9), (ResidueId::new(2), 0.1)]),
        );
        assignments.insert(ClusterId::new(0), ResidueId::new(1));

        // Low confidence: 50% probability, high entropy
        marginals.insert(
            ClusterId::new(1),
            make_marginal(vec![(ResidueId::new(3), 0.5), (ResidueId::new(4), 0.5)]),
        );
        assignments.insert(ClusterId::new(1), ResidueId::new(3));

        let confidences = compute_assignment_confidence(&marginals, &assignments);

        assert_eq!(confidences.len(), 2);
        assert!(confidences[&ClusterId::new(0)] > confidences[&ClusterId::new(1)]);
    }

    #[test]
    fn test_detect_ambiguous_assignments() {
        let mut marginals = HashMap::new();

        // Clear winner (gap = 0.6)
        marginals.insert(
            ClusterId::new(0),
            make_marginal(vec![(ResidueId::new(1), 0.8), (ResidueId::new(2), 0.2)]),
        );

        // Ambiguous (gap = 0.1)
        marginals.insert(
            ClusterId::new(1),
            make_marginal(vec![(ResidueId::new(3), 0.55), (ResidueId::new(4), 0.45)]),
        );

        let ambiguous = detect_ambiguous_assignments(&marginals, 0.2);

        assert_eq!(ambiguous.len(), 1);
        assert_eq!(ambiguous[0], ClusterId::new(1));
    }

    #[test]
    fn test_assignment_quality() {
        let mut marginals = HashMap::new();
        let mut assignments = HashMap::new();

        marginals.insert(
            ClusterId::new(0),
            make_marginal(vec![(ResidueId::new(1), 0.9), (ResidueId::new(2), 0.1)]),
        );
        assignments.insert(ClusterId::new(0), ResidueId::new(1));

        marginals.insert(
            ClusterId::new(1),
            make_marginal(vec![(ResidueId::new(3), 0.6), (ResidueId::new(4), 0.4)]),
        );
        assignments.insert(ClusterId::new(1), ResidueId::new(3));

        let quality = compute_assignment_quality(&marginals, &assignments, 0.3);

        assert_eq!(quality.total_clusters, 2);
        assert_eq!(quality.assigned_clusters, 2);
        assert_eq!(quality.ambiguous_count, 1);  // Cluster 1 has gap < 0.3
        assert!(quality.average_confidence > 0.0);
        assert!(quality.min_confidence >= 0.0);
        assert!(quality.max_confidence <= 1.0);
    }
}
