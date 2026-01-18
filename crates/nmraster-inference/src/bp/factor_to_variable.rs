//! Factor → Variable message computation

use nmraster_core::ResidueId;
use rayon::prelude::*;
use std::collections::HashMap;

use crate::factor_graph::graph::AssignmentFactorGraph;
use crate::factor_graph::message::Message;
use crate::factor_graph::types::{Factor, FactorId};
use crate::peak_graph::types::ClusterId;

/// Compute message from factor to variable
///
/// Different factor types have different message computations:
/// - **TypeLikelihood**: Simply return position probabilities
/// - **SequentialConnectivity**: Marginalize over adjacent cluster
/// - **PositionUniqueness**: Penalize if other clusters claim same position
/// - **TypeCount**: Bonus/penalty based on current amino acid counts
pub fn compute_factor_to_var_message(
    graph: &AssignmentFactorGraph,
    factor_id: FactorId,
    target_cluster: ClusterId,
) -> Message {
    let factor = match graph.get_factor(factor_id) {
        Some(f) => f,
        None => return Message::empty(),
    };

    let variable = match graph.get_variable(target_cluster) {
        Some(v) => v,
        None => return Message::empty(),
    };

    match factor {
        Factor::TypeLikelihood {
            cluster,
            position_log_probs,
        } => compute_type_likelihood_message(
            cluster,
            position_log_probs,
            target_cluster,
            &variable.possible_positions,
        ),

        Factor::SequentialConnectivity {
            predecessor,
            successor,
            link_score,
        } => compute_sequential_connectivity_message(
            graph,
            factor_id,
            *predecessor,
            *successor,
            *link_score,
            target_cluster,
            &variable.possible_positions,
        ),

        Factor::PositionUniqueness {
            position,
            competing_clusters,
        } => compute_position_uniqueness_message(
            graph,
            factor_id,
            *position,
            competing_clusters,
            target_cluster,
            &variable.possible_positions,
        ),

        Factor::TypeCount {
            amino_acid,
            expected_count,
            candidate_clusters,
        } => compute_type_count_message(
            graph,
            factor_id,
            *amino_acid,
            *expected_count,
            candidate_clusters,
            target_cluster,
            &variable.possible_positions,
        ),
    }
}

/// TypeLikelihood factor: Just return the position log probabilities
fn compute_type_likelihood_message(
    cluster: &ClusterId,
    position_log_probs: &HashMap<ResidueId, f64>,
    target_cluster: ClusterId,
    possible_positions: &[ResidueId],
) -> Message {
    if *cluster != target_cluster {
        return Message::empty();
    }

    // Filter to only positions in variable's domain
    let mut filtered_log_probs = HashMap::new();
    for &pos in possible_positions {
        if let Some(&log_prob) = position_log_probs.get(&pos) {
            filtered_log_probs.insert(pos, log_prob);
        }
    }

    let mut message = Message::new(filtered_log_probs);
    message.normalize();
    message
}

/// SequentialConnectivity factor: Marginalize over the other cluster
///
/// Uses SOFT constraints - sequential positions get a bonus (link_score),
/// non-sequential positions get a penalty but aren't excluded.
fn compute_sequential_connectivity_message(
    graph: &AssignmentFactorGraph,
    factor_id: FactorId,
    predecessor: ClusterId,
    successor: ClusterId,
    link_score: f64,
    target_cluster: ClusterId,
    possible_positions: &[ResidueId],
) -> Message {
    // Determine which cluster is the "other" one
    let (other_cluster, is_predecessor) = if target_cluster == predecessor {
        (successor, true)
    } else if target_cluster == successor {
        (predecessor, false)
    } else {
        return Message::empty();
    };

    // Get message from other cluster to this factor
    let other_msg = match graph.get_message_var_to_factor(other_cluster, factor_id) {
        Some(msg) => msg,
        None => return Message::uniform(possible_positions),
    };

    let other_var = match graph.get_variable(other_cluster) {
        Some(v) => v,
        None => return Message::uniform(possible_positions),
    };

    // Soft constraint parameters:
    // - Sequential positions get bonus proportional to link_score
    // - Non-sequential positions get a small base probability (not zero!)
    // NOTE: Too harsh a penalty (like 0.02) causes BP to lock into wrong assignments.
    // Keep this soft (0.1-0.2) to allow BP to explore and find global optimum.
    let seq_bonus = link_score;  // Bonus for sequential (e.g., 0.8)
    let non_seq_penalty = 0.1;  // Previously working value for 84% accuracy

    let mut result_log_probs = HashMap::new();

    // For each position this cluster could take
    for &pos_target in possible_positions {
        let mut log_sum = f64::NEG_INFINITY;

        // Marginalize over all positions the other cluster could take
        for &pos_other in &other_var.possible_positions {
            // Check sequential constraint
            let compatible = if is_predecessor {
                // target is predecessor: pos_other should be pos_target + 1
                pos_other.0 == pos_target.0 + 1
            } else {
                // target is successor: pos_other should be pos_target - 1
                pos_other.0 + 1 == pos_target.0
            };

            // Use soft constraint: bonus for sequential, small penalty for non-sequential
            let constraint_prob = if compatible { seq_bonus } else { non_seq_penalty };
            let constraint_log_prob = constraint_prob.ln();

            let other_log_prob = other_msg.log_prob(pos_other).unwrap_or(f64::NEG_INFINITY);
            let combined = constraint_log_prob + other_log_prob;

            // Log-sum-exp accumulation
            log_sum = log_sum_exp_pair(log_sum, combined);
        }

        result_log_probs.insert(pos_target, log_sum);
    }

    let mut message = Message::new(result_log_probs);
    message.normalize();
    message
}

/// PositionUniqueness factor: Penalize if others claim this position
///
/// Uses the correct probability calculation for "at most one" constraint:
/// P(position available) = product over other clusters of P(cluster NOT at position)
///
/// This is different from summing probabilities (which can exceed 1.0).
fn compute_position_uniqueness_message(
    graph: &AssignmentFactorGraph,
    factor_id: FactorId,
    position: ResidueId,
    competing_clusters: &[ClusterId],
    target_cluster: ClusterId,
    possible_positions: &[ResidueId],
) -> Message {
    // Compute availability = product of (1 - P(other claims position))
    // This represents the probability that the position is NOT taken by any other cluster
    let mut availability = 1.0;

    for &other_cluster in competing_clusters {
        if other_cluster != target_cluster {
            if let Some(msg) = graph.get_message_var_to_factor(other_cluster, factor_id) {
                let p_other_here = msg.prob(position).unwrap_or(0.0);
                availability *= 1.0 - p_other_here;
            }
        }
    }

    // Clamp to avoid numerical issues (don't go to exactly zero)
    let availability = availability.max(0.001);

    let mut result_log_probs = HashMap::new();
    for &pos in possible_positions {
        if pos == position {
            // The target position gets the availability factor
            result_log_probs.insert(pos, availability.ln());
        } else {
            // Other positions are unconstrained by this factor
            result_log_probs.insert(pos, 0.0);
        }
    }

    Message::new(result_log_probs)
}

/// TypeCount factor: Bonus if under expected count, penalty if over
///
/// This factor encourages the number of clusters assigned to positions of a
/// given amino acid type to match the expected count from the sequence.
fn compute_type_count_message(
    graph: &AssignmentFactorGraph,
    factor_id: FactorId,
    amino_acid: nmraster_core::AminoAcid,
    expected_count: usize,
    candidate_clusters: &[ClusterId],
    target_cluster: ClusterId,
    possible_positions: &[ResidueId],
) -> Message {
    // Estimate how many other clusters are likely to be assigned to this amino acid type
    let mut other_count_estimate = 0.0;

    for &cluster in candidate_clusters {
        if cluster != target_cluster {
            if let Some(msg) = graph.get_message_var_to_factor(cluster, factor_id) {
                // Sum probabilities over positions that have the target amino acid
                // (iterate directly without sorting - just need sum, not order)
                for (&pos, &log_prob) in &msg.log_probs {
                    if let Some(pos_aa) = graph.get_amino_acid(pos) {
                        if pos_aa == amino_acid {
                            other_count_estimate += log_prob.exp();
                        }
                    }
                }
            }
        }
    }

    // For each position the target cluster could occupy:
    // - If position has matching AA and we're under count: bonus
    // - If position has matching AA and we're over count: penalty
    // - If position has different AA: neutral (no effect from this factor)
    let mut result_log_probs = HashMap::new();

    for &pos in possible_positions {
        let pos_aa = graph.get_amino_acid(pos);

        let log_prob = if pos_aa == Some(amino_acid) {
            // This position has the target amino acid type
            // Would assigning here satisfy or exceed the count?
            let count_if_assigned = other_count_estimate + 1.0;

            if count_if_assigned <= expected_count as f64 {
                // Under expected count: bonus for filling this position
                1.2_f64.ln()  // ~0.18, gives 1.2x probability boost
            } else {
                // Over expected count: penalty for exceeding
                0.8_f64.ln()  // ~-0.22, gives 0.8x probability reduction
            }
        } else {
            // Position has different amino acid type - neutral
            0.0
        };

        result_log_probs.insert(pos, log_prob);
    }

    Message::new(result_log_probs)
}

/// Log-sum-exp for two values (numerical stability)
fn log_sum_exp_pair(a: f64, b: f64) -> f64 {
    let max = a.max(b);
    if max.is_infinite() && max.is_sign_negative() {
        return max;
    }
    max + ((a - max).exp() + (b - max).exp()).ln()
}

/// Compute all factor-to-variable messages in the graph (parallel)
pub fn compute_all_factor_to_var_messages(
    graph: &AssignmentFactorGraph,
) -> HashMap<(FactorId, ClusterId), Message> {
    // Collect all (factor_id, cluster_id) pairs first
    let pairs: Vec<(FactorId, ClusterId)> = (0..graph.factors.len())
        .flat_map(|factor_idx| {
            let factor_id = FactorId(factor_idx);
            graph
                .get_factor_variables(factor_id)
                .iter()
                .map(move |&cluster_id| (factor_id, cluster_id))
        })
        .collect();

    // Compute messages in parallel
    pairs
        .into_par_iter()
        .map(|(factor_id, cluster_id)| {
            let message = compute_factor_to_var_message(graph, factor_id, cluster_id);
            ((factor_id, cluster_id), message)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::factor_graph::types::Variable;
    use nmraster_core::AminoAcid;

    #[test]
    fn test_type_likelihood_message() {
        let cluster = ClusterId::new(0);
        let mut position_log_probs = HashMap::new();
        position_log_probs.insert(ResidueId::new(1), 0.8_f64.ln());
        position_log_probs.insert(ResidueId::new(2), 0.2_f64.ln());

        let possible_positions = vec![ResidueId::new(1), ResidueId::new(2)];

        let message = compute_type_likelihood_message(
            &cluster,
            &position_log_probs,
            cluster,
            &possible_positions,
        );

        // Should match input probabilities (normalized)
        let (best_pos, prob) = message.argmax().unwrap();
        assert_eq!(best_pos, ResidueId::new(1));
        assert!(prob > 0.7); // Should be ~0.8 after normalization
    }

    #[test]
    fn test_position_uniqueness_no_competition() {
        let graph = AssignmentFactorGraph::new();
        let position = ResidueId::new(5);
        let target_cluster = ClusterId::new(0);
        let competing_clusters = vec![target_cluster];
        let possible_positions = vec![ResidueId::new(5), ResidueId::new(6)];

        let message = compute_position_uniqueness_message(
            &graph,
            FactorId(0),
            position,
            &competing_clusters,
            target_cluster,
            &possible_positions,
        );

        // No other clusters competing, so no penalty
        let p_target = message.prob(position).unwrap();
        assert!(p_target > 0.5); // Should be high (no penalty)
    }

    #[test]
    fn test_log_sum_exp_pair() {
        let a = 1.0_f64.ln();
        let b = 2.0_f64.ln();
        let result = log_sum_exp_pair(a, b);

        // log(1 + 2) = log(3)
        assert!((result - 3.0_f64.ln()).abs() < 1e-10);
    }

    #[test]
    fn test_log_sum_exp_with_neg_infinity() {
        let a = f64::NEG_INFINITY;
        let b = 2.0_f64.ln();
        let result = log_sum_exp_pair(a, b);

        // log(0 + 2) = log(2)
        assert!((result - 2.0_f64.ln()).abs() < 1e-10);
    }

    #[test]
    fn test_type_count_message() {
        let graph = AssignmentFactorGraph::new();
        let amino_acid = AminoAcid::Ala;
        let expected_count = 5;
        let target_cluster = ClusterId::new(0);
        let candidate_clusters = vec![target_cluster];
        let possible_positions = vec![ResidueId::new(1)];

        let message = compute_type_count_message(
            &graph,
            FactorId(0),
            amino_acid,
            expected_count,
            &candidate_clusters,
            target_cluster,
            &possible_positions,
        );

        // Should have a message for the position
        assert!(!message.is_empty());
    }
}
