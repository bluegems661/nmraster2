//! Variable → Factor message computation

use rayon::prelude::*;

use crate::factor_graph::graph::AssignmentFactorGraph;
use crate::factor_graph::message::Message;
use crate::factor_graph::types::FactorId;
use crate::peak_graph::types::ClusterId;

/// Compute message from variable to factor
///
/// The variable-to-factor message is the **cavity distribution** - the product
/// of all incoming factor messages EXCEPT the target factor.
///
/// This represents the variable's belief about its assignment, excluding
/// information from the factor we're sending the message to.
///
/// # Algorithm
///
/// ```text
/// μ_v→f(assignment) = ∏_{f' ≠ f} μ_{f'→v}(assignment)
/// ```
///
/// In log space:
/// ```text
/// log μ_v→f(assignment) = Σ_{f' ≠ f} log μ_{f'→v}(assignment)
/// ```
pub fn compute_var_to_factor_message(
    graph: &AssignmentFactorGraph,
    cluster_id: ClusterId,
    target_factor_id: FactorId,
) -> Message {
    let variable = match graph.get_variable(cluster_id) {
        Some(v) => v,
        None => return Message::empty(),
    };

    // Start with uniform distribution
    let mut message = Message::uniform(&variable.possible_positions);

    // Multiply by all incoming factor messages EXCEPT the target
    for &factor_id in graph.get_variable_factors(cluster_id) {
        if factor_id != target_factor_id {
            if let Some(incoming) = graph.get_message_factor_to_var(factor_id, cluster_id) {
                message = message.multiply(incoming);
            }
        }
    }

    // Normalize to sum to 1.0
    message.normalize();
    message
}

/// Compute all variable-to-factor messages in the graph (parallel)
pub fn compute_all_var_to_factor_messages(
    graph: &AssignmentFactorGraph,
) -> std::collections::HashMap<(ClusterId, FactorId), Message> {
    // Collect all (cluster_id, factor_id) pairs first
    let pairs: Vec<(ClusterId, FactorId)> = graph
        .variables
        .keys()
        .flat_map(|&cluster_id| {
            graph
                .get_variable_factors(cluster_id)
                .iter()
                .map(move |&factor_id| (cluster_id, factor_id))
        })
        .collect();

    // Compute messages in parallel
    pairs
        .into_par_iter()
        .map(|(cluster_id, factor_id)| {
            let message = compute_var_to_factor_message(graph, cluster_id, factor_id);
            ((cluster_id, factor_id), message)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::factor_graph::types::{Factor, Variable};
    use nmraster_core::ResidueId;
    use std::collections::HashMap;

    #[test]
    fn test_cavity_with_single_factor() {
        let mut graph = AssignmentFactorGraph::new();
        let cluster_id = ClusterId::new(0);
        let positions = vec![ResidueId::new(1), ResidueId::new(2)];

        let variable = Variable::new(cluster_id, positions.clone());
        graph.add_variable(variable);

        let mut position_log_probs = HashMap::new();
        position_log_probs.insert(ResidueId::new(1), 0.8_f64.ln());
        position_log_probs.insert(ResidueId::new(2), 0.2_f64.ln());

        let factor = Factor::TypeLikelihood {
            cluster: cluster_id,
            position_log_probs,
        };
        let factor_id = graph.add_factor(factor);

        // Message to the only factor should be uniform (no other factors)
        let message = compute_var_to_factor_message(&graph, cluster_id, factor_id);

        // Should be uniform: 0.5 for each position
        let p1 = message.prob(ResidueId::new(1)).unwrap();
        let p2 = message.prob(ResidueId::new(2)).unwrap();

        assert!((p1 - 0.5).abs() < 1e-10);
        assert!((p2 - 0.5).abs() < 1e-10);
    }

    #[test]
    fn test_cavity_with_multiple_factors() {
        let mut graph = AssignmentFactorGraph::new();
        let cluster_id = ClusterId::new(0);
        let positions = vec![ResidueId::new(1), ResidueId::new(2)];

        let variable = Variable::new(cluster_id, positions.clone());
        graph.add_variable(variable);

        // Add two factors
        let mut position_log_probs1 = HashMap::new();
        position_log_probs1.insert(ResidueId::new(1), 0.8_f64.ln());
        position_log_probs1.insert(ResidueId::new(2), 0.2_f64.ln());

        let factor1 = Factor::TypeLikelihood {
            cluster: cluster_id,
            position_log_probs: position_log_probs1.clone(),
        };
        let factor_id1 = graph.add_factor(factor1);

        let mut position_log_probs2 = HashMap::new();
        position_log_probs2.insert(ResidueId::new(1), 0.6_f64.ln());
        position_log_probs2.insert(ResidueId::new(2), 0.4_f64.ln());

        let factor2 = Factor::TypeLikelihood {
            cluster: cluster_id,
            position_log_probs: position_log_probs2.clone(),
        };
        let factor_id2 = graph.add_factor(factor2);

        // Set factor→variable messages
        graph.set_message_factor_to_var(factor_id1, cluster_id, Message::new(position_log_probs1));
        graph.set_message_factor_to_var(factor_id2, cluster_id, Message::new(position_log_probs2));

        // Message to factor1 should only include factor2's message
        let message = compute_var_to_factor_message(&graph, cluster_id, factor_id1);

        // Should be similar to factor2's message (normalized)
        let (best_pos, _) = message.argmax().unwrap();
        assert_eq!(best_pos, ResidueId::new(1));  // 0.6 > 0.4
    }

    #[test]
    fn test_compute_all_messages() {
        let mut graph = AssignmentFactorGraph::new();
        let cluster_id = ClusterId::new(0);
        let positions = vec![ResidueId::new(1)];

        let variable = Variable::new(cluster_id, positions.clone());
        graph.add_variable(variable);

        let mut position_log_probs = HashMap::new();
        position_log_probs.insert(ResidueId::new(1), 0.0);

        let factor = Factor::TypeLikelihood {
            cluster: cluster_id,
            position_log_probs,
        };
        graph.add_factor(factor);

        let messages = compute_all_var_to_factor_messages(&graph);
        assert_eq!(messages.len(), 1);
    }

    #[test]
    fn test_empty_variable() {
        let graph = AssignmentFactorGraph::new();
        let cluster_id = ClusterId::new(999);
        let factor_id = FactorId(0);

        let message = compute_var_to_factor_message(&graph, cluster_id, factor_id);
        assert!(message.is_empty());
    }
}
