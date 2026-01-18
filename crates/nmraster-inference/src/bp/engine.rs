//! Main belief propagation engine

use nmraster_core::ResidueId;
use std::collections::HashMap;

use crate::factor_graph::graph::AssignmentFactorGraph;
use crate::factor_graph::message::Message;
use crate::peak_graph::types::ClusterId;

use super::convergence::{compute_max_message_change, ConvergenceChecker};
use super::factor_to_variable::compute_all_factor_to_var_messages;
use super::variable_to_factor::compute_all_var_to_factor_messages;

/// Result of belief propagation
#[derive(Debug, Clone)]
pub struct BPResult {
    /// Whether BP converged
    pub converged: bool,

    /// Number of iterations run
    pub iterations: usize,

    /// Final marginal distributions
    pub marginals: HashMap<ClusterId, Message>,

    /// MAP assignment (most probable position for each cluster)
    pub assignments: HashMap<ClusterId, ResidueId>,

    /// Final max message change
    pub final_max_change: f64,
}

/// Belief propagation engine
///
/// Runs iterative message passing between variables and factors until
/// convergence or max iterations reached.
pub struct BeliefPropagationEngine {
    /// The factor graph
    graph: AssignmentFactorGraph,

    /// Maximum iterations
    max_iterations: usize,

    /// Convergence threshold
    convergence_threshold: f64,

    /// Message damping factor (0.0 = no damping, 1.0 = full damping)
    damping: f64,

    /// Convergence checker
    checker: ConvergenceChecker,

    /// Current iteration
    current_iteration: usize,
}

impl BeliefPropagationEngine {
    /// Create a new BP engine with default settings
    pub fn new(graph: AssignmentFactorGraph) -> Self {
        // Use 1e-3 threshold for faster convergence
        // BP results are stable well before reaching high precision
        let threshold = 1e-3;
        Self {
            graph,
            max_iterations: 35,  // Reduced from 50 - convergence is usually reached earlier
            convergence_threshold: threshold,
            damping: 0.5,
            checker: ConvergenceChecker::new(threshold),
            current_iteration: 0,
        }
    }

    /// Set maximum iterations
    pub fn with_max_iterations(mut self, max_iterations: usize) -> Self {
        self.max_iterations = max_iterations;
        self
    }

    /// Set convergence threshold
    pub fn with_convergence_threshold(mut self, threshold: f64) -> Self {
        self.convergence_threshold = threshold;
        self.checker = ConvergenceChecker::new(threshold);
        self
    }

    /// Set damping factor
    pub fn with_damping(mut self, damping: f64) -> Self {
        self.damping = damping.clamp(0.0, 1.0);
        self
    }

    /// Run belief propagation until convergence or max iterations
    pub fn run(&mut self) -> Result<BPResult, String> {
        self.current_iteration = 0;
        self.checker.reset();

        let mut converged = false;
        let mut final_max_change = 0.0;

        while self.current_iteration < self.max_iterations && !converged {
            final_max_change = self.run_iteration();
            converged = self.checker.check_converged(final_max_change);
            self.current_iteration += 1;
        }

        // Only print final summary (not every 10 iterations)
        println!(
            "BP: {} iterations, converged = {}, max change = {:.6}",
            self.current_iteration, converged, final_max_change
        );

        // Compute final marginals and assignments
        let marginals = self.compute_marginals();
        let assignments = self.extract_map_assignment(&marginals);

        Ok(BPResult {
            converged,
            iterations: self.current_iteration,
            marginals,
            assignments,
            final_max_change,
        })
    }

    /// Run a single iteration of belief propagation
    ///
    /// Returns the maximum message change
    fn run_iteration(&mut self) -> f64 {
        // Take old messages (no clone - moves ownership)
        let old_var_to_factor = std::mem::take(&mut self.graph.messages_var_to_factor);

        // Step 1: Update all Variable → Factor messages
        let new_var_to_factor = compute_all_var_to_factor_messages(&self.graph);

        // Step 2: Apply damping and compute max change in one pass (avoids second clone)
        let (damped_var_to_factor, max_change) =
            self.apply_damping_with_change(&old_var_to_factor, &new_var_to_factor);

        // Step 3: Update graph with damped messages (direct assignment, no clone)
        self.graph.messages_var_to_factor = damped_var_to_factor;

        // Step 4: Update all Factor → Variable messages
        let new_factor_to_var = compute_all_factor_to_var_messages(&self.graph);
        self.graph.messages_factor_to_var = new_factor_to_var;

        max_change
    }

    /// Apply damping and compute max change in one pass (avoids extra clone)
    fn apply_damping_with_change(
        &self,
        old_messages: &HashMap<(ClusterId, crate::factor_graph::types::FactorId), Message>,
        new_messages: &HashMap<(ClusterId, crate::factor_graph::types::FactorId), Message>,
    ) -> (HashMap<(ClusterId, crate::factor_graph::types::FactorId), Message>, f64) {
        let mut damped = HashMap::with_capacity(new_messages.len());
        let mut max_change: f64 = 0.0;

        for (key, new_msg) in new_messages {
            let (damped_msg, change) = if let Some(old_msg) = old_messages.get(key) {
                let damped = self.damp_messages(old_msg, new_msg);
                // Compute change between old and damped message
                let change = Self::compute_message_change(old_msg, &damped);
                (damped, change)
            } else {
                (new_msg.clone(), 0.0)
            };

            max_change = max_change.max(change);
            damped.insert(*key, damped_msg);
        }

        (damped, max_change)
    }

    /// Compute L1 distance between two messages
    fn compute_message_change(m1: &Message, m2: &Message) -> f64 {
        let mut sum = 0.0;
        let mut all_positions = std::collections::HashSet::new();
        all_positions.extend(m1.log_probs.keys().copied());
        all_positions.extend(m2.log_probs.keys().copied());

        for pos in all_positions {
            let p1 = m1.prob(pos).unwrap_or(0.0);
            let p2 = m2.prob(pos).unwrap_or(0.0);
            sum += (p1 - p2).abs();
        }
        sum
    }

    /// Damp two messages together
    fn damp_messages(&self, old_msg: &Message, new_msg: &Message) -> Message {
        if self.damping == 0.0 {
            return new_msg.clone();
        }
        if self.damping == 1.0 {
            return old_msg.clone();
        }

        let mut result_log_probs = HashMap::new();

        // Get all positions from both messages
        let mut all_positions = std::collections::HashSet::new();
        all_positions.extend(old_msg.log_probs.keys());
        all_positions.extend(new_msg.log_probs.keys());

        for &pos in &all_positions {
            let p_old = old_msg.prob(pos).unwrap_or(1e-10);
            let p_new = new_msg.prob(pos).unwrap_or(1e-10);

            // Geometric average in probability space
            let p_damped = p_old.powf(self.damping) * p_new.powf(1.0 - self.damping);
            result_log_probs.insert(pos, p_damped.ln());
        }

        let mut message = Message::new(result_log_probs);
        message.normalize();
        message
    }

    /// Compute marginal distributions for all variables
    fn compute_marginals(&self) -> HashMap<ClusterId, Message> {
        self.graph.compute_all_marginals()
    }

    /// Extract MAP assignment from marginals
    fn extract_map_assignment(
        &self,
        marginals: &HashMap<ClusterId, Message>,
    ) -> HashMap<ClusterId, ResidueId> {
        let mut assignments = HashMap::new();

        for (cluster_id, marginal) in marginals {
            if let Some((best_pos, _prob)) = marginal.argmax() {
                assignments.insert(*cluster_id, best_pos);
            }
        }

        assignments
    }

    /// Get reference to the factor graph
    pub fn graph(&self) -> &AssignmentFactorGraph {
        &self.graph
    }

    /// Get mutable reference to the factor graph
    pub fn graph_mut(&mut self) -> &mut AssignmentFactorGraph {
        &mut self.graph
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::factor_graph::types::{Factor, Variable};

    #[test]
    fn test_engine_creation() {
        let graph = AssignmentFactorGraph::new();
        let engine = BeliefPropagationEngine::new(graph);

        assert_eq!(engine.max_iterations, 100);
        assert_eq!(engine.convergence_threshold, 1e-6);
        assert_eq!(engine.damping, 0.5);
    }

    #[test]
    fn test_engine_with_settings() {
        let graph = AssignmentFactorGraph::new();
        let engine = BeliefPropagationEngine::new(graph)
            .with_max_iterations(50)
            .with_convergence_threshold(1e-4)
            .with_damping(0.3);

        assert_eq!(engine.max_iterations, 50);
        assert_eq!(engine.convergence_threshold, 1e-4);
        assert_eq!(engine.damping, 0.3);
    }

    #[test]
    fn test_damping_clamp() {
        let graph = AssignmentFactorGraph::new();
        let engine1 = BeliefPropagationEngine::new(graph.clone()).with_damping(-0.5);
        assert_eq!(engine1.damping, 0.0);

        let engine2 = BeliefPropagationEngine::new(graph).with_damping(1.5);
        assert_eq!(engine2.damping, 1.0);
    }

    #[test]
    fn test_run_empty_graph() {
        let graph = AssignmentFactorGraph::new();
        let mut engine = BeliefPropagationEngine::new(graph);

        let result = engine.run();
        assert!(result.is_ok());

        let bp_result = result.unwrap();
        assert!(bp_result.converged);  // Empty graph converges after window_size iterations
        assert_eq!(bp_result.iterations, 3);  // Needs 3 consecutive iterations with 0.0 change
        assert_eq!(bp_result.marginals.len(), 0);
        assert_eq!(bp_result.assignments.len(), 0);
    }

    #[test]
    fn test_run_single_variable() {
        let mut graph = AssignmentFactorGraph::new();
        let cluster_id = ClusterId::new(0);
        let positions = vec![ResidueId::new(1), ResidueId::new(2)];

        let variable = Variable::new(cluster_id, positions);
        graph.add_variable(variable);

        let mut position_log_probs = HashMap::new();
        position_log_probs.insert(ResidueId::new(1), 0.8_f64.ln());
        position_log_probs.insert(ResidueId::new(2), 0.2_f64.ln());

        let factor = Factor::TypeLikelihood {
            cluster: cluster_id,
            position_log_probs,
        };
        graph.add_factor(factor);

        let mut engine = BeliefPropagationEngine::new(graph).with_max_iterations(10);

        let result = engine.run().unwrap();

        assert!(result.converged);
        assert_eq!(result.marginals.len(), 1);
        assert_eq!(result.assignments.len(), 1);

        // Best assignment should be position 1 (higher probability)
        assert_eq!(result.assignments[&cluster_id], ResidueId::new(1));
    }
}
