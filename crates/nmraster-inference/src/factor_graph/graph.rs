//! Assignment factor graph structure

use nmraster_core::{AminoAcid, ResidueId};
use std::collections::HashMap;

use crate::peak_graph::types::ClusterId;

use super::message::Message;
use super::types::{Factor, FactorId, Variable};

/// Factor graph for NMR resonance assignment
///
/// The assignment factor graph represents the probabilistic assignment problem
/// as a bipartite graph connecting:
/// - **Variable nodes**: Cluster → Residue assignments
/// - **Factor nodes**: Probabilistic constraints
///
/// # Structure
///
/// ```text
/// Variables (clusters):     [C0] [C1] [C2] [C3] ...
///                             |    |    |    |
///                             v    v    v    v
/// Factors:           [Type][Seq][Uniq][Count]...
/// ```
///
/// # Message Passing
///
/// During belief propagation, messages flow between variables and factors:
/// - **Variable → Factor**: Beliefs about cluster assignments
/// - **Factor → Variable**: Constraints from probabilistic factors
///
/// # Example
///
/// ```
/// use nmraster_inference::factor_graph::AssignmentFactorGraph;
/// use nmraster_core::ResidueId;
/// use nmraster_inference::peak_graph::types::ClusterId;
/// use nmraster_inference::factor_graph::{Variable, Factor, Message};
/// use std::collections::HashMap;
///
/// // Create empty factor graph
/// let mut graph = AssignmentFactorGraph::new();
///
/// // Add variable
/// let cluster_id = ClusterId::new(0);
/// let positions = vec![ResidueId::new(1), ResidueId::new(2)];
/// let variable = Variable::new(cluster_id, positions);
/// graph.add_variable(variable);
///
/// // Add factor (type likelihood)
/// let mut position_log_probs = HashMap::new();
/// position_log_probs.insert(ResidueId::new(1), -0.5);
/// position_log_probs.insert(ResidueId::new(2), -1.0);
/// let factor = Factor::TypeLikelihood {
///     cluster: cluster_id,
///     position_log_probs,
/// };
/// let factor_id = graph.add_factor(factor);
///
/// assert_eq!(graph.n_variables(), 1);
/// assert_eq!(graph.n_factors(), 1);
/// ```
#[derive(Debug, Clone)]
pub struct AssignmentFactorGraph {
    /// Variables indexed by cluster ID
    pub variables: HashMap<ClusterId, Variable>,

    /// All factors in the graph
    pub factors: Vec<Factor>,

    /// Adjacency: Variable → connected factor IDs
    pub var_to_factors: HashMap<ClusterId, Vec<FactorId>>,

    /// Adjacency: Factor → connected cluster IDs
    pub factor_to_vars: HashMap<FactorId, Vec<ClusterId>>,

    /// Messages from variables to factors
    ///
    /// Key: (ClusterId, FactorId)
    /// Value: Message containing beliefs about assignments
    pub messages_var_to_factor: HashMap<(ClusterId, FactorId), Message>,

    /// Messages from factors to variables
    ///
    /// Key: (FactorId, ClusterId)
    /// Value: Message containing constraint from factor
    pub messages_factor_to_var: HashMap<(FactorId, ClusterId), Message>,

    /// Sequence information: ResidueId → AminoAcid mapping
    /// Used by TypeCount factor to know which positions have which amino acid type
    pub sequence_map: HashMap<ResidueId, AminoAcid>,
}

impl AssignmentFactorGraph {
    /// Create a new empty factor graph
    pub fn new() -> Self {
        Self {
            variables: HashMap::new(),
            factors: Vec::new(),
            var_to_factors: HashMap::new(),
            factor_to_vars: HashMap::new(),
            messages_var_to_factor: HashMap::new(),
            messages_factor_to_var: HashMap::new(),
            sequence_map: HashMap::new(),
        }
    }

    /// Set the sequence map (ResidueId → AminoAcid)
    pub fn set_sequence_map(&mut self, sequence_map: HashMap<ResidueId, AminoAcid>) {
        self.sequence_map = sequence_map;
    }

    /// Get the amino acid at a given position
    pub fn get_amino_acid(&self, residue_id: ResidueId) -> Option<AminoAcid> {
        self.sequence_map.get(&residue_id).copied()
    }

    /// Add a variable to the graph
    pub fn add_variable(&mut self, variable: Variable) {
        let cluster_id = variable.cluster_id;
        self.variables.insert(cluster_id, variable);
        self.var_to_factors.entry(cluster_id).or_insert_with(Vec::new);
    }

    /// Add a factor to the graph and connect it to variables
    ///
    /// Returns the FactorId of the added factor.
    pub fn add_factor(&mut self, factor: Factor) -> FactorId {
        let factor_id = FactorId(self.factors.len());
        let connected_clusters = factor.connected_clusters();

        // Add factor
        self.factors.push(factor);

        // Update adjacency lists
        self.factor_to_vars
            .insert(factor_id, connected_clusters.clone());

        for cluster_id in connected_clusters {
            self.var_to_factors
                .entry(cluster_id)
                .or_insert_with(Vec::new)
                .push(factor_id);
        }

        factor_id
    }

    /// Number of variables in graph
    pub fn n_variables(&self) -> usize {
        self.variables.len()
    }

    /// Number of factors in graph
    pub fn n_factors(&self) -> usize {
        self.factors.len()
    }

    /// Get variable for a cluster
    pub fn get_variable(&self, cluster_id: ClusterId) -> Option<&Variable> {
        self.variables.get(&cluster_id)
    }

    /// Get factor by ID
    pub fn get_factor(&self, factor_id: FactorId) -> Option<&Factor> {
        self.factors.get(factor_id.0)
    }

    /// Get factors connected to a variable
    pub fn get_variable_factors(&self, cluster_id: ClusterId) -> &[FactorId] {
        self.var_to_factors
            .get(&cluster_id)
            .map(|v| v.as_slice())
            .unwrap_or(&[])
    }

    /// Get variables connected to a factor
    pub fn get_factor_variables(&self, factor_id: FactorId) -> &[ClusterId] {
        self.factor_to_vars
            .get(&factor_id)
            .map(|v| v.as_slice())
            .unwrap_or(&[])
    }

    /// Initialize all messages to uniform
    pub fn initialize_messages(&mut self) {
        // Variable → Factor messages
        for (&cluster_id, variable) in &self.variables {
            let uniform_msg = Message::uniform(&variable.possible_positions);
            let factor_ids: Vec<_> = self.get_variable_factors(cluster_id).to_vec();

            for factor_id in factor_ids {
                self.messages_var_to_factor
                    .insert((cluster_id, factor_id), uniform_msg.clone());
            }
        }

        // Factor → Variable messages
        for (factor_id, clusters) in &self.factor_to_vars {
            for &cluster_id in clusters {
                if let Some(variable) = self.variables.get(&cluster_id) {
                    let uniform_msg = Message::uniform(&variable.possible_positions);
                    self.messages_factor_to_var
                        .insert((*factor_id, cluster_id), uniform_msg);
                }
            }
        }
    }

    /// Get message from variable to factor
    pub fn get_message_var_to_factor(
        &self,
        cluster_id: ClusterId,
        factor_id: FactorId,
    ) -> Option<&Message> {
        self.messages_var_to_factor.get(&(cluster_id, factor_id))
    }

    /// Get message from factor to variable
    pub fn get_message_factor_to_var(
        &self,
        factor_id: FactorId,
        cluster_id: ClusterId,
    ) -> Option<&Message> {
        self.messages_factor_to_var.get(&(factor_id, cluster_id))
    }

    /// Set message from variable to factor
    pub fn set_message_var_to_factor(
        &mut self,
        cluster_id: ClusterId,
        factor_id: FactorId,
        message: Message,
    ) {
        self.messages_var_to_factor
            .insert((cluster_id, factor_id), message);
    }

    /// Set message from factor to variable
    pub fn set_message_factor_to_var(
        &mut self,
        factor_id: FactorId,
        cluster_id: ClusterId,
        message: Message,
    ) {
        self.messages_factor_to_var
            .insert((factor_id, cluster_id), message);
    }

    /// Compute marginal distribution for a variable
    ///
    /// Marginal = product of all incoming messages from factors
    pub fn compute_marginal(&self, cluster_id: ClusterId) -> Option<Message> {
        let variable = self.variables.get(&cluster_id)?;

        // Start with uniform
        let mut marginal = Message::uniform(&variable.possible_positions);

        // Multiply by all incoming factor messages
        for &factor_id in self.get_variable_factors(cluster_id) {
            if let Some(msg) = self.get_message_factor_to_var(factor_id, cluster_id) {
                marginal = marginal.multiply(msg);
            }
        }

        // Normalize
        marginal.normalize();

        Some(marginal)
    }

    /// Compute all marginals
    pub fn compute_all_marginals(&self) -> HashMap<ClusterId, Message> {
        let mut marginals = HashMap::new();

        for &cluster_id in self.variables.keys() {
            if let Some(marginal) = self.compute_marginal(cluster_id) {
                marginals.insert(cluster_id, marginal);
            }
        }

        marginals
    }

    /// Get the most probable assignment for each cluster
    pub fn get_map_assignment(&self) -> HashMap<ClusterId, ResidueId> {
        let marginals = self.compute_all_marginals();
        let mut assignments = HashMap::new();

        for (cluster_id, marginal) in marginals {
            if let Some((best_pos, _prob)) = marginal.argmax() {
                assignments.insert(cluster_id, best_pos);
            }
        }

        assignments
    }
}

impl Default for AssignmentFactorGraph {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_empty_graph() {
        let graph = AssignmentFactorGraph::new();
        assert_eq!(graph.n_variables(), 0);
        assert_eq!(graph.n_factors(), 0);
    }

    #[test]
    fn test_add_variable() {
        let mut graph = AssignmentFactorGraph::new();
        let cluster_id = ClusterId::new(0);
        let positions = vec![ResidueId::new(1), ResidueId::new(2)];
        let variable = Variable::new(cluster_id, positions);

        graph.add_variable(variable);
        assert_eq!(graph.n_variables(), 1);
        assert!(graph.get_variable(cluster_id).is_some());
    }

    #[test]
    fn test_add_factor() {
        let mut graph = AssignmentFactorGraph::new();
        let cluster_id = ClusterId::new(0);
        let positions = vec![ResidueId::new(1)];
        let variable = Variable::new(cluster_id, positions.clone());
        graph.add_variable(variable);

        let mut position_log_probs = HashMap::new();
        position_log_probs.insert(ResidueId::new(1), -0.5);
        let factor = Factor::TypeLikelihood {
            cluster: cluster_id,
            position_log_probs,
        };

        let factor_id = graph.add_factor(factor);
        assert_eq!(graph.n_factors(), 1);
        assert!(graph.get_factor(factor_id).is_some());
    }

    #[test]
    fn test_adjacency() {
        let mut graph = AssignmentFactorGraph::new();
        let cluster_id = ClusterId::new(0);
        let positions = vec![ResidueId::new(1)];
        let variable = Variable::new(cluster_id, positions);
        graph.add_variable(variable);

        let mut position_log_probs = HashMap::new();
        position_log_probs.insert(ResidueId::new(1), -0.5);
        let factor = Factor::TypeLikelihood {
            cluster: cluster_id,
            position_log_probs,
        };
        let factor_id = graph.add_factor(factor);

        // Check variable → factor adjacency
        let var_factors = graph.get_variable_factors(cluster_id);
        assert_eq!(var_factors.len(), 1);
        assert_eq!(var_factors[0], factor_id);

        // Check factor → variable adjacency
        let factor_vars = graph.get_factor_variables(factor_id);
        assert_eq!(factor_vars.len(), 1);
        assert_eq!(factor_vars[0], cluster_id);
    }

    #[test]
    fn test_initialize_messages() {
        let mut graph = AssignmentFactorGraph::new();
        let cluster_id = ClusterId::new(0);
        let positions = vec![ResidueId::new(1), ResidueId::new(2)];
        let variable = Variable::new(cluster_id, positions);
        graph.add_variable(variable);

        let mut position_log_probs = HashMap::new();
        position_log_probs.insert(ResidueId::new(1), -0.5);
        position_log_probs.insert(ResidueId::new(2), -1.0);
        let factor = Factor::TypeLikelihood {
            cluster: cluster_id,
            position_log_probs,
        };
        let factor_id = graph.add_factor(factor);

        graph.initialize_messages();

        // Check messages exist
        assert!(graph
            .get_message_var_to_factor(cluster_id, factor_id)
            .is_some());
        assert!(graph
            .get_message_factor_to_var(factor_id, cluster_id)
            .is_some());
    }

    #[test]
    fn test_compute_marginal() {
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
            position_log_probs: position_log_probs.clone(),
        };
        let factor_id = graph.add_factor(factor);

        // Set factor → variable message
        let msg = Message::new(position_log_probs);
        graph.set_message_factor_to_var(factor_id, cluster_id, msg);

        // Compute marginal
        let marginal = graph.compute_marginal(cluster_id).unwrap();

        // Should match the factor message (normalized)
        let (best_pos, best_prob) = marginal.argmax().unwrap();
        assert_eq!(best_pos, ResidueId::new(1));
        assert!((best_prob - 0.8).abs() < 0.1); // Approximately 0.8 after normalization
    }
}
