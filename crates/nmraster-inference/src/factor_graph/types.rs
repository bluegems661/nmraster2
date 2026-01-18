//! Factor graph node types

use nmraster_core::{AminoAcid, ResidueId};
use std::collections::HashMap;

use crate::peak_graph::types::ClusterId;

/// Unique identifier for a factor node
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct FactorId(pub usize);

/// Variable node representing a cluster-to-residue assignment
///
/// In our factor graph, each variable represents the question:
/// "Which residue in the sequence does this cluster correspond to?"
///
/// Variables have a domain of possible residue positions they could be assigned to.
#[derive(Debug, Clone)]
pub struct Variable {
    /// The cluster this variable represents
    pub cluster_id: ClusterId,

    /// Possible residue positions this cluster could be assigned to
    ///
    /// This domain may be restricted based on:
    /// - Amino acid typing (cluster type probabilities)
    /// - Sequential connectivity (must be adjacent to linked clusters)
    /// - User constraints (e.g., known assignments)
    pub possible_positions: Vec<ResidueId>,
}

impl Variable {
    /// Create a new variable for a cluster
    pub fn new(cluster_id: ClusterId, possible_positions: Vec<ResidueId>) -> Self {
        Self {
            cluster_id,
            possible_positions,
        }
    }

    /// Number of possible assignments
    pub fn domain_size(&self) -> usize {
        self.possible_positions.len()
    }

    /// Check if a residue is in this variable's domain
    pub fn can_assign_to(&self, residue_id: ResidueId) -> bool {
        self.possible_positions.contains(&residue_id)
    }
}

/// Factor node representing a probabilistic constraint
///
/// Factors connect variables and define the joint probability distribution
/// over assignments. Each factor type encodes different sources of information
/// in the assignment problem.
#[derive(Debug, Clone)]
pub enum Factor {
    /// Type likelihood from KDE-based spin system typing
    ///
    /// P(amino_acid | chemical_shifts) for each possible residue position.
    /// This factor enforces that the cluster's inferred chemical shifts
    /// should be consistent with the amino acid type at the assigned position.
    ///
    /// # Example
    ///
    /// If cluster has CA=52.1, CB=32.3, type probabilities might be:
    /// - ALA: 0.8 (high - matches typical ALA shifts)
    /// - GLY: 0.05 (low - GLY has no CB)
    /// - VAL: 0.1 (medium - CB slightly off for VAL)
    ///
    /// Then for sequence position 15 (ALA), log_prob would be log(0.8)
    TypeLikelihood {
        /// Cluster being typed
        cluster: ClusterId,

        /// Log P(amino_acid | shifts) for each position
        ///
        /// Only contains entries for positions in the cluster's variable domain.
        /// Uses log probabilities for numerical stability.
        position_log_probs: HashMap<ResidueId, f64>,
    },

    /// Sequential connectivity between adjacent clusters
    ///
    /// Encodes the constraint that if cluster A represents residue i and
    /// cluster B represents residue i+1, then the link score between A→B
    /// should be high (i.e., A's inter shifts should match B's intra shifts).
    ///
    /// This is a pairwise factor connecting two cluster assignment variables.
    SequentialConnectivity {
        /// Predecessor cluster (position i)
        predecessor: ClusterId,

        /// Successor cluster (position i+1)
        successor: ClusterId,

        /// Link score from peak graph
        ///
        /// High score = strong evidence for sequential relationship.
        /// Computed from shift matching between inter and intra shifts.
        link_score: f64,
    },

    /// Position uniqueness constraint
    ///
    /// Each residue position can be assigned to at most one cluster.
    /// This is a higher-order factor that connects all clusters that
    /// could potentially be assigned to the same position.
    ///
    /// Penalizes configurations where multiple clusters claim the same residue.
    PositionUniqueness {
        /// The residue position being competed for
        position: ResidueId,

        /// Clusters that could all assign to this position
        competing_clusters: Vec<ClusterId>,
    },

    /// Amino acid type count constraint
    ///
    /// The number of clusters assigned to positions with a particular amino acid
    /// should match the count of that amino acid in the sequence.
    ///
    /// For example, if sequence has 5 ALA residues, approximately 5 clusters
    /// with high ALA typing probability should be assigned to ALA positions.
    TypeCount {
        /// Amino acid type
        amino_acid: AminoAcid,

        /// Expected count in sequence
        expected_count: usize,

        /// Clusters with significant probability of being this type
        candidate_clusters: Vec<ClusterId>,
    },
}

impl Factor {
    /// Get the cluster IDs connected to this factor
    pub fn connected_clusters(&self) -> Vec<ClusterId> {
        match self {
            Factor::TypeLikelihood { cluster, .. } => vec![*cluster],
            Factor::SequentialConnectivity {
                predecessor,
                successor,
                ..
            } => vec![*predecessor, *successor],
            Factor::PositionUniqueness {
                competing_clusters, ..
            } => competing_clusters.clone(),
            Factor::TypeCount {
                candidate_clusters, ..
            } => candidate_clusters.clone(),
        }
    }

    /// Check if this factor connects a specific cluster
    pub fn connects_cluster(&self, cluster_id: ClusterId) -> bool {
        self.connected_clusters().contains(&cluster_id)
    }

    /// Get a human-readable description of this factor
    pub fn description(&self) -> String {
        match self {
            Factor::TypeLikelihood { cluster, .. } => {
                format!("TypeLikelihood(cluster={})", cluster.0)
            }
            Factor::SequentialConnectivity {
                predecessor,
                successor,
                link_score,
            } => {
                format!(
                    "SeqConnectivity({} -> {}, score={:.3})",
                    predecessor.0, successor.0, link_score
                )
            }
            Factor::PositionUniqueness {
                position,
                competing_clusters,
            } => {
                format!(
                    "Uniqueness(pos={}, {} clusters)",
                    position.0,
                    competing_clusters.len()
                )
            }
            Factor::TypeCount {
                amino_acid,
                expected_count,
                candidate_clusters,
            } => {
                format!(
                    "TypeCount({:?}, expect={}, {} candidates)",
                    amino_acid,
                    expected_count,
                    candidate_clusters.len()
                )
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_variable_creation() {
        let cluster_id = ClusterId::new(0);
        let positions = vec![ResidueId::new(1), ResidueId::new(2), ResidueId::new(3)];
        let var = Variable::new(cluster_id, positions.clone());

        assert_eq!(var.cluster_id, cluster_id);
        assert_eq!(var.domain_size(), 3);
        assert!(var.can_assign_to(ResidueId::new(1)));
        assert!(var.can_assign_to(ResidueId::new(2)));
        assert!(var.can_assign_to(ResidueId::new(3)));
        assert!(!var.can_assign_to(ResidueId::new(4)));
    }

    #[test]
    fn test_variable_empty_domain() {
        let cluster_id = ClusterId::new(0);
        let var = Variable::new(cluster_id, vec![]);
        assert_eq!(var.domain_size(), 0);
    }

    #[test]
    fn test_type_likelihood_factor() {
        let cluster = ClusterId::new(0);
        let mut position_log_probs = HashMap::new();
        position_log_probs.insert(ResidueId::new(1), -0.5);
        position_log_probs.insert(ResidueId::new(2), -2.0);

        let factor = Factor::TypeLikelihood {
            cluster,
            position_log_probs,
        };

        assert_eq!(factor.connected_clusters(), vec![cluster]);
        assert!(factor.connects_cluster(cluster));
        assert!(!factor.connects_cluster(ClusterId::new(1)));
        assert!(factor.description().contains("TypeLikelihood"));
    }

    #[test]
    fn test_sequential_connectivity_factor() {
        let pred = ClusterId::new(0);
        let succ = ClusterId::new(1);
        let factor = Factor::SequentialConnectivity {
            predecessor: pred,
            successor: succ,
            link_score: 0.95,
        };

        let connected = factor.connected_clusters();
        assert_eq!(connected.len(), 2);
        assert!(connected.contains(&pred));
        assert!(connected.contains(&succ));
        assert!(factor.description().contains("SeqConnectivity"));
        assert!(factor.description().contains("0.950"));
    }

    #[test]
    fn test_position_uniqueness_factor() {
        let position = ResidueId::new(5);
        let clusters = vec![ClusterId::new(0), ClusterId::new(1), ClusterId::new(2)];
        let factor = Factor::PositionUniqueness {
            position,
            competing_clusters: clusters.clone(),
        };

        assert_eq!(factor.connected_clusters(), clusters);
        assert!(factor.description().contains("Uniqueness"));
        assert!(factor.description().contains("3 clusters"));
    }

    #[test]
    fn test_type_count_factor() {
        let aa = AminoAcid::Ala;
        let clusters = vec![ClusterId::new(0), ClusterId::new(1)];
        let factor = Factor::TypeCount {
            amino_acid: aa,
            expected_count: 5,
            candidate_clusters: clusters.clone(),
        };

        assert_eq!(factor.connected_clusters(), clusters);
        assert!(factor.description().contains("TypeCount"));
        assert!(factor.description().contains("expect=5"));
    }
}
