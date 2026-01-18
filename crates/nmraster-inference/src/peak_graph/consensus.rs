//! Consensus chemical shift computation with dilution correction

use nmraster_core::PeakId;

/// Consensus chemical shift from multiple observations
///
/// When multiple peaks observe the same atom, we compute a weighted consensus
/// that accounts for:
/// - Membership probabilities (how confident we are each peak belongs to this cluster)
/// - Observation uncertainty (experimental error)
/// - Dilution (redundant observations carry less information)
///
/// # Example
///
/// ```
/// use nmraster_inference::peak_graph::ConsensusShift;
///
/// let observations = vec![
///     (52.1, 0.9),  // (shift, membership_prob)
///     (52.3, 0.8),
///     (51.9, 0.7),
/// ];
///
/// let consensus = ConsensusShift::from_observations(&observations);
/// assert!(consensus.value > 52.0 && consensus.value < 52.2);
/// assert_eq!(consensus.n_observations, 3);
/// ```
#[derive(Debug, Clone)]
pub struct ConsensusShift {
    /// Weighted average chemical shift
    pub value: f64,

    /// Uncertainty in the consensus (standard deviation)
    pub uncertainty: f64,

    /// Number of observations that contributed
    pub n_observations: usize,

    /// Dilution factor for redundancy correction
    /// Typically 1/n_observations to downweight redundant data
    pub dilution_factor: f64,

    /// Source peaks and dimensions that contributed
    pub source_peaks: Vec<(PeakId, usize)>,
}

impl ConsensusShift {
    /// Create consensus shift from weighted observations
    ///
    /// # Arguments
    ///
    /// * `observations` - Vector of (shift_value, weight) pairs
    ///   Weights typically come from cluster membership probabilities
    ///
    /// # Returns
    ///
    /// ConsensusShift with weighted average and uncertainty
    pub fn from_observations(observations: &[(f64, f64)]) -> Self {
        if observations.is_empty() {
            return Self {
                value: 0.0,
                uncertainty: f64::INFINITY,
                n_observations: 0,
                dilution_factor: 0.0,
                source_peaks: Vec::new(),
            };
        }

        // Compute weighted average
        let total_weight: f64 = observations.iter().map(|(_, w)| w).sum();

        if total_weight == 0.0 {
            return Self {
                value: observations[0].0,
                uncertainty: f64::INFINITY,
                n_observations: observations.len(),
                dilution_factor: 1.0 / observations.len() as f64,
                source_peaks: Vec::new(),
            };
        }

        let weighted_avg: f64 = observations
            .iter()
            .map(|(shift, weight)| shift * weight)
            .sum::<f64>()
            / total_weight;

        // Compute weighted variance
        let variance: f64 = observations
            .iter()
            .map(|(shift, weight)| weight * (shift - weighted_avg).powi(2))
            .sum::<f64>()
            / total_weight;

        // Dilution factor: redundant observations get downweighted
        // Use effective number of observations (accounting for weights)
        let effective_n = if observations.len() > 1 {
            // Kish's effective sample size
            total_weight.powi(2)
                / observations.iter().map(|(_, w)| w.powi(2)).sum::<f64>()
        } else {
            1.0
        };

        let dilution_factor = 1.0 / effective_n;

        Self {
            value: weighted_avg,
            uncertainty: variance.sqrt(),
            n_observations: observations.len(),
            dilution_factor,
            source_peaks: Vec::new(),
        }
    }

    /// Create from observations with source peak information
    pub fn from_observations_with_sources(
        observations: &[(f64, f64)],
        sources: Vec<(PeakId, usize)>,
    ) -> Self {
        let mut consensus = Self::from_observations(observations);
        consensus.source_peaks = sources;
        consensus
    }

    /// Get the effective weight of this observation for typing
    ///
    /// Accounts for dilution - redundant observations count less
    pub fn effective_weight(&self) -> f64 {
        self.dilution_factor
    }

    /// Check if this is a well-determined consensus
    ///
    /// Returns true if multiple observations agree well
    pub fn is_well_determined(&self) -> bool {
        self.n_observations > 1 && self.uncertainty < 0.5 // 0.5 ppm threshold
    }

    /// Get confidence score [0, 1] based on uncertainty and agreement
    pub fn confidence(&self) -> f64 {
        if self.n_observations == 0 {
            return 0.0;
        }

        // High confidence = low uncertainty + multiple observations
        let uncertainty_score = (-self.uncertainty).exp(); // Exponential decay with uncertainty
        let redundancy_score = (self.n_observations as f64).sqrt() / 3.0; // Sqrt to avoid over-weighting

        (uncertainty_score * redundancy_score).min(1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_single_observation() {
        let obs = vec![(52.1, 1.0)];
        let consensus = ConsensusShift::from_observations(&obs);

        assert_eq!(consensus.value, 52.1);
        assert_eq!(consensus.n_observations, 1);
        assert_eq!(consensus.dilution_factor, 1.0);
    }

    #[test]
    fn test_multiple_observations_equal_weight() {
        let obs = vec![(52.0, 1.0), (52.2, 1.0), (51.8, 1.0)];
        let consensus = ConsensusShift::from_observations(&obs);

        // Average should be 52.0
        assert!((consensus.value - 52.0).abs() < 1e-10);
        assert_eq!(consensus.n_observations, 3);

        // Dilution should reduce weight for redundancy
        assert!(consensus.dilution_factor < 0.5);
        assert!(consensus.dilution_factor > 0.0);
    }

    #[test]
    fn test_multiple_observations_different_weights() {
        let obs = vec![
            (52.0, 0.9), // High confidence
            (52.4, 0.5), // Medium confidence
            (51.8, 0.2), // Low confidence
        ];
        let consensus = ConsensusShift::from_observations(&obs);

        // Should be weighted toward 52.0 (highest weight)
        // Actual value: (52.0*0.9 + 52.4*0.5 + 51.8*0.2) / 1.6 = 52.1
        assert!(consensus.value > 52.05 && consensus.value < 52.15);
        assert_eq!(consensus.n_observations, 3);
    }

    #[test]
    fn test_uncertainty_computation() {
        // Tight agreement
        let tight = vec![(52.0, 1.0), (52.1, 1.0), (52.0, 1.0)];
        let consensus_tight = ConsensusShift::from_observations(&tight);

        // Loose agreement
        let loose = vec![(52.0, 1.0), (53.0, 1.0), (51.0, 1.0)];
        let consensus_loose = ConsensusShift::from_observations(&loose);

        assert!(consensus_tight.uncertainty < consensus_loose.uncertainty);
    }

    #[test]
    fn test_well_determined() {
        let good = vec![(52.0, 1.0), (52.1, 1.0), (52.0, 1.0)];
        let consensus_good = ConsensusShift::from_observations(&good);
        assert!(consensus_good.is_well_determined());

        let bad = vec![(52.0, 1.0), (54.0, 1.0)];
        let consensus_bad = ConsensusShift::from_observations(&bad);
        assert!(!consensus_bad.is_well_determined());

        let single = vec![(52.0, 1.0)];
        let consensus_single = ConsensusShift::from_observations(&single);
        assert!(!consensus_single.is_well_determined()); // Only one observation
    }

    #[test]
    fn test_confidence_score() {
        // Perfect consensus
        let perfect = vec![(52.0, 1.0), (52.0, 1.0), (52.0, 1.0)];
        let consensus_perfect = ConsensusShift::from_observations(&perfect);
        assert!(consensus_perfect.confidence() > 0.5);

        // Poor consensus
        let poor = vec![(52.0, 1.0), (55.0, 1.0)];
        let consensus_poor = ConsensusShift::from_observations(&poor);
        assert!(consensus_poor.confidence() < 0.5);
    }

    #[test]
    fn test_empty_observations() {
        let empty: Vec<(f64, f64)> = vec![];
        let consensus = ConsensusShift::from_observations(&empty);

        assert_eq!(consensus.n_observations, 0);
        assert_eq!(consensus.confidence(), 0.0);
    }
}
