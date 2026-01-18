//! Message passing for belief propagation

use nmraster_core::ResidueId;
use std::collections::HashMap;

/// Message representing a probability distribution over residue assignments
///
/// Messages are passed between variables and factors during belief propagation.
/// Each message encodes beliefs about which residue positions a cluster should
/// be assigned to.
///
/// # Log-Space Representation
///
/// Messages use log probabilities for numerical stability. This prevents underflow
/// when multiplying many small probabilities together.
///
/// # Example
///
/// ```
/// use nmraster_inference::factor_graph::Message;
/// use nmraster_core::ResidueId;
/// use std::collections::HashMap;
///
/// // Create a message with uniform distribution over 3 positions
/// let mut log_probs = HashMap::new();
/// log_probs.insert(ResidueId::new(1), (1.0/3.0_f64).ln());
/// log_probs.insert(ResidueId::new(2), (1.0/3.0_f64).ln());
/// log_probs.insert(ResidueId::new(3), (1.0/3.0_f64).ln());
///
/// let message = Message::new(log_probs);
/// assert_eq!(message.size(), 3);
/// ```
#[derive(Debug, Clone)]
pub struct Message {
    /// Log probabilities for each residue position
    ///
    /// Key: ResidueId - position in sequence
    /// Value: log(P(assignment = position))
    pub log_probs: HashMap<ResidueId, f64>,
}

impl Message {
    /// Create a new message with given log probabilities
    pub fn new(log_probs: HashMap<ResidueId, f64>) -> Self {
        Self { log_probs }
    }

    /// Create a uniform message over given positions
    ///
    /// All positions have equal probability: 1 / n_positions
    pub fn uniform(positions: &[ResidueId]) -> Self {
        let n = positions.len() as f64;
        let log_prob = (1.0 / n).ln();

        let log_probs = positions
            .iter()
            .map(|&pos| (pos, log_prob))
            .collect();

        Self { log_probs }
    }

    /// Create an empty message (no beliefs)
    pub fn empty() -> Self {
        Self {
            log_probs: HashMap::new(),
        }
    }

    /// Number of positions in this message
    pub fn size(&self) -> usize {
        self.log_probs.len()
    }

    /// Check if message is empty
    pub fn is_empty(&self) -> bool {
        self.log_probs.is_empty()
    }

    /// Get log probability for a position
    pub fn log_prob(&self, position: ResidueId) -> Option<f64> {
        self.log_probs.get(&position).copied()
    }

    /// Get probability (not log) for a position
    pub fn prob(&self, position: ResidueId) -> Option<f64> {
        self.log_prob(position).map(|lp| lp.exp())
    }

    /// Normalize message so probabilities sum to 1
    ///
    /// Uses log-sum-exp trick for numerical stability:
    /// log(sum(exp(x_i))) = max(x) + log(sum(exp(x_i - max(x))))
    pub fn normalize(&mut self) {
        if self.log_probs.is_empty() {
            return;
        }

        // Find max log prob for numerical stability
        let max_log_prob = self
            .log_probs
            .values()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max);

        // Compute log(sum(exp(log_probs)))
        let log_sum: f64 = self
            .log_probs
            .values()
            .map(|&lp| (lp - max_log_prob).exp())
            .sum::<f64>()
            .ln()
            + max_log_prob;

        // Subtract log_sum from all log probabilities
        for lp in self.log_probs.values_mut() {
            *lp -= log_sum;
        }
    }

    /// Multiply two messages element-wise (in log space, this is addition)
    ///
    /// Only positions present in both messages are included in result.
    pub fn multiply(&self, other: &Message) -> Message {
        let mut result_log_probs = HashMap::new();

        for (&pos, &lp1) in &self.log_probs {
            if let Some(&lp2) = other.log_probs.get(&pos) {
                result_log_probs.insert(pos, lp1 + lp2);
            }
        }

        Message::new(result_log_probs)
    }

    /// Divide by another message element-wise (in log space, this is subtraction)
    ///
    /// Used to compute cavity messages in belief propagation.
    /// Only positions present in self are included in result.
    pub fn divide(&self, other: &Message) -> Message {
        let mut result_log_probs = HashMap::new();

        for (&pos, &lp1) in &self.log_probs {
            let lp2 = other.log_probs.get(&pos).copied().unwrap_or(0.0);
            result_log_probs.insert(pos, lp1 - lp2);
        }

        Message::new(result_log_probs)
    }

    /// Get the position with maximum probability
    pub fn argmax(&self) -> Option<(ResidueId, f64)> {
        self.log_probs
            .iter()
            .filter(|(_, &lp)| lp.is_finite())
            .max_by(|a, b| a.1.partial_cmp(b.1).unwrap_or(std::cmp::Ordering::Equal))
            .map(|(&pos, &lp)| (pos, lp.exp()))
    }

    /// Get all positions sorted by probability (descending)
    pub fn sorted_positions(&self) -> Vec<(ResidueId, f64)> {
        let mut positions: Vec<_> = self
            .log_probs
            .iter()
            .filter(|(_, &lp)| lp.is_finite())
            .map(|(&pos, &lp)| (pos, lp.exp()))
            .collect();

        positions.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
        positions
    }

    /// Compute entropy of the distribution (in nats)
    ///
    /// H = -sum(p * log(p))
    /// High entropy = uncertain, Low entropy = confident
    pub fn entropy(&self) -> f64 {
        let mut entropy = 0.0;

        for &log_prob in self.log_probs.values() {
            let prob = log_prob.exp();
            if prob > 0.0 {
                entropy -= prob * log_prob;
            }
        }

        entropy
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_message_creation() {
        let mut log_probs = HashMap::new();
        log_probs.insert(ResidueId::new(1), -0.5);
        log_probs.insert(ResidueId::new(2), -1.0);

        let msg = Message::new(log_probs);
        assert_eq!(msg.size(), 2);
        assert_eq!(msg.log_prob(ResidueId::new(1)), Some(-0.5));
        assert_eq!(msg.log_prob(ResidueId::new(2)), Some(-1.0));
        assert_eq!(msg.log_prob(ResidueId::new(3)), None);
    }

    #[test]
    fn test_uniform_message() {
        let positions = vec![ResidueId::new(1), ResidueId::new(2), ResidueId::new(3)];
        let msg = Message::uniform(&positions);

        assert_eq!(msg.size(), 3);

        // All probabilities should be 1/3
        for pos in &positions {
            let prob = msg.prob(*pos).unwrap();
            assert!((prob - 1.0 / 3.0).abs() < 1e-10);
        }
    }

    #[test]
    fn test_empty_message() {
        let msg = Message::empty();
        assert!(msg.is_empty());
        assert_eq!(msg.size(), 0);
    }

    #[test]
    fn test_normalization() {
        let mut log_probs = HashMap::new();
        log_probs.insert(ResidueId::new(1), 1.0);
        log_probs.insert(ResidueId::new(2), 2.0);
        log_probs.insert(ResidueId::new(3), 3.0);

        let mut msg = Message::new(log_probs);
        msg.normalize();

        // Sum of probabilities should be 1.0
        let prob_sum: f64 = msg.log_probs.values().map(|&lp| lp.exp()).sum();
        assert!((prob_sum - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_multiply() {
        let mut log_probs1 = HashMap::new();
        log_probs1.insert(ResidueId::new(1), 0.5_f64.ln());
        log_probs1.insert(ResidueId::new(2), 0.5_f64.ln());

        let mut log_probs2 = HashMap::new();
        log_probs2.insert(ResidueId::new(1), 0.8_f64.ln());
        log_probs2.insert(ResidueId::new(2), 0.2_f64.ln());

        let msg1 = Message::new(log_probs1);
        let msg2 = Message::new(log_probs2);

        let result = msg1.multiply(&msg2);
        assert_eq!(result.size(), 2);

        // Check that log probabilities were added
        let lp1 = result.log_prob(ResidueId::new(1)).unwrap();
        let lp2 = result.log_prob(ResidueId::new(2)).unwrap();

        assert!((lp1 - (0.5_f64.ln() + 0.8_f64.ln())).abs() < 1e-10);
        assert!((lp2 - (0.5_f64.ln() + 0.2_f64.ln())).abs() < 1e-10);
    }

    #[test]
    fn test_divide() {
        let mut log_probs1 = HashMap::new();
        log_probs1.insert(ResidueId::new(1), 1.0);
        log_probs1.insert(ResidueId::new(2), 2.0);

        let mut log_probs2 = HashMap::new();
        log_probs2.insert(ResidueId::new(1), 0.5);
        log_probs2.insert(ResidueId::new(2), 0.5);

        let msg1 = Message::new(log_probs1);
        let msg2 = Message::new(log_probs2);

        let result = msg1.divide(&msg2);
        assert_eq!(result.size(), 2);

        // Check that log probabilities were subtracted
        assert_eq!(result.log_prob(ResidueId::new(1)), Some(1.0 - 0.5));
        assert_eq!(result.log_prob(ResidueId::new(2)), Some(2.0 - 0.5));
    }

    #[test]
    fn test_argmax() {
        let mut log_probs = HashMap::new();
        log_probs.insert(ResidueId::new(1), 0.1_f64.ln());
        log_probs.insert(ResidueId::new(2), 0.7_f64.ln());
        log_probs.insert(ResidueId::new(3), 0.2_f64.ln());

        let msg = Message::new(log_probs);
        let (max_pos, max_prob) = msg.argmax().unwrap();

        assert_eq!(max_pos, ResidueId::new(2));
        assert!((max_prob - 0.7).abs() < 1e-10);
    }

    #[test]
    fn test_sorted_positions() {
        let mut log_probs = HashMap::new();
        log_probs.insert(ResidueId::new(1), 0.1_f64.ln());
        log_probs.insert(ResidueId::new(2), 0.7_f64.ln());
        log_probs.insert(ResidueId::new(3), 0.2_f64.ln());

        let msg = Message::new(log_probs);
        let sorted = msg.sorted_positions();

        assert_eq!(sorted.len(), 3);
        assert_eq!(sorted[0].0, ResidueId::new(2)); // 0.7
        assert_eq!(sorted[1].0, ResidueId::new(3)); // 0.2
        assert_eq!(sorted[2].0, ResidueId::new(1)); // 0.1
    }

    #[test]
    fn test_entropy() {
        // Uniform distribution should have high entropy
        let uniform = Message::uniform(&[
            ResidueId::new(1),
            ResidueId::new(2),
            ResidueId::new(3),
        ]);
        let uniform_entropy = uniform.entropy();

        // Peaked distribution should have low entropy
        let mut peaked_log_probs = HashMap::new();
        peaked_log_probs.insert(ResidueId::new(1), 0.9_f64.ln());
        peaked_log_probs.insert(ResidueId::new(2), 0.05_f64.ln());
        peaked_log_probs.insert(ResidueId::new(3), 0.05_f64.ln());
        let peaked = Message::new(peaked_log_probs);
        let peaked_entropy = peaked.entropy();

        assert!(uniform_entropy > peaked_entropy);
    }
}
