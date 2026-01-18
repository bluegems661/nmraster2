//! Convergence checking for belief propagation

use std::collections::{HashMap, VecDeque};

use crate::factor_graph::message::Message;
use crate::factor_graph::types::FactorId;
use crate::peak_graph::types::ClusterId;

/// Convergence checker with history tracking
#[derive(Debug, Clone)]
pub struct ConvergenceChecker {
    /// Convergence threshold (max message change)
    threshold: f64,

    /// History of max changes over last N iterations
    history: VecDeque<f64>,

    /// Number of iterations to check for stability
    window_size: usize,
}

impl ConvergenceChecker {
    /// Create a new convergence checker
    pub fn new(threshold: f64) -> Self {
        Self {
            threshold,
            history: VecDeque::new(),
            window_size: 3,
        }
    }

    /// Check if BP has converged based on message change history
    pub fn check_converged(&mut self, max_change: f64) -> bool {
        self.history.push_back(max_change);
        if self.history.len() > self.window_size {
            self.history.pop_front();
        }

        // Converged if last N iterations all below threshold
        self.history.len() >= self.window_size
            && self.history.iter().all(|&change| change < self.threshold)
    }

    /// Reset history
    pub fn reset(&mut self) {
        self.history.clear();
    }

    /// Get average change over window
    pub fn average_change(&self) -> f64 {
        if self.history.is_empty() {
            return 0.0;
        }
        self.history.iter().sum::<f64>() / self.history.len() as f64
    }
}

/// Compute maximum message change between old and new message sets
pub fn compute_max_message_change(
    old_messages: &HashMap<(ClusterId, FactorId), Message>,
    new_messages: &HashMap<(ClusterId, FactorId), Message>,
) -> f64 {
    let mut max_change: f64 = 0.0;

    for (key, new_msg) in new_messages {
        if let Some(old_msg) = old_messages.get(key) {
            let change = compute_message_distance(old_msg, new_msg);
            max_change = max_change.max(change);
        }
    }

    max_change
}

/// Compute L1 distance between two messages in probability space
fn compute_message_distance(m1: &Message, m2: &Message) -> f64 {
    let mut sum = 0.0;

    // Get all positions from both messages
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

#[cfg(test)]
mod tests {
    use super::*;
    use nmraster_core::ResidueId;

    #[test]
    fn test_convergence_checker_creation() {
        let checker = ConvergenceChecker::new(1e-6);
        assert_eq!(checker.threshold, 1e-6);
        assert_eq!(checker.window_size, 3);
    }

    #[test]
    fn test_convergence_detection() {
        let mut checker = ConvergenceChecker::new(1e-3);

        // First few iterations - not converged
        assert!(!checker.check_converged(0.1));
        assert!(!checker.check_converged(0.05));

        // Below threshold but need window_size iterations
        assert!(!checker.check_converged(1e-4));

        // Now we have 3 values below threshold (need to add 2 more)
        assert!(!checker.check_converged(1e-5));  // history = [0.05, 1e-4, 1e-5], 0.05 > threshold

        // Now converged (3 consecutive iterations below threshold)
        assert!(checker.check_converged(1e-6));  // history = [1e-4, 1e-5, 1e-6], all < threshold
        assert!(checker.check_converged(1e-7));  // history = [1e-5, 1e-6, 1e-7], all < threshold (stays converged)
    }

    #[test]
    fn test_convergence_resets() {
        let mut checker = ConvergenceChecker::new(1e-3);

        checker.check_converged(1e-4);
        checker.check_converged(1e-5);
        checker.check_converged(1e-6);

        checker.reset();
        assert!(!checker.check_converged(1e-7));  // Need 3 iterations again
    }

    #[test]
    fn test_message_distance() {
        let mut log_probs1 = HashMap::new();
        log_probs1.insert(ResidueId::new(1), 0.5_f64.ln());
        log_probs1.insert(ResidueId::new(2), 0.5_f64.ln());

        let mut log_probs2 = HashMap::new();
        log_probs2.insert(ResidueId::new(1), 0.7_f64.ln());
        log_probs2.insert(ResidueId::new(2), 0.3_f64.ln());

        let m1 = Message::new(log_probs1);
        let m2 = Message::new(log_probs2);

        let distance = compute_message_distance(&m1, &m2);

        // L1 distance: |0.5 - 0.7| + |0.5 - 0.3| = 0.2 + 0.2 = 0.4
        assert!((distance - 0.4).abs() < 1e-10);
    }

    #[test]
    fn test_max_message_change() {
        let mut old_messages = HashMap::new();
        let mut new_messages = HashMap::new();

        let cluster = ClusterId::new(0);
        let factor = FactorId(0);

        let mut log_probs_old = HashMap::new();
        log_probs_old.insert(ResidueId::new(1), 0.5_f64.ln());
        let msg_old = Message::new(log_probs_old);

        let mut log_probs_new = HashMap::new();
        log_probs_new.insert(ResidueId::new(1), 0.9_f64.ln());
        let msg_new = Message::new(log_probs_new);

        old_messages.insert((cluster, factor), msg_old);
        new_messages.insert((cluster, factor), msg_new);

        let max_change = compute_max_message_change(&old_messages, &new_messages);

        // Change: |0.5 - 0.9| = 0.4
        assert!((max_change - 0.4).abs() < 1e-10);
    }

    #[test]
    fn test_average_change() {
        let mut checker = ConvergenceChecker::new(1e-3);

        checker.check_converged(0.1);
        checker.check_converged(0.2);
        checker.check_converged(0.3);

        let avg = checker.average_change();
        assert!((avg - 0.2).abs() < 1e-10);
    }
}
