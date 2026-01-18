# Phase 3.3: Belief Propagation Engine - Implementation Plan

**Date**: 2026-01-16
**Status**: Planning
**Previous Milestones**: 3.1 Peak Graph ✅, 3.2 Factor Graph ✅

---

## Overview

Implement the **sum-product belief propagation algorithm** to iteratively refine cluster-to-residue assignments. This will enable probabilistic inference over the factor graph constructed in Phase 3.2.

## Goals

1. **Variable → Factor Messages**: Compute cavity distributions
2. **Factor → Variable Messages**: Propagate constraints
3. **Convergence Detection**: Detect when beliefs stabilize
4. **Marginal Computation**: Extract final assignment probabilities
5. **Numerical Stability**: Handle edge cases and numerical issues

## Architecture

### Module Structure

```
crates/nmraster-inference/src/bp/
├── mod.rs              # Public API and documentation
├── engine.rs           # Main BeliefPropagation engine
├── variable_to_factor.rs  # Variable → Factor message computation
├── factor_to_variable.rs  # Factor → Variable message computation
└── convergence.rs      # Convergence checking and diagnostics
```

### Core Algorithm: Sum-Product BP

**Iterative message passing** until convergence:

1. **Variable → Factor**: For each cluster variable, send belief to connected factors
   ```
   μ_v→f(assignment) = ∏_{f' ≠ f} μ_{f'→v}(assignment)
   ```
   (Product of all incoming factor messages except the target)

2. **Factor → Variable**: For each factor, send constraint to connected variables
   ```
   μ_f→v(assignment) = ∑_{other_vars} ψ_f(...) × ∏_{v' ≠ v} μ_{v'→f}(...)
   ```
   (Sum over all other variables' configurations, weighted by factor and messages)

3. **Marginal Computation**: Multiply all incoming factor messages
   ```
   p(v = assignment) ∝ ∏_f μ_{f→v}(assignment)
   ```

4. **Convergence**: Check max message change < ε (e.g., 1e-6)

## Implementation Plan

### Step 1: Core Engine Structure

**File**: `src/bp/mod.rs`, `src/bp/engine.rs`

```rust
pub struct BeliefPropagationEngine {
    /// The factor graph being operated on
    graph: AssignmentFactorGraph,

    /// Maximum iterations before giving up
    max_iterations: usize,

    /// Convergence threshold (max message change)
    convergence_threshold: f64,

    /// Message damping factor (0.0 = no damping, 1.0 = full damping)
    damping: f64,
}

impl BeliefPropagationEngine {
    pub fn new(graph: AssignmentFactorGraph) -> Self;

    pub fn run(&mut self) -> Result<BPResult, String>;

    pub fn run_iteration(&mut self) -> f64;  // Returns max message change

    pub fn compute_marginals(&self) -> HashMap<ClusterId, Message>;

    pub fn has_converged(&self, max_change: f64) -> bool;
}
```

**Key decisions**:
- Default max_iterations: 100
- Default convergence_threshold: 1e-6
- Default damping: 0.5 (helps with oscillation)

### Step 2: Variable → Factor Messages

**File**: `src/bp/variable_to_factor.rs`

For each cluster variable, compute message to each connected factor:

```rust
pub fn compute_var_to_factor_message(
    graph: &AssignmentFactorGraph,
    cluster_id: ClusterId,
    target_factor_id: FactorId,
) -> Message {
    let variable = graph.get_variable(cluster_id).unwrap();
    let mut message = Message::uniform(&variable.possible_positions);

    // Multiply all incoming factor messages EXCEPT the target
    for &factor_id in graph.get_variable_factors(cluster_id) {
        if factor_id != target_factor_id {
            if let Some(incoming) = graph.get_message_factor_to_var(factor_id, cluster_id) {
                message = message.multiply(incoming);
            }
        }
    }

    message.normalize();
    message
}
```

**Cavity distribution**: Product of all messages except the one we're computing.

### Step 3: Factor → Variable Messages

**File**: `src/bp/factor_to_variable.rs`

This is the most complex part. Different factor types have different message computations:

#### TypeLikelihood Factor

**Simple**: Just return the position log probabilities.

```rust
Factor::TypeLikelihood { cluster, position_log_probs } => {
    if target_cluster == cluster {
        Message::new(position_log_probs.clone())
    } else {
        Message::empty()  // Not connected to this variable
    }
}
```

#### SequentialConnectivity Factor

**Pairwise constraint**: If cluster_i → cluster_j link exists, and we want message to cluster_i:

```rust
Factor::SequentialConnectivity { predecessor, successor, link_score } => {
    if target_cluster == predecessor {
        // Message to predecessor:
        // For each position_i, marginalize over all compatible position_j
        let msg_j = graph.get_message_var_to_factor(successor, factor_id)?;

        let mut result_log_probs = HashMap::new();
        for &pos_i in &var_i.possible_positions {
            let mut log_sum = f64::NEG_INFINITY;

            for &pos_j in &var_j.possible_positions {
                if pos_j.0 == pos_i.0 + 1 {  // Sequential constraint
                    let link_log_prob = link_score.ln();
                    let msg_j_log_prob = msg_j.log_prob(pos_j).unwrap_or(f64::NEG_INFINITY);

                    // Log-sum-exp accumulation
                    let exp_term = link_log_prob + msg_j_log_prob;
                    log_sum = log_sum_exp_pair(log_sum, exp_term);
                }
            }

            result_log_probs.insert(pos_i, log_sum);
        }

        Message::new(result_log_probs)
    }
    // Similar for successor...
}
```

#### PositionUniqueness Factor

**Hard constraint**: At most one cluster can assign to each position.

For N clusters competing for position P:
- If all other clusters have low probability for P → this cluster can have high probability
- If another cluster has high probability for P → this cluster should have low probability

```rust
Factor::PositionUniqueness { position, competing_clusters } => {
    // Message to target cluster about this position
    let mut other_probs_at_position = Vec::new();

    for &other_cluster in competing_clusters {
        if other_cluster != target_cluster {
            let msg = graph.get_message_var_to_factor(other_cluster, factor_id)?;
            other_probs_at_position.push(msg.prob(position).unwrap_or(0.0));
        }
    }

    // Penalty if others are confident
    let total_other_prob: f64 = other_probs_at_position.iter().sum();
    let penalty = (1.0 - total_other_prob).max(0.01);  // Don't go to zero

    let mut result_log_probs = HashMap::new();
    for &pos in &variable.possible_positions {
        if pos == position {
            result_log_probs.insert(pos, penalty.ln());
        } else {
            result_log_probs.insert(pos, 0.0);  // No constraint on other positions
        }
    }

    Message::new(result_log_probs)
}
```

#### TypeCount Factor

**Soft constraint**: Prefer assignments that match expected amino acid counts.

```rust
Factor::TypeCount { amino_acid, expected_count, candidate_clusters } => {
    // Estimate current count: sum of probabilities for this amino acid
    let mut current_count_estimate = 0.0;
    for &cluster in candidate_clusters {
        if cluster != target_cluster {
            let msg = graph.get_message_var_to_factor(cluster, factor_id)?;
            // Sum probabilities of positions with this amino acid
            for (pos, prob) in msg.sorted_positions() {
                if sequence[pos] == amino_acid {
                    current_count_estimate += prob;
                }
            }
        }
    }

    // Bonus if we're under expected count, penalty if over
    let bonus = if current_count_estimate < expected_count as f64 {
        1.2
    } else {
        0.8
    };

    // Apply bonus to positions with this amino acid
    let mut result_log_probs = HashMap::new();
    for &pos in &variable.possible_positions {
        let multiplier = if sequence[pos] == amino_acid { bonus } else { 1.0 };
        result_log_probs.insert(pos, multiplier.ln());
    }

    Message::new(result_log_probs)
}
```

### Step 4: Convergence Checking

**File**: `src/bp/convergence.rs`

```rust
pub struct ConvergenceChecker {
    threshold: f64,
    history: VecDeque<f64>,  // Last N max changes
    window_size: usize,
}

impl ConvergenceChecker {
    pub fn check_converged(&mut self, max_change: f64) -> bool {
        self.history.push_back(max_change);
        if self.history.len() > self.window_size {
            self.history.pop_front();
        }

        // Converged if last 3 iterations all below threshold
        self.history.len() >= 3 &&
        self.history.iter().all(|&change| change < self.threshold)
    }

    pub fn compute_max_message_change(
        old_messages: &HashMap<(ClusterId, FactorId), Message>,
        new_messages: &HashMap<(ClusterId, FactorId), Message>,
    ) -> f64 {
        let mut max_change = 0.0;

        for (key, new_msg) in new_messages {
            if let Some(old_msg) = old_messages.get(key) {
                // KL divergence or L1 distance
                let change = compute_message_distance(old_msg, new_msg);
                max_change = max_change.max(change);
            }
        }

        max_change
    }
}

fn compute_message_distance(m1: &Message, m2: &Message) -> f64 {
    // L1 distance in probability space
    let mut sum = 0.0;
    for (pos, lp1) in &m1.log_probs {
        let p1 = lp1.exp();
        let p2 = m2.log_prob(*pos).map(|lp| lp.exp()).unwrap_or(0.0);
        sum += (p1 - p2).abs();
    }
    sum
}
```

### Step 5: Main BP Loop

**File**: `src/bp/engine.rs`

```rust
impl BeliefPropagationEngine {
    pub fn run(&mut self) -> Result<BPResult, String> {
        let mut iteration = 0;
        let mut converged = false;

        while iteration < self.max_iterations && !converged {
            let max_change = self.run_iteration();
            converged = self.has_converged(max_change);

            iteration += 1;

            if iteration % 10 == 0 {
                println!("BP iteration {}: max change = {:.6}", iteration, max_change);
            }
        }

        let marginals = self.compute_marginals();
        let assignments = self.extract_map_assignment(&marginals);

        Ok(BPResult {
            converged,
            iterations: iteration,
            marginals,
            assignments,
        })
    }

    fn run_iteration(&mut self) -> f64 {
        // Save old messages for convergence check
        let old_var_to_factor = self.graph.messages_var_to_factor.clone();

        // Step 1: Update all Variable → Factor messages
        self.update_var_to_factor_messages();

        // Step 2: Update all Factor → Variable messages
        self.update_factor_to_var_messages();

        // Step 3: Apply damping to prevent oscillation
        self.apply_damping(&old_var_to_factor);

        // Step 4: Compute max change
        ConvergenceChecker::compute_max_message_change(
            &old_var_to_factor,
            &self.graph.messages_var_to_factor,
        )
    }
}
```

## Testing Strategy

### Unit Tests

1. **Variable → Factor messages**:
   - Single factor connected
   - Multiple factors connected
   - Cavity distribution correctness

2. **Factor → Variable messages**:
   - TypeLikelihood with single/multiple positions
   - SequentialConnectivity with adjacent positions
   - PositionUniqueness with competing clusters
   - TypeCount with under/over count

3. **Convergence**:
   - Detect convergence within threshold
   - Handle oscillation
   - Max iterations cutoff

4. **Integration**:
   - Small factor graph (3 clusters, 5 positions)
   - Verify marginals sum to 1.0
   - Verify MAP assignment is sensible

### Integration Tests

1. **Synthetic Data**:
   - Create peak graph with known ground truth
   - Run BP and check assignment accuracy

2. **Edge Cases**:
   - Empty factor graph
   - Single cluster
   - All clusters compete for same position

## Expected Output

```rust
pub struct BPResult {
    /// Whether BP converged
    pub converged: bool,

    /// Number of iterations run
    pub iterations: usize,

    /// Final marginal distributions
    pub marginals: HashMap<ClusterId, Message>,

    /// MAP assignment (most probable)
    pub assignments: HashMap<ClusterId, ResidueId>,
}
```

## Numerical Considerations

1. **Log-space arithmetic**: Already implemented in Message
2. **Damping**: Mix old and new messages to prevent oscillation
   ```
   new_message = damping × old_message + (1 - damping) × computed_message
   ```
3. **Underflow prevention**: All probabilities in log space
4. **Zero probabilities**: Use small epsilon (1e-10) instead of exact zero

## Performance Targets

- **Convergence**: < 50 iterations for typical problems
- **Speed**: < 1 second for 100 clusters, 150 positions
- **Memory**: O(clusters × positions) for messages

## Dependencies

- Already have: AssignmentFactorGraph, Message, Factor, Variable
- New: BeliefPropagationEngine, convergence checking, factor-specific message computation

## Success Criteria

- [ ] All variable-to-factor messages computed correctly
- [ ] All factor-to-variable messages computed correctly
- [ ] Convergence detection works
- [ ] Marginals sum to 1.0 (within tolerance)
- [ ] MAP assignment extracted correctly
- [ ] At least 20 unit tests passing
- [ ] Integration test with synthetic data passes

## Estimated Effort

- **Variable → Factor**: 1-2 hours
- **Factor → Variable**: 3-4 hours (most complex)
- **Convergence**: 1 hour
- **Engine integration**: 2 hours
- **Testing**: 2-3 hours

**Total**: ~10 hours of focused implementation

## Next Steps After Completion

Once BP engine is working:
1. **Phase 3.4**: Tolerance annealing (progressive refinement)
2. Add cluster-cluster connectivity for SequentialConnectivity factors
3. Performance optimization (parallelize message computation)
4. Advanced BP variants (e.g., max-product for MAP estimation)

---

**Status**: Ready to implement
**Blockers**: None
**Priority**: High - critical for assignment inference
