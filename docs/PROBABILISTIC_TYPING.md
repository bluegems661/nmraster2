# Probabilistic Spin System Typing

## Overview

NMrASTER uses a **probabilistic approach** to amino acid typing, maintaining full probability distributions rather than making hard argmax decisions. This is crucial for NMR assignment because:

1. **Ambiguity is inherent** - Chemical shifts often overlap between amino acid types
2. **Sequential refinement** - Later assignment steps can update probabilities using connectivity
3. **Bayesian inference** - Incorporate sequence information and prior knowledge
4. **Uncertainty quantification** - Know HOW confident we are, not just the top guess

## Architecture

### Core Components

```
┌─────────────────────────────────────────────────────────────┐
│  SpinSystemTyper                                            │
│  ┌────────────────────────────────────────────────────┐    │
│  │  KDELibrary (20 amino acid models)                 │    │
│  │  ├─ ALA: MultivariateKDE (9 atoms)                 │    │
│  │  ├─ ARG: MultivariateKDE (8 atoms)                 │    │
│  │  ├─ ...                                             │    │
│  │  └─ VAL: MultivariateKDE (14 atoms)                │    │
│  └────────────────────────────────────────────────────┘    │
│                                                             │
│  Input: SpinSystem + Sequence Counts                       │
│          ↓                                                  │
│  1. Extract observed shifts (H, N, CA, CB, C, ...)         │
│  2. For each AA: P(shifts | AA) via marginal_pdf()         │
│  3. Apply Bayesian prior: P(AA | shifts) ∝ P(shifts|AA)P(AA)│
│  4. Normalize to get probability distribution               │
│          ↓                                                  │
│  Output: HashMap<AminoAcid, f64> (sums to 1.0)            │
└─────────────────────────────────────────────────────────────┘
```

### KDE Models

Each amino acid has a trained multivariate KDE model:
- **Trained on**: 12.3M chemical shifts from 17,093 BMRB protein entries
- **Atoms per model**: 6-15 atoms (backbone + sidechain)
  - Backbone: H, N, CA, CB, C, HA
  - Sidechain: All commonly observed C and H atoms
- **Marginalization**: Automatically handles missing atoms via `marginal_pdf()`

### Model Coverage

| Amino Acid | Atoms | Training Samples | Notes |
|------------|-------|------------------|-------|
| ILE | 15 | 22,698 | Full branched sidechain |
| LEU | 14 | 37,445 | Full branched sidechain |
| VAL | 14 | 30,666 | Full branched sidechain |
| THR | 10 | 25,538 | Hydroxyl + methyl |
| ALA | 9 | 38,125 | Simple methyl |
| GLU | 9 | 33,299 | Charged sidechain |
| PRO | 9 | 15,190 | Cyclic (no H,N) |
| ... | ... | ... | ... |
| GLY | 6 | 36,166 | No CB |

## API Usage

### Basic Usage

```rust
use nmraster_statistics::typing::SpinSystemTyper;
use nmraster_statistics::kde::KDELibrary;
use nmraster_core::{SpinSystem, SpinSystemId, AminoAcid};
use std::collections::HashMap;

// Load trained models
let library = KDELibrary::load_from_directory("models/kde")?;
let typer = SpinSystemTyper::new(library);

// Create spin system with observed shifts
let mut spin_system = SpinSystem::new(SpinSystemId::new(1), 8.25, 122.5);
spin_system.add_intra_shift(AtomName::ca(), ShiftObservation::new(52.5, PeakId::new(1)));
spin_system.add_intra_shift(AtomName::cb(), ShiftObservation::new(18.0, PeakId::new(2)));

// Sequence composition (for Bayesian prior)
let mut sequence_counts = HashMap::new();
sequence_counts.insert(AminoAcid::Ala, 25);
sequence_counts.insert(AminoAcid::Gly, 30);
// ... add counts for all amino acids in sequence

// Type the spin system - returns full probability distribution
let probabilities = typer.type_spin_system(&spin_system, &sequence_counts);

// probabilities = {
//   ALA: 0.283,  // 28.3%
//   ASP: 0.174,  // 17.4%
//   ASN: 0.121,  // 12.1%
//   ...
// }
```

### Analyzing Results

```rust
// Get top predictions
let top_5 = SpinSystemTyper::get_top_predictions(&probabilities, 5);
for (i, (aa, prob)) in top_5.iter().enumerate() {
    println!("{}. {}: {:.2}%", i+1, aa.three_letter(), prob * 100.0);
}

// Measure uncertainty
let entropy = SpinSystemTyper::compute_entropy(&probabilities);
let certainty = SpinSystemTyper::compute_certainty(&probabilities);
println!("Entropy: {:.3} nats", entropy);
println!("Certainty: {:.1}%", certainty);

// Visualize distribution
let chart = SpinSystemTyper::format_probability_chart(&probabilities, 50);
println!("{}", chart);
```

### Direct Typing from Shifts

```rust
// Alternative API: type directly from shift map
let mut observed_shifts = HashMap::new();
observed_shifts.insert("H".to_string(), 8.25);
observed_shifts.insert("N".to_string(), 122.5);
observed_shifts.insert("CA".to_string(), 52.5);
observed_shifts.insert("CB".to_string(), 18.0);

let probabilities = typer.type_from_shifts(&observed_shifts, &sequence_counts)?;
```

## Mathematical Details

### Bayesian Typing Formula

```
P(AA | shifts) ∝ P(shifts | AA) × P(AA)

where:
- P(shifts | AA): Likelihood from KDE model
- P(AA): Prior from sequence composition
- P(AA | shifts): Posterior probability (output)
```

### Likelihood Computation

For each amino acid, the likelihood is computed using multivariate KDE:

```rust
// Get KDE model for this amino acid
let kde = library.get(amino_acid)?.multivariate_kde;

// Compute marginal PDF (handles missing atoms automatically)
let likelihood = kde.marginal_pdf(&observed_shifts);
```

The KDE uses Gaussian kernels with Silverman's bandwidth:

```
P(x | AA) = (1/n) Σᵢ K_H(x - xᵢ)

where:
- n: number of training samples
- xᵢ: training data points
- K_H: Gaussian kernel with bandwidth matrix H
- H: diagonal matrix with Silverman's rule bandwidths
```

### Prior Computation

```rust
let total_residues: usize = sequence_counts.values().sum();
let prior = sequence_counts.get(&amino_acid)
    .map(|&count| count as f64 / total_residues as f64)
    .unwrap_or(uniform_prior);
```

### Normalization

```rust
// Compute unnormalized posteriors
for each amino_acid:
    posterior[amino_acid] = likelihood[amino_acid] * prior[amino_acid]

// Normalize
let total: f64 = posterior.values().sum();
for each amino_acid:
    probability[amino_acid] = posterior[amino_acid] / total
```

## Uncertainty Metrics

### Entropy

Shannon entropy measures the uncertainty in the distribution:

```
H(P) = -Σ P(AA) log P(AA)

Range: [0, ln(20)] ≈ [0, 3.0]
- 0: Certain (single amino acid has P=1.0)
- 3.0: Maximum uncertainty (uniform distribution)
```

### Certainty Percentage

Normalized entropy as a percentage:

```
Certainty = 100% × (1 - H(P) / ln(20))

Range: [0%, 100%]
- 0%: Uniform distribution (maximum uncertainty)
- 100%: Single amino acid (certain)
```

## Performance with Sparse Data

Based on comprehensive testing:

### Complete Data (6+ atoms)
- **Accuracy**: 100% (5/5 tests)
- **Examples**: Ala (6 atoms), Gly (5 atoms), Leu (14 atoms), Pro (9 atoms), Lys (9 atoms)

### Sparse Data (1-3 atoms)
- **Accuracy**: 50% (3/6 tests)
- **Success cases**:
  - Glycine with CA only (1 atom): 31% confidence ✓
  - Alanine with H,N,CA (3 atoms): 28% confidence ✓
  - Proline with CA,CB,CG (3 atoms): 26% confidence ✓
- **Failure cases**:
  - Leucine with CA,CB only (2 atoms): Predicted Asp
  - Tryptophan backbone only (5 atoms): Predicted Gln
  - Isoleucine backbone only (5 atoms): Predicted Tyr

### Recommendations
- **Minimum 3 atoms** for reliable typing
- Include at least one **distinctive sidechain atom** for ambiguous cases
- **Glycine easiest to type** (CA ~45 ppm is very distinctive)
- **Branched-chain amino acids** (Ile/Val/Leu) need sidechain methyls to distinguish
- **Aromatic amino acids** (Trp/Tyr/Phe) need aromatic atoms for discrimination

## Downstream Usage

### Sequential Assignment

```rust
// Initial typing of all spin systems
let mut spin_system_probs: HashMap<SpinSystemId, HashMap<AminoAcid, f64>> = HashMap::new();

for spin_system in spin_systems {
    let probs = typer.type_spin_system(&spin_system, &sequence_counts);
    spin_system_probs.insert(spin_system.id, probs);
}

// As sequential connectivity is established, update probabilities
// using Bayesian updates with sequence constraints
```

### Bayesian Updates

```rust
// Update probability given new evidence (e.g., NOE connection)
fn update_probability(
    prior: &HashMap<AminoAcid, f64>,
    evidence_likelihood: &HashMap<AminoAcid, f64>,
) -> HashMap<AminoAcid, f64> {
    let mut posterior = HashMap::new();

    for (aa, prior_prob) in prior {
        let likelihood = evidence_likelihood.get(aa).unwrap_or(&1.0);
        posterior.insert(*aa, prior_prob * likelihood);
    }

    // Normalize
    let total: f64 = posterior.values().sum();
    posterior.iter_mut().for_each(|(_, p)| *p /= total);

    posterior
}
```

### Graph-Based Assignment

```rust
// Use probability distributions as node weights in assignment graph
struct AssignmentNode {
    spin_system_id: SpinSystemId,
    type_probabilities: HashMap<AminoAcid, f64>,
    sequence_position: Option<usize>,
}

// Edge weights from sequential connectivity probabilities
struct AssignmentEdge {
    from: SpinSystemId,
    to: SpinSystemId,
    probability: f64,  // From NOE/TOCSY connectivity evidence
}
```

## Testing

Run the test suite:

```bash
# Unit tests for typer
cargo test -p nmraster-statistics typing

# Integration tests with real data
cargo run --release --bin test_spin_system_typing models/kde
```

## References

1. **Silverman's Rule**: Silverman, B. W. (1986). Density Estimation for Statistics and Data Analysis.
2. **Bayesian Inference**: Gelman et al. (2013). Bayesian Data Analysis, 3rd Edition.
3. **NMR Assignment**: Güntert, P. (2004). Automated NMR structure calculation with CYANA.
4. **BMRB Database**: Ulrich et al. (2008). BioMagResBank. Nucleic Acids Research.

## See Also

- [KDE Training Documentation](KDE_TRAINING.md)
- [BMRB Data Pipeline](BMRB_PIPELINE.md)
- [Sequential Assignment Algorithms](SEQUENTIAL_ASSIGNMENT.md)
