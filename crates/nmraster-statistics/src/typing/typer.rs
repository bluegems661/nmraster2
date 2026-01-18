//! Spin system typer implementation

use crate::kde::{KDELibrary, MultivariateKDE};
use nmraster_core::{AminoAcid, SpinSystem};
use std::collections::HashMap;
use thiserror::Error;

#[derive(Debug, Error)]
pub enum TypingError {
    #[error("KDE library is empty - no amino acid models available")]
    EmptyLibrary,

    #[error("No observed shifts in spin system")]
    NoObservedShifts,

    #[error("Failed to normalize probabilities - all likelihoods are zero")]
    NormalizationFailed,
}

pub type Result<T> = std::result::Result<T, TypingError>;

/// Spin system typer using joint KDE distributions
///
/// Assigns amino acid type probabilities to spin systems based on
/// observed chemical shifts. Uses Bayesian inference with KDE-derived
/// likelihoods and sequence-based priors.
///
/// # Example
///
/// ```no_run
/// use nmraster_statistics::typing::SpinSystemTyper;
/// use nmraster_statistics::kde::KDELibrary;
/// use nmraster_core::{SpinSystem, SpinSystemId, AminoAcid, AtomName, ShiftObservation, PeakId};
/// use std::collections::HashMap;
///
/// # fn example() -> Result<(), Box<dyn std::error::Error>> {
/// // Load trained KDE models
/// let library = KDELibrary::load_from_directory("models/")?;
/// let typer = SpinSystemTyper::new(library);
///
/// // Create a spin system
/// let mut spin_system = SpinSystem::new(SpinSystemId::new(1), 8.45, 120.3);
/// spin_system.add_intra_shift(
///     AtomName::ca(),
///     ShiftObservation::new(52.5, PeakId::new(1))
/// );
///
/// // Prepare sequence counts
/// let mut sequence_counts = HashMap::new();
/// sequence_counts.insert(AminoAcid::Ala, 10);
/// sequence_counts.insert(AminoAcid::Phe, 5);
///
/// // Type the spin system
/// let probabilities = typer.type_spin_system(&spin_system, &sequence_counts);
/// # Ok(())
/// # }
/// ```
#[derive(Debug, Clone)]
pub struct SpinSystemTyper {
    /// Library of trained KDE models (one per amino acid)
    library: KDELibrary,
}

impl SpinSystemTyper {
    /// Create a new spin system typer with a KDE library
    pub fn new(library: KDELibrary) -> Self {
        Self { library }
    }

    /// Type a spin system using its observed shifts
    ///
    /// # Arguments
    ///
    /// * `spin_system` - The spin system to type
    /// * `sequence_counts` - Amino acid counts in the target sequence (for Bayesian prior)
    ///
    /// # Returns
    ///
    /// HashMap mapping each amino acid to its probability (sum = 1.0)
    ///
    /// # Algorithm
    ///
    /// 1. Extract observed shifts from spin system (H, N, intra CA, CB, C', etc.)
    /// 2. For each amino acid:
    ///    - Get trained KDE model from library
    ///    - Compute P(shifts | AA) using marginal_pdf (handles missing atoms)
    ///    - Apply Bayesian prior: P(AA) from sequence counts
    ///    - Compute posterior: P(AA | shifts) ∝ P(shifts | AA) × P(AA)
    /// 3. Normalize probabilities to sum to 1.0
    ///
    /// # Example
    ///
    /// ```no_run
    /// # use nmraster_statistics::typing::SpinSystemTyper;
    /// # use nmraster_statistics::kde::KDELibrary;
    /// # use nmraster_core::{SpinSystem, SpinSystemId, AminoAcid};
    /// # use std::collections::HashMap;
    /// # fn example() -> Result<(), Box<dyn std::error::Error>> {
    /// # let library = KDELibrary::load_from_directory("models/")?;
    /// # let typer = SpinSystemTyper::new(library);
    /// # let spin_system = SpinSystem::new(SpinSystemId::new(1), 8.45, 120.3);
    /// let mut sequence_counts = HashMap::new();
    /// sequence_counts.insert(AminoAcid::Ala, 10);
    /// sequence_counts.insert(AminoAcid::Gly, 15);
    /// sequence_counts.insert(AminoAcid::Phe, 5);
    ///
    /// let probabilities = typer.type_spin_system(&spin_system, &sequence_counts);
    ///
    /// for (aa, prob) in probabilities.iter() {
    ///     println!("{}: {:.3}", aa, prob);
    /// }
    /// # Ok(())
    /// # }
    /// ```
    pub fn type_spin_system(
        &self,
        spin_system: &SpinSystem,
        sequence_counts: &HashMap<AminoAcid, usize>,
    ) -> HashMap<AminoAcid, f64> {
        // Extract observed shifts
        let observed_shifts = self.extract_observed_shifts(spin_system);

        // Type using the extracted shifts
        match self.type_from_shifts(&observed_shifts, sequence_counts) {
            Ok(probs) => probs,
            Err(_) => {
                // On error, return uniform distribution
                self.uniform_distribution()
            }
        }
    }

    /// Type from a raw shift map (useful for testing or custom workflows)
    ///
    /// # Arguments
    ///
    /// * `observed_shifts` - Map from atom name to chemical shift value
    /// * `sequence_counts` - Amino acid counts in the target sequence
    ///
    /// # Returns
    ///
    /// Result containing probability distribution or error
    pub fn type_from_shifts(
        &self,
        observed_shifts: &HashMap<String, f64>,
        sequence_counts: &HashMap<AminoAcid, usize>,
    ) -> Result<HashMap<AminoAcid, f64>> {
        if self.library.models().is_empty() {
            return Err(TypingError::EmptyLibrary);
        }

        if observed_shifts.is_empty() {
            return Err(TypingError::NoObservedShifts);
        }

        // Compute total residues for prior normalization
        let total_residues: usize = sequence_counts.values().sum();
        let uniform_prior = 1.0 / total_residues.max(1) as f64;

        // Compute unnormalized posteriors for each amino acid
        let mut posteriors = HashMap::new();

        for &amino_acid in AminoAcid::all() {
            // Get KDE model for this amino acid
            let kde = match self.library.get(amino_acid) {
                Ok(trained_kde) => &trained_kde.multivariate_kde,
                Err(_) => {
                    // If no model available, assign zero probability
                    posteriors.insert(amino_acid, 0.0);
                    continue;
                }
            };

            // Compute likelihood: P(shifts | AA)
            let likelihood = self.compute_likelihood(kde, observed_shifts, amino_acid);

            // Get prior: P(AA) from sequence counts
            let prior = sequence_counts
                .get(&amino_acid)
                .map(|&count| count as f64 / total_residues as f64)
                .unwrap_or(uniform_prior);

            // Compute posterior: P(AA | shifts) ∝ P(shifts | AA) × P(AA)
            let posterior = likelihood * prior;

            posteriors.insert(amino_acid, posterior);
        }

        // Normalize posteriors to sum to 1.0
        let total: f64 = posteriors.values().sum();

        if total <= 0.0 {
            return Err(TypingError::NormalizationFailed);
        }

        let probabilities: HashMap<AminoAcid, f64> = posteriors
            .into_iter()
            .map(|(aa, posterior)| (aa, posterior / total))
            .collect();

        Ok(probabilities)
    }

    /// Extract observed shifts from a spin system
    ///
    /// Collects H, N, and all intra-residue shifts into a shift map.
    /// Atom names are converted to strings compatible with KDE library.
    fn extract_observed_shifts(&self, spin_system: &SpinSystem) -> HashMap<String, f64> {
        let mut shifts = HashMap::new();

        // Add root H and N shifts
        shifts.insert("H".to_string(), spin_system.h_shift);
        shifts.insert("N".to_string(), spin_system.n_shift);

        // Add all intra-residue shifts
        for (atom_name, observation) in &spin_system.intra_shifts {
            shifts.insert(atom_name.to_string(), observation.value);
        }

        shifts
    }

    /// Compute likelihood P(shifts | AA) using KDE with marginalization
    ///
    /// Handles missing atoms automatically via marginal_pdf().
    /// Special case: Glycine has no CB, so CB shifts are excluded.
    fn compute_likelihood(
        &self,
        kde: &MultivariateKDE,
        observed_shifts: &HashMap<String, f64>,
        amino_acid: AminoAcid,
    ) -> f64 {
        // Filter out atoms that don't exist for this amino acid
        let mut valid_shifts = observed_shifts.clone();

        // Special case: Glycine has no CB
        if amino_acid == AminoAcid::Gly {
            valid_shifts.remove("CB");
        }

        // Evaluate marginal PDF (automatically handles missing atoms)
        let likelihood = kde.marginal_pdf(&valid_shifts);

        // Return likelihood (already in probability space)
        likelihood
    }

    /// Get a uniform distribution over all amino acids
    fn uniform_distribution(&self) -> HashMap<AminoAcid, f64> {
        let prob = 1.0 / 20.0;
        AminoAcid::all()
            .iter()
            .map(|&aa| (aa, prob))
            .collect()
    }

    /// Get the KDE library
    pub fn library(&self) -> &KDELibrary {
        &self.library
    }

    /// Compute entropy of a probability distribution
    ///
    /// Measures uncertainty in the typing. Lower entropy = more certain.
    /// Range: [0, ln(20)] where ln(20) ≈ 3.0 is maximum uncertainty (uniform distribution)
    ///
    /// # Returns
    ///
    /// Entropy in nats (natural logarithm units)
    pub fn compute_entropy(probabilities: &HashMap<AminoAcid, f64>) -> f64 {
        -probabilities
            .values()
            .filter(|&&p| p > 0.0)
            .map(|&p| p * p.ln())
            .sum::<f64>()
    }

    /// Compute certainty percentage from probability distribution
    ///
    /// Normalized entropy as a percentage: 0% = uniform (maximum uncertainty), 100% = single AA (certain)
    ///
    /// # Returns
    ///
    /// Certainty as percentage [0.0, 100.0]
    pub fn compute_certainty(probabilities: &HashMap<AminoAcid, f64>) -> f64 {
        let entropy = Self::compute_entropy(probabilities);
        let max_entropy = (probabilities.len() as f64).ln();
        let certainty = if max_entropy > 0.0 {
            1.0 - (entropy / max_entropy)
        } else {
            1.0
        };
        certainty * 100.0
    }

    /// Get top N amino acid predictions with their probabilities
    ///
    /// Returns amino acids sorted by probability (descending)
    ///
    /// # Arguments
    ///
    /// * `probabilities` - Full probability distribution
    /// * `n` - Number of top predictions to return
    ///
    /// # Returns
    ///
    /// Vector of (amino_acid, probability) tuples sorted by probability
    pub fn get_top_predictions(
        probabilities: &HashMap<AminoAcid, f64>,
        n: usize,
    ) -> Vec<(AminoAcid, f64)> {
        let mut sorted: Vec<(AminoAcid, f64)> = probabilities
            .iter()
            .map(|(&aa, &prob)| (aa, prob))
            .collect();
        sorted.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
        sorted.into_iter().take(n).collect()
    }

    /// Create a visual bar chart of probabilities (ASCII art)
    ///
    /// Useful for CLI/debug output
    ///
    /// # Arguments
    ///
    /// * `probabilities` - Probability distribution to visualize
    /// * `max_width` - Maximum width of bars in characters
    ///
    /// # Returns
    ///
    /// String containing formatted bar chart
    pub fn format_probability_chart(
        probabilities: &HashMap<AminoAcid, f64>,
        max_width: usize,
    ) -> String {
        let mut lines = Vec::new();
        let mut sorted: Vec<(AminoAcid, f64)> = probabilities
            .iter()
            .map(|(&aa, &prob)| (aa, prob))
            .collect();
        sorted.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));

        for (aa, prob) in sorted {
            let bar_width = (prob * max_width as f64) as usize;
            let bar = if bar_width > 0 {
                "█".repeat(bar_width)
            } else {
                "".to_string()
            };
            lines.push(format!("  {}: {:>6.2}% {}", aa.three_letter(), prob * 100.0, bar));
        }

        lines.join("\n")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kde::{MultivariateKDE, TrainedKDE};
    use nmraster_core::{AtomName, PeakId, ShiftObservation, SpinSystemId};

    fn create_mock_library() -> KDELibrary {
        // Create mock KDE models for testing
        // We'll create simple models for ALA and GLY

        // ALA: H ~8.0, N ~120, CA ~52, CB ~19
        let mut ala_shifts = HashMap::new();
        ala_shifts.insert("H".to_string(), vec![8.0, 8.1, 7.9, 8.0]);
        ala_shifts.insert("N".to_string(), vec![120.0, 121.0, 119.0, 120.5]);
        ala_shifts.insert("CA".to_string(), vec![52.0, 52.5, 51.5, 52.2]);
        ala_shifts.insert("CB".to_string(), vec![19.0, 19.5, 18.5, 19.2]);

        let ala_kde = MultivariateKDE::train(ala_shifts);
        let ala_model = TrainedKDE::new(
            AminoAcid::Ala,
            HashMap::new(),
            ala_kde,
            "test".to_string(),
        );

        // GLY: H ~8.3, N ~109, CA ~45, no CB
        let mut gly_shifts = HashMap::new();
        gly_shifts.insert("H".to_string(), vec![8.3, 8.4, 8.2, 8.3]);
        gly_shifts.insert("N".to_string(), vec![109.0, 110.0, 108.0, 109.5]);
        gly_shifts.insert("CA".to_string(), vec![45.0, 45.5, 44.5, 45.2]);

        let gly_kde = MultivariateKDE::train(gly_shifts);
        let gly_model = TrainedKDE::new(
            AminoAcid::Gly,
            HashMap::new(),
            gly_kde,
            "test".to_string(),
        );

        // Create library
        let mut models = HashMap::new();
        models.insert(AminoAcid::Ala, ala_model);
        models.insert(AminoAcid::Gly, gly_model);

        KDELibrary::from_models(models)
    }

    #[test]
    fn test_type_spin_system_ala() {
        let library = create_mock_library();
        let typer = SpinSystemTyper::new(library);

        // Create a spin system with ALA-like shifts
        let mut ss = SpinSystem::new(SpinSystemId::new(1), 8.0, 120.0);
        ss.add_intra_shift(AtomName::ca(), ShiftObservation::new(52.0, PeakId::new(1)));
        ss.add_intra_shift(AtomName::cb(), ShiftObservation::new(19.0, PeakId::new(2)));

        // Uniform prior
        let mut sequence_counts = HashMap::new();
        sequence_counts.insert(AminoAcid::Ala, 10);
        sequence_counts.insert(AminoAcid::Gly, 10);

        let probs = typer.type_spin_system(&ss, &sequence_counts);

        // ALA should have higher probability than GLY
        assert!(probs[&AminoAcid::Ala] > probs[&AminoAcid::Gly]);
    }

    #[test]
    fn test_type_spin_system_gly() {
        let library = create_mock_library();
        let typer = SpinSystemTyper::new(library);

        // Create a spin system with GLY-like shifts (no CB)
        let mut ss = SpinSystem::new(SpinSystemId::new(1), 8.3, 109.0);
        ss.add_intra_shift(AtomName::ca(), ShiftObservation::new(45.0, PeakId::new(1)));
        // No CB for glycine

        // Uniform prior
        let mut sequence_counts = HashMap::new();
        sequence_counts.insert(AminoAcid::Ala, 10);
        sequence_counts.insert(AminoAcid::Gly, 10);

        let probs = typer.type_spin_system(&ss, &sequence_counts);

        // GLY should have higher probability than ALA
        assert!(probs[&AminoAcid::Gly] > probs[&AminoAcid::Ala]);
    }

    #[test]
    fn test_type_with_minimal_data() {
        let library = create_mock_library();
        let typer = SpinSystemTyper::new(library);

        // Spin system with only H and N (minimal data)
        let ss = SpinSystem::new(SpinSystemId::new(1), 8.0, 120.0);

        let mut sequence_counts = HashMap::new();
        sequence_counts.insert(AminoAcid::Ala, 10);
        sequence_counts.insert(AminoAcid::Gly, 10);

        let probs = typer.type_spin_system(&ss, &sequence_counts);

        // Should still produce valid probabilities
        let sum: f64 = probs.values().sum();
        assert!((sum - 1.0).abs() < 1e-6, "Probabilities should sum to 1.0");
    }

    #[test]
    fn test_bayesian_prior() {
        let library = create_mock_library();
        let typer = SpinSystemTyper::new(library);

        // Ambiguous shifts (halfway between ALA and GLY)
        let ss = SpinSystem::new(SpinSystemId::new(1), 8.15, 114.5);

        // Strong prior favoring ALA
        let mut sequence_counts = HashMap::new();
        sequence_counts.insert(AminoAcid::Ala, 100); // 100 ALA in sequence
        sequence_counts.insert(AminoAcid::Gly, 1);   // 1 GLY in sequence

        let probs = typer.type_spin_system(&ss, &sequence_counts);

        // With strong prior, ALA should be favored despite ambiguous shifts
        assert!(probs[&AminoAcid::Ala] > probs[&AminoAcid::Gly]);
    }

    #[test]
    fn test_extract_observed_shifts() {
        let library = create_mock_library();
        let typer = SpinSystemTyper::new(library);

        let mut ss = SpinSystem::new(SpinSystemId::new(1), 8.45, 120.3);
        ss.add_intra_shift(AtomName::ca(), ShiftObservation::new(52.5, PeakId::new(1)));
        ss.add_intra_shift(AtomName::cb(), ShiftObservation::new(19.1, PeakId::new(2)));

        let shifts = typer.extract_observed_shifts(&ss);

        assert_eq!(shifts.get("H"), Some(&8.45));
        assert_eq!(shifts.get("N"), Some(&120.3));
        assert_eq!(shifts.get("CA"), Some(&52.5));
        assert_eq!(shifts.get("CB"), Some(&19.1));
        assert_eq!(shifts.len(), 4);
    }

    #[test]
    fn test_normalization() {
        let library = create_mock_library();
        let typer = SpinSystemTyper::new(library);

        let ss = SpinSystem::new(SpinSystemId::new(1), 8.0, 120.0);

        let mut sequence_counts = HashMap::new();
        sequence_counts.insert(AminoAcid::Ala, 5);
        sequence_counts.insert(AminoAcid::Gly, 3);

        let probs = typer.type_spin_system(&ss, &sequence_counts);

        // Probabilities should sum to 1.0
        let sum: f64 = probs.values().sum();
        assert!((sum - 1.0).abs() < 1e-6);

        // All probabilities should be non-negative
        for &prob in probs.values() {
            assert!(prob >= 0.0);
        }
    }

    #[test]
    fn test_uniform_distribution() {
        let library = create_mock_library();
        let typer = SpinSystemTyper::new(library);

        let uniform = typer.uniform_distribution();

        assert_eq!(uniform.len(), 20);

        // All should be equal
        let expected = 1.0 / 20.0;
        for &prob in uniform.values() {
            assert!((prob - expected).abs() < 1e-10);
        }
    }
}
