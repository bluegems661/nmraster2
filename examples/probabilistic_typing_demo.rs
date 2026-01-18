#!/usr/bin/env rust-script
//! Demonstration of probabilistic spin system typing
//!
//! Shows how to:
//! 1. Load KDE models
//! 2. Type spin systems with full probability distributions
//! 3. Analyze uncertainty metrics
//! 4. Visualize results
//! 5. Update probabilities with new evidence (Bayesian)
//!
//! Usage:
//!     cargo run --example probabilistic_typing_demo

use nmraster_core::{AminoAcid, AtomName, PeakId, ShiftObservation, SpinSystem, SpinSystemId};
use nmraster_statistics::kde::KDELibrary;
use nmraster_statistics::typing::SpinSystemTyper;
use std::collections::HashMap;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!("=".repeat(80));
    println!("PROBABILISTIC SPIN SYSTEM TYPING DEMO");
    println!("=".repeat(80));

    // Load trained KDE models
    println!("\n1. Loading KDE models...");
    let library = KDELibrary::load_from_directory("models/kde")?;
    println!("   Loaded {} amino acid models", library.models().len());

    let typer = SpinSystemTyper::new(library);

    // Create sequence composition (Bayesian prior)
    let sequence_counts = create_example_sequence();
    let total_residues: usize = sequence_counts.values().sum();
    println!("\n2. Target sequence composition:");
    println!("   Total residues: {}", total_residues);
    for aa in AminoAcid::all() {
        if let Some(&count) = sequence_counts.get(aa) {
            if count > 0 {
                println!("     {}: {} ({:.1}%)", aa.three_letter(), count, (count as f64 / total_residues as f64) * 100.0);
            }
        }
    }

    // Example 1: Well-defined Alanine
    println!("\n" + &"=".repeat(80));
    println!("EXAMPLE 1: Well-defined Alanine (6 atoms)");
    println!("=".repeat(80));

    let ala_system = create_alanine_spin_system();
    demonstrate_typing(&typer, &ala_system, &sequence_counts, Some(AminoAcid::Ala));

    // Example 2: Ambiguous case (sparse data)
    println!("\n" + &"=".repeat(80));
    println!("EXAMPLE 2: Ambiguous case (only H, N, CA)");
    println!("=".repeat(80));

    let ambiguous_system = create_ambiguous_spin_system();
    let probs = demonstrate_typing(&typer, &ambiguous_system, &sequence_counts, None);

    // Example 3: Bayesian update with new evidence
    println!("\n" + &"=".repeat(80));
    println!("EXAMPLE 3: Bayesian update with sequential evidence");
    println!("=".repeat(80));

    demonstrate_bayesian_update(&probs);

    println!("\n" + &"=".repeat(80));
    println!("DEMO COMPLETE");
    println!("=".repeat(80));
    println!("\nKey Takeaways:");
    println!("  • Always maintain full probability distributions");
    println!("  • Use entropy to quantify uncertainty");
    println!("  • Update probabilities as new evidence arrives");
    println!("  • Don't commit to single amino acid until confident");

    Ok(())
}

fn demonstrate_typing(
    typer: &SpinSystemTyper,
    spin_system: &SpinSystem,
    sequence_counts: &HashMap<AminoAcid, usize>,
    expected: Option<AminoAcid>,
) -> HashMap<AminoAcid, f64> {
    println!("\nObserved chemical shifts:");
    println!("  H:  {:.2} ppm", spin_system.h_shift);
    println!("  N:  {:.2} ppm", spin_system.n_shift);
    for (atom, obs) in &spin_system.intra_shifts {
        println!("  {}: {:.2} ppm", atom, obs.value);
    }

    // Type the spin system
    let probabilities = typer.type_spin_system(spin_system, sequence_counts);

    // Get uncertainty metrics
    let entropy = SpinSystemTyper::compute_entropy(&probabilities);
    let certainty = SpinSystemTyper::compute_certainty(&probabilities);

    println!("\nUncertainty Metrics:");
    println!("  Entropy:   {:.3} nats (0 = certain, ~3 = uniform)", entropy);
    println!("  Certainty: {:.1}% (higher = more confident)", certainty);

    // Show top 5 predictions
    println!("\nTop 5 Predictions:");
    let top_5 = SpinSystemTyper::get_top_predictions(&probabilities, 5);
    for (i, (aa, prob)) in top_5.iter().enumerate() {
        let marker = if Some(*aa) == expected { " ✓" } else { "" };
        println!("  {}. {}: {:.2}%{}", i + 1, aa.three_letter(), prob * 100.0, marker);
    }

    // Visual distribution
    println!("\nFull Probability Distribution:");
    let chart = SpinSystemTyper::format_probability_chart(&probabilities, 50);
    println!("{}", chart);

    probabilities
}

fn demonstrate_bayesian_update(initial_probs: &HashMap<AminoAcid, f64>) {
    println!("\nScenario: NOE evidence suggests this residue is followed by Glycine");
    println!("          in the sequence. How does this update our probabilities?");

    // Simulate likelihood from NOE evidence
    // Assume we have statistical data: P(preceded by AA | followed by Gly)
    let mut noe_likelihood = HashMap::new();

    // Made-up likelihoods for demonstration
    // In reality, these would come from connectivity statistics
    for aa in AminoAcid::all() {
        let likelihood = match aa {
            AminoAcid::Ala => 1.5, // Ala-Gly is common
            AminoAcid::Gly => 1.2, // Gly-Gly is somewhat common
            AminoAcid::Pro => 0.5, // Pro-Gly is rare
            _ => 1.0,              // Neutral
        };
        noe_likelihood.insert(*aa, likelihood);
    }

    // Apply Bayesian update
    let updated_probs = bayesian_update(initial_probs, &noe_likelihood);

    // Compare before and after
    println!("\nProbability Changes (Initial → Updated):");
    let top_5_initial = SpinSystemTyper::get_top_predictions(initial_probs, 5);
    let top_5_updated = SpinSystemTyper::get_top_predictions(&updated_probs, 5);

    for (aa, _) in &top_5_initial {
        let initial = initial_probs.get(aa).unwrap_or(&0.0);
        let updated = updated_probs.get(aa).unwrap_or(&0.0);
        let change = updated - initial;
        let change_str = if change > 0.0 {
            format!("+{:.2}%", change * 100.0)
        } else {
            format!("{:.2}%", change * 100.0)
        };
        println!(
            "  {}: {:.2}% → {:.2}% ({})",
            aa.three_letter(),
            initial * 100.0,
            updated * 100.0,
            change_str
        );
    }

    let initial_entropy = SpinSystemTyper::compute_entropy(initial_probs);
    let updated_entropy = SpinSystemTyper::compute_entropy(&updated_probs);

    println!("\nEntropy Change:");
    println!("  Initial: {:.3} nats", initial_entropy);
    println!("  Updated: {:.3} nats", updated_entropy);
    println!("  Change:  {:.3} nats (more negative = more certain)", updated_entropy - initial_entropy);
}

fn bayesian_update(
    prior: &HashMap<AminoAcid, f64>,
    likelihood: &HashMap<AminoAcid, f64>,
) -> HashMap<AminoAcid, f64> {
    let mut posterior = HashMap::new();

    // Compute unnormalized posteriors
    for (aa, prior_prob) in prior {
        let evidence = likelihood.get(aa).unwrap_or(&1.0);
        posterior.insert(*aa, prior_prob * evidence);
    }

    // Normalize
    let total: f64 = posterior.values().sum();
    posterior.iter_mut().for_each(|(_, p)| *p /= total);

    posterior
}

fn create_alanine_spin_system() -> SpinSystem {
    let mut ss = SpinSystem::new(SpinSystemId::new(1), 8.25, 122.5);
    ss.add_intra_shift(AtomName::ca(), ShiftObservation::new(52.5, PeakId::new(1)));
    ss.add_intra_shift(AtomName::cb(), ShiftObservation::new(18.0, PeakId::new(2)));
    ss.add_intra_shift(AtomName::c(), ShiftObservation::new(177.0, PeakId::new(3)));
    ss.add_intra_shift(AtomName::ha(), ShiftObservation::new(4.35, PeakId::new(4)));
    ss
}

fn create_ambiguous_spin_system() -> SpinSystem {
    let mut ss = SpinSystem::new(SpinSystemId::new(2), 8.15, 120.0);
    ss.add_intra_shift(AtomName::ca(), ShiftObservation::new(55.0, PeakId::new(1)));
    // Only backbone - could be many amino acids
    ss
}

fn create_example_sequence() -> HashMap<AminoAcid, usize> {
    let mut counts = HashMap::new();

    // Typical protein composition (roughly)
    counts.insert(AminoAcid::Ala, 25);
    counts.insert(AminoAcid::Arg, 15);
    counts.insert(AminoAcid::Asn, 12);
    counts.insert(AminoAcid::Asp, 18);
    counts.insert(AminoAcid::Cys, 5);
    counts.insert(AminoAcid::Gln, 10);
    counts.insert(AminoAcid::Glu, 20);
    counts.insert(AminoAcid::Gly, 30);
    counts.insert(AminoAcid::His, 6);
    counts.insert(AminoAcid::Ile, 14);
    counts.insert(AminoAcid::Leu, 22);
    counts.insert(AminoAcid::Lys, 17);
    counts.insert(AminoAcid::Met, 7);
    counts.insert(AminoAcid::Phe, 11);
    counts.insert(AminoAcid::Pro, 13);
    counts.insert(AminoAcid::Ser, 19);
    counts.insert(AminoAcid::Thr, 16);
    counts.insert(AminoAcid::Trp, 4);
    counts.insert(AminoAcid::Tyr, 9);
    counts.insert(AminoAcid::Val, 21);

    counts
}
