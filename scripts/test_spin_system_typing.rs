#!/usr/bin/env rust-script
//! Test spin system typing with fake/synthetic chemical shifts
//!
//! This script:
//! 1. Loads trained KDE models for all amino acids
//! 2. Generates synthetic spin systems (or uses real examples)
//! 3. Evaluates probability for each amino acid type
//! 4. Reports the most likely amino acid type
//!
//! Usage:
//!     cargo run --bin test_spin_system_typing -- <models_dir>
//!     cargo run --bin test_spin_system_typing -- models/kde

use nmraster_core::AminoAcid;
use nmraster_statistics::kde::TrainedKDE;
use std::collections::HashMap;
use std::env;
use std::path::Path;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = env::args().collect();
    if args.len() != 2 {
        eprintln!("Usage: {} <models_dir>", args[0]);
        eprintln!("Example: {} models/kde", args[0]);
        std::process::exit(1);
    }

    let models_dir = &args[1];

    println!("Loading KDE models from {}...", models_dir);
    let mut models: HashMap<AminoAcid, TrainedKDE> = HashMap::new();

    for aa in AminoAcid::all() {
        let filename = format!("{}.kde", aa.three_letter());
        let model_path = Path::new(models_dir).join(&filename);

        if model_path.exists() {
            match TrainedKDE::load(&model_path) {
                Ok(model) => {
                    let n_atoms = model.metadata.atoms.len();
                    models.insert(*aa, model);
                    println!("  Loaded {:?} model ({} atoms)", aa, n_atoms);
                }
                Err(e) => {
                    eprintln!("  Warning: Could not load {:?}: {}", aa, e);
                }
            }
        }
    }

    println!("\nLoaded {} amino acid models\n", models.len());

    // Test case 1: Typical Alanine (small sidechain, CB around 18 ppm)
    println!("{}", "=".repeat(80));
    println!("TEST 1: Typical Alanine");
    println!("{}", "=".repeat(80));
    let ala_shifts = HashMap::from([
        ("H".to_string(), 8.25),
        ("N".to_string(), 122.5),
        ("CA".to_string(), 52.5),
        ("CB".to_string(), 18.0),
        ("C".to_string(), 177.0),
        ("HA".to_string(), 4.35),
    ]);
    test_spin_system(&models, &ala_shifts, Some(AminoAcid::Ala));

    // Test case 2: Typical Glycine (no CB)
    println!("\n{}", "=".repeat(80));
    println!("TEST 2: Typical Glycine (no CB)");
    println!("{}", "=".repeat(80));
    let gly_shifts = HashMap::from([
        ("H".to_string(), 8.35),
        ("N".to_string(), 109.0),
        ("CA".to_string(), 45.0),
        ("C".to_string(), 174.0),
        ("HA".to_string(), 3.95),
        ("HA2".to_string(), 3.85),
    ]);
    test_spin_system(&models, &gly_shifts, Some(AminoAcid::Gly));

    // Test case 3: Typical Leucine (branched sidechain)
    println!("\n{}", "=".repeat(80));
    println!("TEST 3: Typical Leucine (branched sidechain)");
    println!("{}", "=".repeat(80));
    let leu_shifts = HashMap::from([
        ("H".to_string(), 8.15),
        ("N".to_string(), 121.5),
        ("CA".to_string(), 55.0),
        ("CB".to_string(), 41.5),
        ("C".to_string(), 177.0),
        ("HA".to_string(), 4.30),
        ("HB2".to_string(), 1.65),
        ("HB3".to_string(), 1.58),
        ("CG".to_string(), 26.5),
        ("HG".to_string(), 1.60),
        ("CD1".to_string(), 23.8),
        ("CD2".to_string(), 24.2),
        ("HD1".to_string(), 0.92),
        ("HD2".to_string(), 0.88),
    ]);
    test_spin_system(&models, &leu_shifts, Some(AminoAcid::Leu));

    // Test case 4: Typical Proline (no H,N backbone)
    println!("\n{}", "=".repeat(80));
    println!("TEST 4: Typical Proline (no backbone H,N)");
    println!("{}", "=".repeat(80));
    let pro_shifts = HashMap::from([
        ("CA".to_string(), 63.0),
        ("CB".to_string(), 31.5),
        ("C".to_string(), 177.0),
        ("HA".to_string(), 4.40),
        ("HB2".to_string(), 2.25),
        ("HB3".to_string(), 2.00),
        ("CG".to_string(), 26.5),
        ("HG2".to_string(), 2.00),
        ("HG3".to_string(), 1.95),
        ("CD".to_string(), 50.0),
        ("HD2".to_string(), 3.70),
        ("HD3".to_string(), 3.65),
    ]);
    test_spin_system(&models, &pro_shifts, Some(AminoAcid::Pro));

    // Test case 5: Typical Lysine (long charged sidechain)
    println!("\n{}", "=".repeat(80));
    println!("TEST 5: Typical Lysine (long charged sidechain)");
    println!("{}", "=".repeat(80));
    let lys_shifts = HashMap::from([
        ("H".to_string(), 8.25),
        ("N".to_string(), 120.5),
        ("CA".to_string(), 56.5),
        ("CB".to_string(), 32.0),
        ("C".to_string(), 176.5),
        ("HA".to_string(), 4.30),
        ("HB2".to_string(), 1.85),
        ("HB3".to_string(), 1.80),
        ("CG".to_string(), 24.5),
        ("HG2".to_string(), 1.45),
    ]);
    test_spin_system(&models, &lys_shifts, Some(AminoAcid::Lys));

    // Test case 6: Sparse Alanine (only backbone H, N, CA)
    println!("\n{}", "=".repeat(80));
    println!("TEST 6: Sparse Alanine (only H, N, CA - missing CB, C, HA)");
    println!("{}", "=".repeat(80));
    let sparse_ala_shifts = HashMap::from([
        ("H".to_string(), 8.25),
        ("N".to_string(), 122.5),
        ("CA".to_string(), 52.5),
    ]);
    test_spin_system(&models, &sparse_ala_shifts, Some(AminoAcid::Ala));

    // Test case 7: Very sparse Leucine (only CA and CB)
    println!("\n{}", "=".repeat(80));
    println!("TEST 7: Very sparse Leucine (only CA, CB - no H, N or sidechain)");
    println!("{}", "=".repeat(80));
    let sparse_leu_shifts = HashMap::from([
        ("CA".to_string(), 55.0),
        ("CB".to_string(), 41.5),
    ]);
    test_spin_system(&models, &sparse_leu_shifts, Some(AminoAcid::Leu));

    // Test case 8: Partial Tryptophan (aromatic ring missing)
    println!("\n{}", "=".repeat(80));
    println!("TEST 8: Partial Tryptophan (backbone only, no aromatic sidechain)");
    println!("{}", "=".repeat(80));
    let sparse_trp_shifts = HashMap::from([
        ("H".to_string(), 8.20),
        ("N".to_string(), 121.0),
        ("CA".to_string(), 57.5),
        ("CB".to_string(), 29.5),
        ("C".to_string(), 176.0),
    ]);
    test_spin_system(&models, &sparse_trp_shifts, Some(AminoAcid::Trp));

    // Test case 9: Only CA for Glycine (extremely sparse)
    println!("\n{}", "=".repeat(80));
    println!("TEST 9: Extremely sparse Glycine (only CA at 45 ppm)");
    println!("{}", "=".repeat(80));
    let extreme_gly_shifts = HashMap::from([
        ("CA".to_string(), 45.0),
    ]);
    test_spin_system(&models, &extreme_gly_shifts, Some(AminoAcid::Gly));

    // Test case 10: Partial Proline (missing some ring atoms)
    println!("\n{}", "=".repeat(80));
    println!("TEST 10: Partial Proline (CA, CB, CG only - incomplete ring)");
    println!("{}", "=".repeat(80));
    let sparse_pro_shifts = HashMap::from([
        ("CA".to_string(), 63.0),
        ("CB".to_string(), 31.5),
        ("CG".to_string(), 26.5),
    ]);
    test_spin_system(&models, &sparse_pro_shifts, Some(AminoAcid::Pro));

    // Test case 11: Ambiguous case - Ile vs Val vs Leu (only backbone)
    println!("\n{}", "=".repeat(80));
    println!("TEST 11: Ambiguous Isoleucine (only backbone - hard to distinguish from Val/Leu)");
    println!("{}", "=".repeat(80));
    let ambiguous_ile_shifts = HashMap::from([
        ("H".to_string(), 8.15),
        ("N".to_string(), 121.0),
        ("CA".to_string(), 61.0),
        ("CB".to_string(), 38.0),
        ("C".to_string(), 176.0),
    ]);
    test_spin_system(&models, &ambiguous_ile_shifts, Some(AminoAcid::Ile));

    println!("\n{}", "=".repeat(80));
    println!("All tests complete!");
    println!("{}", "=".repeat(80));

    Ok(())
}

fn test_spin_system(
    models: &HashMap<AminoAcid, TrainedKDE>,
    shifts: &HashMap<String, f64>,
    expected: Option<AminoAcid>,
) {
    println!("Chemical shifts:");
    let mut sorted_atoms: Vec<_> = shifts.keys().collect();
    sorted_atoms.sort();
    for atom in sorted_atoms {
        println!("  {:<6}: {:>7.2} ppm", atom, shifts[atom]);
    }

    println!("\nEvaluating probabilities...");
    let mut results: Vec<(AminoAcid, f64, usize)> = Vec::new();

    for (aa, model) in models {
        // Check which atoms from the spin system are available in the model
        let available_atoms: Vec<String> = shifts.keys()
            .filter(|atom| model.metadata.atoms.contains(atom))
            .cloned()
            .collect();

        if available_atoms.is_empty() {
            println!("  {}: SKIP (no matching atoms)", aa.three_letter());
            continue;
        }

        // Extract shifts for available atoms
        let mut shift_values: HashMap<String, f64> = HashMap::new();
        for atom in &available_atoms {
            shift_values.insert(atom.clone(), shifts[atom]);
        }

        // Evaluate probability (marginalized over available atoms)
        let prob = model.multivariate_kde.marginal_pdf(&shift_values);
        let log_prob = if prob > 0.0 { prob.ln() } else { f64::NEG_INFINITY };

        results.push((*aa, prob, available_atoms.len()));
        println!(
            "  {}: log_prob = {:>10.4}, prob = {:>12.6e} ({} atoms matched)",
            aa.three_letter(),
            log_prob,
            prob,
            available_atoms.len()
        );
    }

    // Sort by probability (descending)
    results.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());

    // Normalize to get probability distribution
    let total_prob: f64 = results.iter().map(|(_, p, _)| p).sum();
    let normalized: Vec<(AminoAcid, f64, f64, usize)> = results.iter()
        .map(|(aa, prob, n_atoms)| (*aa, *prob, prob / total_prob, *n_atoms))
        .collect();

    println!("\n=== PROBABILITY DISTRIBUTION (normalized) ===");
    println!("Not just argmax - all possibilities with their likelihoods:");

    // Show full distribution, highlighting expected
    for (aa, raw_prob, norm_prob, n_atoms) in &normalized {
        let marker = if Some(*aa) == expected { " ✓" } else { "" };
        let bar_width = (norm_prob * 50.0) as usize; // Scale to 50 chars max
        let bar = if bar_width > 0 { "█".repeat(bar_width) } else { "".to_string() };
        println!(
            "  {}: {:>6.2}% {} ({} atoms){}",
            aa.three_letter(),
            norm_prob * 100.0,
            bar,
            n_atoms,
            marker
        );
    }

    // Calculate entropy (uncertainty measure)
    let entropy: f64 = -normalized.iter()
        .filter(|(_, _, p, _)| *p > 0.0)
        .map(|(_, _, p, _)| p * p.ln())
        .sum::<f64>();

    // Max entropy for 20 amino acids = ln(20) ≈ 3.0
    let max_entropy = (normalized.len() as f64).ln();
    let certainty = 1.0 - (entropy / max_entropy);

    println!("\n=== UNCERTAINTY METRICS ===");
    println!("  Entropy:   {:.3} bits (lower = more certain)", entropy);
    println!("  Certainty: {:.1}% (confidence in prediction)", certainty * 100.0);

    if let Some(expected_aa) = expected {
        let expected_rank = normalized.iter()
            .position(|(aa, _, _, _)| *aa == expected_aa)
            .map(|i| i + 1);

        let expected_prob = normalized.iter()
            .find(|(aa, _, _, _)| *aa == expected_aa)
            .map(|(_, _, p, _)| p);

        println!("\n=== EVALUATION ===");
        if let Some(rank) = expected_rank {
            println!("  Expected {} ranked: #{}", expected_aa.three_letter(), rank);
            if let Some(prob) = expected_prob {
                println!("  Expected probability: {:.2}%", prob * 100.0);
            }
        }

        let top_aa = normalized.first().map(|(aa, _, _, _)| aa);
        let top_prob = normalized.first().map(|(_, _, p, _)| p);

        if top_aa == Some(&expected_aa) {
            println!("  ✓ CORRECT! Top prediction matches expected");
        } else {
            println!(
                "  ✗ Top prediction is {} ({:.2}%), not {}",
                top_aa.map(|a| a.three_letter()).unwrap_or("???"),
                top_prob.unwrap_or(&0.0) * 100.0,
                expected_aa.three_letter()
            );
        }
    }
}
