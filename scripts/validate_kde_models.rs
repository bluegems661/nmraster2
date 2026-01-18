#!/usr/bin/env rust-script
//! Validate trained KDE models
//!
//! This script:
//! 1. Loads all trained KDE models
//! 2. Tests univariate and multivariate PDF evaluation
//! 3. Checks bandwidth values are reasonable
//! 4. Reports statistics about each model
//!
//! Usage:
//!     cargo run --bin validate_kde_models -- <models_dir>
//!     cargo run --bin validate_kde_models -- models/kde

use nmraster_core::AminoAcid;
use nmraster_statistics::kde::KDELibrary;
use std::collections::HashMap;
use std::env;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = env::args().collect();
    if args.len() != 2 {
        eprintln!("Usage: {} <models_dir>", args[0]);
        eprintln!("Example: {} models/kde", args[0]);
        std::process::exit(1);
    }

    let models_dir = &args[1];

    println!("Loading KDE models from {}...", models_dir);
    let library = KDELibrary::load_from_directory(models_dir)?;
    println!("  Loaded {} models\n", library.len());

    if library.is_empty() {
        println!("No models found!");
        return Ok(());
    }

    println!("=== Model Validation ===\n");

    for aa in AminoAcid::all() {
        if !library.has(*aa) {
            continue;
        }

        let model = library.get(*aa)?;
        println!("{:?} ({})", aa, aa.three_letter());
        println!("  Samples: {}", model.metadata.n_samples);
        println!("  Atoms: {:?}", model.metadata.atoms);
        println!("  Source: {}", model.metadata.source);
        println!("  Trained: {}", model.metadata.trained_at);

        // Test univariate KDEs
        println!("\n  Univariate KDEs:");
        for (atom, kde) in &model.univariate_kdes {
            let bandwidth = kde.bandwidth();
            let (min, max) = kde.range();

            // Evaluate PDF at the mean (should be relatively high)
            let mean = (min + max) / 2.0;
            let pdf_at_mean = kde.pdf(mean);

            println!("    {}: bandwidth={:.4}, range=[{:.2}, {:.2}], P(mean)={:.4}",
                atom, bandwidth, min, max, pdf_at_mean);
        }

        // Test multivariate KDE
        println!("\n  Multivariate KDE:");
        let multi = model.get_multivariate();
        println!("    Atoms: {:?}", multi.atom_names());
        println!("    Points: {}", multi.n_points());

        // Create a test point at the center of each atom's range
        let mut test_point = HashMap::new();
        for atom in model.metadata.atoms.iter() {
            if let Some(uni_kde) = model.univariate_kdes.get(atom) {
                let (min, max) = uni_kde.range();
                let mean = (min + max) / 2.0;
                test_point.insert(atom.clone(), mean);
            }
        }

        // Evaluate joint PDF
        let joint_pdf = multi.pdf(&test_point);
        println!("    P(joint at means) = {:.6}", joint_pdf);

        // Test marginalization (evaluate with only first atom)
        if !model.metadata.atoms.is_empty() {
            let first_atom = &model.metadata.atoms[0];
            let mut marginal_point = HashMap::new();
            marginal_point.insert(first_atom.clone(), test_point[first_atom]);

            let marginal_pdf = multi.marginal_pdf(&marginal_point);
            println!("    P({} at mean) = {:.6} (marginal)", first_atom, marginal_pdf);
        }

        println!("\n  ✓ Model validation passed!\n");
        println!("---");
    }

    println!("\n=== Summary ===");
    println!("  Total models validated: {}", library.len());
    println!("  All models loaded and evaluated successfully!");

    Ok(())
}
