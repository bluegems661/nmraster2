#!/usr/bin/env rust-script
//! Train KDE models for all amino acids from BMRB chemical shift data
//!
//! This script:
//! 1. Loads chemical shift data from Parquet file
//! 2. Groups data by amino acid
//! 3. Trains univariate and multivariate KDE models
//! 4. Saves models to models/kde/ directory
//!
//! Usage:
//!     cargo run --bin train_kde_models -- <parquet_path> <output_dir>
//!     cargo run --bin train_kde_models -- data/bmrb/processed/chemical_shifts.parquet models/kde

use nmraster_core::AminoAcid;
use nmraster_statistics::bmrb::{ChemicalShiftEntry, ChemicalShiftStorage};
use nmraster_statistics::kde::{MultivariateKDE, UnivariateKDE, TrainedKDE};
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = env::args().collect();
    if args.len() != 3 {
        eprintln!("Usage: {} <parquet_path> <output_dir>", args[0]);
        eprintln!("Example: {} data/bmrb/processed/chemical_shifts.parquet models/kde", args[0]);
        std::process::exit(1);
    }

    let parquet_path = &args[1];
    let output_dir = &args[2];

    println!("Loading chemical shifts from {}...", parquet_path);
    let storage = ChemicalShiftStorage::new(parquet_path);
    let all_entries = storage.read_parquet()?;
    println!("  Loaded {} chemical shift entries", all_entries.len());

    // Create output directory
    fs::create_dir_all(output_dir)?;
    println!("Output directory: {}", output_dir);

    // Group entries by amino acid
    let mut entries_by_aa: HashMap<AminoAcid, Vec<ChemicalShiftEntry>> = HashMap::new();
    for entry in all_entries {
        // residue_type is already an AminoAcid
        entries_by_aa.entry(entry.residue_type).or_insert_with(Vec::new).push(entry);
    }

    println!("\nFound data for {} amino acids", entries_by_aa.len());
    for (aa, entries) in &entries_by_aa {
        println!("  {:?}: {} entries", aa, entries.len());
    }

    println!("\nTraining KDE models...");
    let mut trained_count = 0;
    let mut skipped_count = 0;

    for aa in AminoAcid::all() {
        let Some(entries) = entries_by_aa.get(aa) else {
            println!("  {:?}: SKIP (no data)", aa);
            skipped_count += 1;
            continue;
        };

        // Minimum samples required for reliable KDE
        const MIN_SAMPLES: usize = 20;
        if entries.len() < MIN_SAMPLES {
            println!("  {:?}: SKIP (only {} samples, need {})", aa, entries.len(), MIN_SAMPLES);
            skipped_count += 1;
            continue;
        }

        // Group chemical shifts by (bmrb_id, residue_seq_id) to align observations
        let mut residue_observations: HashMap<(String, i32), HashMap<String, f64>> = HashMap::new();
        for entry in entries {
            let key = (entry.bmrb_id.clone(), entry.residue_seq_id);
            residue_observations
                .entry(key)
                .or_insert_with(HashMap::new)
                .insert(entry.atom_name.to_string(), entry.shift_value);
        }

        // Extract aligned shifts for commonly observed atoms
        // Use backbone + sidechain atoms for comprehensive typing
        let backbone_atoms = vec![
            "H".to_string(),   // Backbone amide H
            "N".to_string(),   // Backbone amide N
            "CA".to_string(),  // Alpha carbon
            "CB".to_string(),  // Beta carbon (not in Gly)
            "C".to_string(),   // Carbonyl carbon
            "HA".to_string(),  // Alpha hydrogen
        ];

        // Build amino-acid-specific target atoms including all sidechain atoms
        let mut target_atoms = backbone_atoms.clone();
        for atom in aa.sidechain_atoms() {
            target_atoms.push(atom.to_string());
        }

        // Find which atoms are commonly observed for this amino acid
        let mut atom_counts: HashMap<String, usize> = HashMap::new();
        for (_key, obs) in &residue_observations {
            for atom in obs.keys() {
                *atom_counts.entry(atom.clone()).or_insert(0) += 1;
            }
        }

        // Select atoms with tiered frequency thresholds:
        // - Backbone atoms: 50% frequency required (strict)
        // - Sidechain carbons: 20% frequency required (relaxed, since these are often sparsely assigned)
        let min_backbone_freq = residue_observations.len() / 2;    // 50%
        let min_sidechain_freq = residue_observations.len() / 5;   // 20%

        let mut selected_atoms: Vec<String> = atom_counts.iter()
            .filter(|(atom, &count)| {
                if !target_atoms.contains(atom) {
                    // Also include HB protons if they appear frequently enough
                    if atom.starts_with("HB") {
                        return count >= min_backbone_freq;
                    }
                    return false;
                }
                // Use different thresholds based on atom type
                let is_backbone = backbone_atoms.contains(atom);
                let min_freq = if is_backbone { min_backbone_freq } else { min_sidechain_freq };
                count >= min_freq
            })
            .map(|(atom, _)| atom.clone())
            .collect();
        selected_atoms.sort(); // Consistent ordering

        if selected_atoms.is_empty() {
            println!("  {:?}: SKIP (no commonly observed atoms)", aa);
            skipped_count += 1;
            continue;
        }

        // Define required backbone atoms (must be present for alignment)
        // Note: Gly has HA2/HA3 instead of HA, so we only require H, N, CA, C
        let required_atoms: Vec<&str> = if *aa == AminoAcid::Gly {
            vec!["H", "N", "CA", "C"]  // Gly has no CB, and uses HA2/HA3
        } else if *aa == AminoAcid::Pro {
            vec!["N", "CA", "CB", "C", "HA"]  // Pro has no H
        } else {
            vec!["H", "N", "CA", "CB", "C", "HA"]
        };

        // First pass: find residues with all required backbone atoms
        let aligned_residues: Vec<&HashMap<String, f64>> = residue_observations
            .values()
            .filter(|obs| required_atoms.iter().all(|atom| obs.contains_key(*atom)))
            .collect();

        if aligned_residues.len() < MIN_SAMPLES {
            println!("  {:?}: SKIP (only {} residues with backbone atoms, need {})",
                     aa, aligned_residues.len(), MIN_SAMPLES);
            skipped_count += 1;
            continue;
        }

        // Second pass: determine which optional atoms (sidechains) to include
        // Include sidechain atoms that appear in at least 20% of the aligned residues
        let min_optional_coverage = aligned_residues.len() / 5;
        let mut final_atoms: Vec<String> = required_atoms.iter().map(|s| s.to_string()).collect();

        // Check each selected sidechain atom for coverage
        for atom in &selected_atoms {
            if required_atoms.contains(&atom.as_str()) {
                continue;  // Already included
            }
            let coverage = aligned_residues.iter()
                .filter(|obs| obs.contains_key(atom))
                .count();
            if coverage >= min_optional_coverage {
                final_atoms.push(atom.clone());
            }
        }
        final_atoms.sort();

        // Extract aligned observations - use NaN for missing optional atoms
        let mut aligned_shifts: HashMap<String, Vec<f64>> = HashMap::new();
        for atom in &final_atoms {
            aligned_shifts.insert(atom.clone(), Vec::new());
        }

        for obs in &aligned_residues {
            for atom in &final_atoms {
                let value = obs.get(atom).copied().unwrap_or(f64::NAN);
                aligned_shifts.get_mut(atom).unwrap().push(value);
            }
        }

        // For multivariate KDE, we need complete observations
        // Filter to residues where ALL final atoms are present
        let mut complete_shifts: HashMap<String, Vec<f64>> = HashMap::new();
        for atom in &final_atoms {
            complete_shifts.insert(atom.clone(), Vec::new());
        }

        for obs in &aligned_residues {
            if final_atoms.iter().all(|atom| obs.contains_key(atom)) {
                for atom in &final_atoms {
                    complete_shifts.get_mut(atom).unwrap().push(obs[atom]);
                }
            }
        }

        let n_complete = complete_shifts.values().next().map(|v| v.len()).unwrap_or(0);
        if n_complete < MIN_SAMPLES {
            // Fall back to backbone-only model
            final_atoms = required_atoms.iter().map(|s| s.to_string()).collect();
            final_atoms.sort();

            complete_shifts.clear();
            for atom in &final_atoms {
                complete_shifts.insert(atom.clone(), Vec::new());
            }

            for obs in &aligned_residues {
                for atom in &final_atoms {
                    complete_shifts.get_mut(atom).unwrap().push(obs[atom]);
                }
            }
        }

        let n_aligned = complete_shifts.values().next().map(|v| v.len()).unwrap_or(0);

        // Train univariate KDEs for each atom
        let mut univariate_kdes = HashMap::new();
        for (atom_name, shifts) in &complete_shifts {
            let kde = UnivariateKDE::train(shifts.clone());
            univariate_kdes.insert(atom_name.clone(), kde);
        }

        // Train multivariate KDE over complete observations
        let multivariate_kde = MultivariateKDE::train(complete_shifts.clone());

        // Create trained model using TrainedKDE::new()
        let model = TrainedKDE::new(
            *aa,
            univariate_kdes,
            multivariate_kde,
            "BMRB test set (15000, 15153, 15357)".to_string(),
        );

        // Save to file
        let filename = format!("{}.kde", aa.three_letter());
        let output_path = Path::new(output_dir).join(&filename);
        model.save(&output_path)?;

        // Count sidechain atoms included
        let included_sidechain: Vec<&String> = model.metadata.atoms.iter()
            .filter(|a| aa.sidechain_atoms().contains(&a.as_str()))
            .collect();

        let sidechain_info = if included_sidechain.is_empty() {
            String::new()
        } else {
            format!(" [+{} sidechain]", included_sidechain.len())
        };

        println!(
            "  {:?}: TRAINED ({} samples, {} atoms{}) -> {}",
            aa,
            model.metadata.n_samples,
            model.metadata.atoms.len(),
            sidechain_info,
            filename
        );
        trained_count += 1;
    }

    println!("\n=== Summary ===");
    println!("  Models trained: {}", trained_count);
    println!("  Skipped: {}", skipped_count);
    println!("  Output directory: {}", output_dir);
    println!("\nKDE models ready for use!");

    Ok(())
}
