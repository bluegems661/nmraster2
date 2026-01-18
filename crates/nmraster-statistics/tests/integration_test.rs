//! Integration test: BMRB → KDE → Probability Evaluation
//!
//! This test demonstrates the complete pipeline:
//! 1. Create synthetic BMRB data (simulating real chemical shifts)
//! 2. Train univariate and multivariate KDEs
//! 3. Evaluate probability densities
//! 4. Test marginalization over missing atoms
//! 5. Save and load trained models

use nmraster_core::AminoAcid;
use nmraster_statistics::bmrb::{ChemicalShiftEntry, ChemicalShiftStorage};
use nmraster_statistics::kde::{
    MultivariateKDE, TrainedKDE, UnivariateKDE, KDELibrary,
};
use std::collections::HashMap;
use tempfile::TempDir;

/// Create synthetic chemical shift data for testing
fn create_synthetic_ala_data() -> Vec<ChemicalShiftEntry> {
    use nmraster_core::AtomName;
    use nmraster_statistics::bmrb::Nucleus;

    // Typical ALA chemical shifts (from BMRB statistics)
    // H: ~8.0-8.5 ppm
    // N: ~120-125 ppm
    // CA: ~50-55 ppm
    // CB: ~15-20 ppm

    let mut entries = Vec::new();
    let n_samples = 50;

    for i in 0..n_samples {
        let base_h = 8.2;
        let base_n = 122.5;
        let base_ca = 52.0;
        let base_cb = 17.5;

        // Add some random variation
        let variation = (i as f64 / n_samples as f64 - 0.5) * 0.4;

        // H shift
        entries.push(ChemicalShiftEntry {
            bmrb_id: "15000".to_string(),
            residue_seq_id: i,
            residue_type: AminoAcid::Ala,
            atom_name: AtomName::parse("H"),
            atom_type: Nucleus::H,
            shift_value: base_h + variation,
            shift_error: None,
            ph: Some(7.0),
            temperature: Some(298.0),
            pressure: None,
            citation: None,
        });

        // N shift
        entries.push(ChemicalShiftEntry {
            bmrb_id: "15000".to_string(),
            residue_seq_id: i,
            residue_type: AminoAcid::Ala,
            atom_name: AtomName::parse("N"),
            atom_type: Nucleus::N,
            shift_value: base_n + variation * 5.0,
            shift_error: None,
            ph: Some(7.0),
            temperature: Some(298.0),
            pressure: None,
            citation: None,
        });

        // CA shift
        entries.push(ChemicalShiftEntry {
            bmrb_id: "15000".to_string(),
            residue_seq_id: i,
            residue_type: AminoAcid::Ala,
            atom_name: AtomName::parse("CA"),
            atom_type: Nucleus::C,
            shift_value: base_ca + variation * 3.0,
            shift_error: None,
            ph: Some(7.0),
            temperature: Some(298.0),
            pressure: None,
            citation: None,
        });

        // CB shift
        entries.push(ChemicalShiftEntry {
            bmrb_id: "15000".to_string(),
            residue_seq_id: i,
            residue_type: AminoAcid::Ala,
            atom_name: AtomName::parse("CB"),
            atom_type: Nucleus::C,
            shift_value: base_cb + variation * 2.0,
            shift_error: None,
            ph: Some(7.0),
            temperature: Some(298.0),
            pressure: None,
            citation: None,
        });
    }

    entries
}

#[test]
fn test_complete_pipeline() -> Result<(), Box<dyn std::error::Error>> {
    println!("\n=== Integration Test: BMRB → KDE → Evaluation ===\n");

    let temp_dir = TempDir::new()?;

    // Step 1: Create synthetic BMRB data
    println!("Step 1: Creating synthetic BMRB data (50 ALA residues)...");
    let entries = create_synthetic_ala_data();
    println!("  ✓ Created {} chemical shift entries", entries.len());

    // Step 2: Store in Parquet format
    println!("\nStep 2: Storing in Parquet format...");
    let storage_path = temp_dir.path().join("shifts.parquet");
    let storage = ChemicalShiftStorage::new(&storage_path);
    storage.write_parquet(&entries)?;
    println!("  ✓ Stored at {}", storage_path.display());

    // Step 3: Query data for KDE training
    println!("\nStep 3: Querying data for KDE training...");
    let h_shifts = storage.query(AminoAcid::Ala, "H")?;
    let n_shifts = storage.query(AminoAcid::Ala, "N")?;
    let ca_shifts = storage.query(AminoAcid::Ala, "CA")?;
    let cb_shifts = storage.query(AminoAcid::Ala, "CB")?;

    println!("  ✓ H:  {} values (range: {:.2} - {:.2} ppm)",
        h_shifts.len(),
        h_shifts.iter().copied().fold(f64::INFINITY, f64::min),
        h_shifts.iter().copied().fold(f64::NEG_INFINITY, f64::max),
    );
    println!("  ✓ N:  {} values (range: {:.2} - {:.2} ppm)",
        n_shifts.len(),
        n_shifts.iter().copied().fold(f64::INFINITY, f64::min),
        n_shifts.iter().copied().fold(f64::NEG_INFINITY, f64::max),
    );

    // Step 4: Train univariate KDEs
    println!("\nStep 4: Training univariate KDEs...");
    let h_kde = UnivariateKDE::train(h_shifts.clone());
    let n_kde = UnivariateKDE::train(n_shifts.clone());

    println!("  ✓ H KDE:  bandwidth = {:.4}", h_kde.bandwidth());
    println!("  ✓ N KDE:  bandwidth = {:.4}", n_kde.bandwidth());

    // Step 5: Evaluate univariate probabilities
    println!("\nStep 5: Evaluating univariate probabilities...");
    let h_test = 8.2;
    let n_test = 122.5;

    let p_h = h_kde.pdf(h_test);
    let p_n = n_kde.pdf(n_test);

    println!("  ✓ P(H = {:.1}) = {:.6}", h_test, p_h);
    println!("  ✓ P(N = {:.1}) = {:.6}", n_test, p_n);

    assert!(p_h > 0.0, "H probability should be positive");
    assert!(p_n > 0.0, "N probability should be positive");

    // Step 6: Train multivariate KDE
    println!("\nStep 6: Training multivariate KDE (H, N, CA, CB)...");
    let mut multi_data = HashMap::new();
    multi_data.insert("H".to_string(), h_shifts);
    multi_data.insert("N".to_string(), n_shifts);
    multi_data.insert("CA".to_string(), ca_shifts);
    multi_data.insert("CB".to_string(), cb_shifts);

    let multi_kde = MultivariateKDE::train(multi_data);

    println!("  ✓ Dimensions: {}", multi_kde.n_dimensions());
    println!("  ✓ Training points: {}", multi_kde.n_points());
    println!("  ✓ Atoms: {:?}", multi_kde.atom_names());
    println!("  ✓ Bandwidths: {:?}", multi_kde.bandwidths());

    // Step 7: Evaluate joint probability
    println!("\nStep 7: Evaluating joint probability P(H, N, CA, CB)...");
    let mut full_point = HashMap::new();
    full_point.insert("H".to_string(), 8.2);
    full_point.insert("N".to_string(), 122.5);
    full_point.insert("CA".to_string(), 52.0);
    full_point.insert("CB".to_string(), 17.5);

    let p_joint = multi_kde.pdf(&full_point);
    println!("  ✓ P(H=8.2, N=122.5, CA=52.0, CB=17.5) = {:.6e}", p_joint);

    assert!(p_joint > 0.0, "Joint probability should be positive");

    // Step 8: Test marginalization (missing atoms)
    println!("\nStep 8: Testing marginalization over missing atoms...");

    // Only observe H and N (CA, CB missing)
    let mut partial_point = HashMap::new();
    partial_point.insert("H".to_string(), 8.2);
    partial_point.insert("N".to_string(), 122.5);

    let p_marginal = multi_kde.marginal_pdf(&partial_point);
    println!("  ✓ P(H=8.2, N=122.5 | CA,CB missing) = {:.6e}", p_marginal);

    assert!(p_marginal > 0.0, "Marginal probability should be positive");
    // Marginal should be different from joint (integrated over CA, CB)
    assert_ne!(p_marginal, p_joint, "Marginal should differ from joint");

    // Step 9: Save and load trained model
    println!("\nStep 9: Testing model serialization...");
    let mut univariate_kdes = HashMap::new();
    univariate_kdes.insert("H".to_string(), h_kde);
    univariate_kdes.insert("N".to_string(), n_kde);

    let trained_model = TrainedKDE::new(
        AminoAcid::Ala,
        univariate_kdes,
        multi_kde,
        "Integration Test".to_string(),
    );

    let model_path = temp_dir.path().join("ALA.kde");
    trained_model.save(&model_path)?;
    println!("  ✓ Saved model to {}", model_path.display());

    let loaded_model = TrainedKDE::load(&model_path)?;
    println!("  ✓ Loaded model successfully");
    println!("  ✓ Amino acid: {:?}", loaded_model.metadata.amino_acid()?);
    println!("  ✓ Training samples: {}", loaded_model.metadata.n_samples);

    // Step 10: Test KDELibrary
    println!("\nStep 10: Testing KDELibrary...");
    let library = KDELibrary::load_from_directory(temp_dir.path())?;
    println!("  ✓ Library contains {} models", library.len());

    let ala_model = library.get(AminoAcid::Ala)?;
    println!("  ✓ Retrieved ALA model from library");

    // Verify it works
    let test_density = ala_model.get_multivariate().marginal_pdf(&partial_point);
    println!("  ✓ Evaluated probability: {:.6e}", test_density);

    assert_eq!(test_density, p_marginal, "Should match previous marginal calculation");

    println!("\n=== ✅ All integration tests passed! ===\n");

    Ok(())
}

#[test]
fn test_log_space_stability() {
    println!("\n=== Testing numerical stability (log-space) ===\n");

    // Create very peaked distribution (small bandwidth)
    let data = vec![8.0, 8.01, 8.02, 8.01, 8.0];
    let kde = UnivariateKDE::train(data);

    println!("Bandwidth: {:.6}", kde.bandwidth());

    // Test far from peak - regular PDF might underflow
    let far_point = 20.0;
    let pdf = kde.pdf(far_point);
    let log_pdf = kde.log_pdf(far_point);

    println!("At x = {:.1} (far from data):", far_point);
    println!("  pdf()     = {:.6e}", pdf);
    println!("  log_pdf() = {:.6}", log_pdf);

    // Log-space should handle this gracefully
    assert!(log_pdf.is_finite(), "Log PDF should be finite");
    if pdf > 0.0 {
        let recovered_log = pdf.ln();
        println!("  Verification: ln(pdf) = {:.6}", recovered_log);
        assert!((log_pdf - recovered_log).abs() < 1e-10, "Log PDF should match ln(pdf)");
    }

    println!("\n=== ✅ Numerical stability test passed! ===\n");
}
