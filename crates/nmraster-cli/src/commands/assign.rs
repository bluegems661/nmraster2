//! Assign command - main assignment workflow

use clap::Parser;
use std::collections::HashMap;
use std::path::PathBuf;
use tracing::{info, warn};

use crate::error::{CliError, CliResult};

use nmraster_core::{AminoAcid, AtomName, ExperimentId, Peak};
use nmraster_experiments::{ExperimentDefinition, load_experiment_from_path};
use nmraster_inference::annealing::{AnnealedAssignment, ToleranceSchedule};
use nmraster_inference::peak_graph::builder::{InitializationStrategy, PeakGraphBuilder};
use nmraster_inference::peak_graph::affinity::ToleranceSet;
use nmraster_inference::peak_graph::PeakGraph;
use nmraster_io::formats::{CCPNReader, NMRPipeReader, PeakFormat, SparkyReader};
use nmraster_io::nef::{NefFile, NefSaveframe, NefLoop};
use nmraster_statistics::typing::SpinSystemTyper;
use nmraster_statistics::kde::KDELibrary;
use nmraster_topology::AminoAcidTopology;

/// Assignment result containing position, confidence, and chemical shifts
#[derive(Debug, Clone)]
struct ResidueAssignment {
    position: usize,
    confidence: f64,
    shifts: HashMap<AtomName, f64>,
}

#[derive(Parser)]
pub struct AssignArgs {
    /// Protein sequence (FASTA format or plain text)
    #[arg(long)]
    pub sequence: PathBuf,

    /// Peak list files (multiple allowed)
    #[arg(long, num_args = 1..)]
    pub peaks: Vec<PathBuf>,

    /// Experiment definition files (TOML, one per peak list)
    #[arg(long, num_args = 1..)]
    pub experiments: Vec<PathBuf>,

    /// KDE model directory
    #[arg(long)]
    pub kde_models: PathBuf,

    /// Output NEF file
    #[arg(short, long)]
    pub output: PathBuf,

    /// Amino acid topology directory
    #[arg(long, default_value = "data/topologies")]
    pub topologies: PathBuf,

    /// Annealing schedule (default, fast, or tight)
    #[arg(long, default_value = "default")]
    pub schedule: String,

    /// Maximum belief propagation iterations per stage
    #[arg(long, default_value = "35")]
    pub max_bp_iterations: usize,

    /// Minimum confidence for assignment output (0.0-1.0)
    #[arg(long, default_value = "0.5")]
    pub min_confidence: f64,
}

pub fn execute(args: AssignArgs) -> CliResult<()> {
    info!("========================================");
    info!("NMrASTER - Backbone Resonance Assignment");
    info!("========================================");
    info!("");

    // Validate arguments
    validate_args(&args)?;

    // Step 1: Load sequence
    info!("[1/7] Loading protein sequence...");
    let sequence = load_sequence(&args.sequence)?;
    info!("  ✓ Sequence length: {} residues", sequence.len());
    info!("  ✓ Sequence: {}...", &sequence[..sequence.len().min(50)]);
    warn_consecutive_prolines(&sequence);

    // Step 2: Load topologies
    info!("[2/7] Loading amino acid topologies...");
    let topologies = load_topologies(&args.topologies)?;
    info!("  ✓ Loaded {} amino acid topologies", topologies.len());

    // Step 3: Load experiments
    info!("[3/7] Loading experiment definitions...");
    let experiments = load_experiments(&args.experiments)?;
    info!("  ✓ Loaded {} experiments", experiments.len());
    for (i, exp) in experiments.iter().enumerate() {
        info!("    - Experiment {}: {} ({}D)", i, exp.name, exp.dimensions.len());
    }

    // Step 4: Load peak lists
    info!("[4/7] Loading peak lists...");
    if args.peaks.len() != experiments.len() {
        return Err(CliError::InvalidArgument(format!(
            "Number of peak files ({}) must match number of experiment files ({})",
            args.peaks.len(),
            experiments.len()
        )));
    }

    let mut all_peaks = Vec::new();
    for (i, peak_file) in args.peaks.iter().enumerate() {
        let peaks = load_peak_list(peak_file, ExperimentId::new(i as u32))?;
        info!(
            "    - Experiment {}: {} peaks from {}",
            i,
            peaks.len(),
            peak_file.display()
        );
        all_peaks.extend(peaks);
    }
    info!("  ✓ Total peaks loaded: {}", all_peaks.len());

    // Step 5: Load KDE models
    info!("[5/7] Loading KDE models...");
    let typer = load_kde_models(&args.kde_models)?;
    info!("  ✓ KDE models loaded");

    // Step 6: Build peak graph and run annealing
    info!("[6/7] Running assignment with annealing...");
    let tolerance_schedule = parse_schedule(&args.schedule)?;
    info!("  ✓ Using {} tolerance schedule", args.schedule);

    let assignments = run_assignment(
        &sequence,
        &all_peaks,
        &typer,
        &tolerance_schedule,
        args.max_bp_iterations,
        &experiments,
    )?;

    info!("  ✓ Assignment complete");
    info!("    - Total assignments: {}", assignments.len());

    // Filter by confidence
    let filtered: Vec<_> = assignments
        .iter()
        .filter(|a| a.confidence >= args.min_confidence)
        .collect();
    info!(
        "    - High-confidence assignments (≥ {}): {}",
        args.min_confidence,
        filtered.len()
    );

    // Step 7: Write output NEF
    info!("[7/7] Writing output NEF file...");
    write_output_nef(&args.output, &sequence, &assignments)?;
    info!("  ✓ Wrote assignments to {}", args.output.display());

    info!("");
    info!("========================================");
    info!("✓ Assignment completed successfully!");
    info!("========================================");

    Ok(())
}

fn validate_args(args: &AssignArgs) -> CliResult<()> {
    if !args.sequence.exists() {
        return Err(CliError::FileNotFound(args.sequence.display().to_string()));
    }

    for peak_file in &args.peaks {
        if !peak_file.exists() {
            return Err(CliError::FileNotFound(peak_file.display().to_string()));
        }
    }

    for exp_file in &args.experiments {
        if !exp_file.exists() {
            return Err(CliError::FileNotFound(exp_file.display().to_string()));
        }
    }

    if !args.kde_models.exists() {
        return Err(CliError::FileNotFound(
            args.kde_models.display().to_string(),
        ));
    }

    if args.min_confidence < 0.0 || args.min_confidence > 1.0 {
        return Err(CliError::InvalidArgument(
            "Confidence threshold must be between 0.0 and 1.0".to_string(),
        ));
    }

    Ok(())
}

fn load_sequence(path: &PathBuf) -> CliResult<String> {
    let content = std::fs::read_to_string(path)?;

    // Check if FASTA format (starts with >)
    if content.trim().starts_with('>') {
        // Extract sequence lines (skip header lines starting with >)
        let sequence: String = content
            .lines()
            .filter(|line| !line.trim().starts_with('>'))
            .map(|line| line.trim())
            .collect();
        Ok(sequence.to_uppercase())
    } else {
        // Plain text sequence
        Ok(content
            .chars()
            .filter(|c| c.is_alphabetic())
            .collect::<String>()
            .to_uppercase())
    }
}

fn warn_consecutive_prolines(sequence: &str) {
    let mut runs = Vec::new();
    let mut run_start = None;

    for (idx, aa) in sequence.chars().enumerate() {
        let position = idx + 1; // 1-indexed
        if aa == 'P' {
            if run_start.is_none() {
                run_start = Some(position);
            }
        } else if let Some(start) = run_start.take() {
            if position - start >= 2 {
                runs.push((start, position - 1));
            }
        }
    }

    if let Some(start) = run_start {
        if sequence.len() + 1 - start >= 2 {
            runs.push((start, sequence.len()));
        }
    }

    if !runs.is_empty() {
        let ranges: Vec<String> = runs
            .into_iter()
            .map(|(start, end)| format!("{}-{}", start, end))
            .collect();
        warn!(
            "Consecutive prolines at positions {} cannot be assigned with HN-based experiments",
            ranges.join(", ")
        );
    }
}

fn load_topologies(
    _topology_dir: &PathBuf,
) -> CliResult<HashMap<AminoAcid, AminoAcidTopology>> {
    // TODO: Load topologies from directory
    // For now, return empty (not critical for basic assignment)
    Ok(HashMap::new())
}

fn load_experiments(paths: &[PathBuf]) -> CliResult<Vec<ExperimentDefinition>> {
    let mut experiments = Vec::new();

    for path in paths {
        let exp = load_experiment_from_path(path).map_err(|e| {
            CliError::Configuration(format!("Failed to load experiment {}: {}", path.display(), e))
        })?;
        experiments.push(exp);
    }

    Ok(experiments)
}

fn load_peak_list(path: &PathBuf, experiment_id: ExperimentId) -> CliResult<Vec<Peak>> {
    // Detect format
    let format = PeakFormat::from_extension(path)
        .or_else(|| {
            if let Ok(content) = std::fs::read_to_string(path) {
                PeakFormat::from_content(&content)
            } else {
                None
            }
        })
        .ok_or_else(|| {
            CliError::InvalidArgument(format!("Could not detect format of {}", path.display()))
        })?;

    // Read peak list
    let peak_list = match format {
        PeakFormat::Sparky => SparkyReader::read_file(path)?,
        PeakFormat::NMRPipe => NMRPipeReader::read_file(path)?,
        PeakFormat::CCPN => CCPNReader::read_file(path)?,
        PeakFormat::NEF => {
            let nef = NefFile::from_file(path)?;
            let peaks = nef.extract_peaks()?;
            return Ok(peaks);
        }
    };

    // Convert to Peak objects
    Ok(peak_list.to_peaks(experiment_id))
}

fn load_kde_models(kde_dir: &PathBuf) -> CliResult<SpinSystemTyper> {
    // Try to load KDE library from directory
    match KDELibrary::load_from_directory(kde_dir) {
        Ok(library) => {
            info!("    - Loaded KDE models for {} amino acids", library.len());
            Ok(SpinSystemTyper::new(library))
        }
        Err(e) => {
            warn!("Could not load KDE models: {}", e);
            warn!("Using empty KDE library (uniform typing distribution)");
            warn!("Run 'nmraster train-kde' to generate KDE models");

            // Return typer with empty library (will use uniform priors)
            Ok(SpinSystemTyper::new(KDELibrary::new()))
        }
    }
}

fn parse_schedule(name: &str) -> CliResult<ToleranceSchedule> {
    match name.to_lowercase().as_str() {
        "default" => Ok(ToleranceSchedule::default_nmr()),
        "fast" => Ok(ToleranceSchedule::fast()),
        "tight" => Ok(ToleranceSchedule::single_tight()),
        _ => Err(CliError::InvalidArgument(format!(
            "Unknown schedule: {}. Use 'default', 'fast', or 'tight'",
            name
        ))),
    }
}

/// Group peaks by experiment using the actual experiment names from definitions
fn group_peaks_by_experiment_with_names(
    peaks: &[Peak],
    experiments: &[ExperimentDefinition],
) -> HashMap<String, Vec<Peak>> {
    let mut grouped: HashMap<String, Vec<Peak>> = HashMap::new();

    for peak in peaks {
        // Map ExperimentId (which is just an index) to the actual experiment name
        let exp_index = peak.experiment_id.0 as usize;
        let exp_name = if exp_index < experiments.len() {
            experiments[exp_index].name.clone()
        } else {
            // Fallback to generic name if index out of bounds
            format!("experiment_{}", peak.experiment_id.0)
        };

        grouped.entry(exp_name).or_insert_with(Vec::new).push(peak.clone());
    }

    grouped
}

/// Compute amino acid counts from sequence string
fn compute_sequence_counts(sequence: &str) -> CliResult<HashMap<AminoAcid, usize>> {
    let mut counts = HashMap::new();

    for ch in sequence.chars() {
        if let Some(aa) = amino_acid_from_char(ch) {
            *counts.entry(aa).or_insert(0) += 1;
        } else if !ch.is_whitespace() {
            return Err(CliError::InvalidArgument(format!(
                "Invalid amino acid code in sequence: '{}'",
                ch
            )));
        }
    }

    Ok(counts)
}

/// Convert single-letter code to AminoAcid enum
fn amino_acid_from_char(ch: char) -> Option<AminoAcid> {
    match ch.to_ascii_uppercase() {
        'A' => Some(AminoAcid::Ala),
        'C' => Some(AminoAcid::Cys),
        'D' => Some(AminoAcid::Asp),
        'E' => Some(AminoAcid::Glu),
        'F' => Some(AminoAcid::Phe),
        'G' => Some(AminoAcid::Gly),
        'H' => Some(AminoAcid::His),
        'I' => Some(AminoAcid::Ile),
        'K' => Some(AminoAcid::Lys),
        'L' => Some(AminoAcid::Leu),
        'M' => Some(AminoAcid::Met),
        'N' => Some(AminoAcid::Asn),
        'P' => Some(AminoAcid::Pro),
        'Q' => Some(AminoAcid::Gln),
        'R' => Some(AminoAcid::Arg),
        'S' => Some(AminoAcid::Ser),
        'T' => Some(AminoAcid::Thr),
        'V' => Some(AminoAcid::Val),
        'W' => Some(AminoAcid::Trp),
        'Y' => Some(AminoAcid::Tyr),
        _ => None,
    }
}

/// Create minimal experiment definitions for PeakGraphBuilder
/// This is a temporary workaround until we wire full experiment metadata
fn create_minimal_experiments(
    experiment_names: &[String],
    _experiments: &[ExperimentDefinition],
) -> HashMap<String, ExperimentDefinition> {
    let mut exp_map = HashMap::new();

    for (i, exp_name) in experiment_names.iter().enumerate() {
        // Use experiment name from definition if available
        if i < _experiments.len() {
            exp_map.insert(exp_name.clone(), _experiments[i].clone());
        }
    }

    exp_map
}

fn run_assignment(
    sequence: &str,
    peaks: &[Peak],
    typer: &SpinSystemTyper,
    schedule: &ToleranceSchedule,
    max_iterations: usize,
    loaded_experiments: &[ExperimentDefinition],
) -> CliResult<Vec<ResidueAssignment>> {
    info!("    Building peak graph from {} peaks...", peaks.len());

    // Step 1: Group peaks by experiment using the loaded experiment names
    let peaks_by_experiment = group_peaks_by_experiment_with_names(peaks, loaded_experiments);

    info!("    - Found {} experiments", peaks_by_experiment.len());

    // Step 2: Create experiment definitions map using actual names
    let experiments: HashMap<String, ExperimentDefinition> = loaded_experiments
        .iter()
        .map(|exp| (exp.name.clone(), exp.clone()))
        .collect();

    // Step 3: Build PeakGraph using ConnectedComponents strategy
    let builder = PeakGraphBuilder::new()
        .with_strategy(InitializationStrategy::ConnectedComponents)
        .with_tolerance(ToleranceSet::loose())
        .with_typer(typer.clone());

    let peak_graph = builder
        .build(peaks_by_experiment, &experiments, sequence)
        .map_err(|e| CliError::AssignmentFailed(format!("Failed to build peak graph: {}", e)))?;

    info!("    - Created peak graph with {} clusters", peak_graph.clusters.len());

    // Step 4: Run annealed assignment
    let mut annealer = AnnealedAssignment::new(peak_graph.clone(), schedule.clone(), typer.clone())
        .with_max_bp_iterations(max_iterations)
        .with_min_confidence(0.0); // We'll filter later

    let result = annealer
        .run()
        .map_err(|e| CliError::AssignmentFailed(format!("Annealing failed: {}", e)))?;

    info!("    - Annealing completed: {} stages", result.stages.len());
    info!("    - Final assignments: {} clusters assigned", result.final_assignments.len());
    info!("    - All stages converged: {}", result.all_converged);

    // Step 5: Convert cluster assignments to full assignment data with shifts
    // Build position -> cluster_id map for looking up i+1 clusters
    let mut position_to_cluster: HashMap<i32, nmraster_inference::peak_graph::types::ClusterId> = HashMap::new();
    for (cluster_id, residue_id) in result.final_assignments.iter() {
        position_to_cluster.insert(residue_id.0, *cluster_id);
    }

    let mut raw_assignments: Vec<ResidueAssignment> = Vec::new();

    for (cluster_id, residue_id) in result.final_assignments.iter() {
        // Get confidence from marginals
        use nmraster_inference::factor_graph::message::Message;
        let confidence = result
            .final_marginals
            .get(cluster_id)
            .and_then(|marginal: &Message| marginal.prob(*residue_id))
            .unwrap_or(0.0);

        // Build shifts from multiple sources:
        // 1. Intra shifts from this cluster (assigned to position i)
        // 2. Inter shifts from cluster at position i+1 (which sees i as its i-1)
        let mut shifts = HashMap::new();

        if let Some(cluster) = peak_graph.clusters.get(cluster_id) {
            // Add intra shifts (from this residue's own spin system)
            for (atom_name, consensus_shift) in &cluster.intra_shifts {
                shifts.insert(atom_name.clone(), consensus_shift.value);
            }

            // Fall back to inferred_shifts ONLY for H and N (which are always intra)
            // Don't fall back for carbons - inferred_shifts mixes intra and inter carbon values
            for (atom_name, consensus_shift) in &cluster.inferred_shifts {
                let atom_str = atom_name.to_string();
                if atom_str == "H" || atom_str == "N" {
                    shifts.entry(atom_name.clone()).or_insert(consensus_shift.value);
                }
            }
        }

        // Also get inter shifts from cluster assigned to i+1 (they report i as i-1)
        let next_position = residue_id.0 + 1;
        if let Some(next_cluster_id) = position_to_cluster.get(&next_position) {
            if let Some(next_cluster) = peak_graph.clusters.get(next_cluster_id) {
                // Add inter shifts from i+1 cluster (these are from residue i)
                for (atom_name, consensus_shift) in &next_cluster.inter_shifts {
                    // Only add if we don't already have this atom from intra
                    // (intra takes precedence as it's from the direct observation)
                    shifts.entry(atom_name.clone()).or_insert(consensus_shift.value);
                }
            }
        }

        raw_assignments.push(ResidueAssignment {
            position: residue_id.0 as usize,
            confidence,
            shifts,
        });
    }

    // Note: No post-hoc dedupe needed. The Hungarian algorithm in extract_final_assignment
    // already guarantees globally optimal 1-to-1 assignments (each position assigned at most once).

    // Step 6: Handle prolines - they have no NH so no cluster, but we can infer shifts
    // from the inter_shifts of their successor residue (i+1 sees proline as i-1)
    let assigned_positions: std::collections::HashSet<usize> = raw_assignments.iter()
        .map(|a| a.position)
        .collect();

    for (pos_idx, aa_char) in sequence.chars().enumerate() {
        let position = pos_idx + 1; // 1-indexed

        // Check if this is a proline (P) that wasn't assigned
        if aa_char == 'P' && !assigned_positions.contains(&position) {
            // Look for cluster assigned to position i+1
            let next_position = position as i32 + 1;
            if let Some(next_cluster_id) = position_to_cluster.get(&next_position) {
                if let Some(next_cluster) = peak_graph.clusters.get(next_cluster_id) {
                    // Create proline assignment from inter_shifts of successor
                    let mut shifts = HashMap::new();

                    // The inter_shifts of position i+1 are the shifts of proline (position i)
                    for (atom_name, consensus_shift) in &next_cluster.inter_shifts {
                        shifts.insert(atom_name.clone(), consensus_shift.value);
                    }

                    if !shifts.is_empty() {
                        info!("    - Inferred proline at position {} from successor's inter shifts", position);
                        raw_assignments.push(ResidueAssignment {
                            position,
                            confidence: 0.5, // Medium confidence for inferred prolines
                            shifts,
                        });
                    }
                }
            }
        }
    }

    Ok(raw_assignments)
}

fn write_output_nef(
    path: &PathBuf,
    sequence: &str,
    assignments: &[ResidueAssignment],
) -> CliResult<()> {
    let mut nef = NefFile::new("nmraster_assignment".to_string());

    // Add molecular system with sequence
    let mut mol_system = NefSaveframe::new(
        "nef_molecular_system".to_string(),
        "nef_molecular_system".to_string(),
    );
    mol_system.add_tag(
        "_nef_molecular_system.sf_category".to_string(),
        "nef_molecular_system".to_string(),
    );
    mol_system.add_tag(
        "_nef_molecular_system.sf_framecode".to_string(),
        "nef_molecular_system".to_string(),
    );

    // Add sequence loop
    let mut seq_loop = NefLoop::new(vec![
        "_nef_sequence.index".to_string(),
        "_nef_sequence.chain_code".to_string(),
        "_nef_sequence.sequence_code".to_string(),
        "_nef_sequence.residue_name".to_string(),
        "_nef_sequence.linking".to_string(),
        "_nef_sequence.residue_variant".to_string(),
    ]);

    for (i, ch) in sequence.chars().enumerate() {
        if let Some(aa) = amino_acid_from_char(ch) {
            let three_letter = amino_acid_to_three_letter(aa);
            let linking = if i == 0 {
                "start"
            } else if i == sequence.len() - 1 {
                "end"
            } else {
                "middle"
            };

            seq_loop.add_row(vec![
                (i + 1).to_string(),           // index
                "A".to_string(),                // chain_code
                (i + 1).to_string(),           // sequence_code
                three_letter.to_string(),      // residue_name
                linking.to_string(),           // linking
                ".".to_string(),               // residue_variant
            ]);
        }
    }

    mol_system.add_loop(seq_loop);
    nef.saveframes.push(mol_system);

    // Add chemical shift list with assignments
    if !assignments.is_empty() {
        let mut shift_list = NefSaveframe::new(
            "nef_chemical_shift_list_nmraster".to_string(),
            "nef_chemical_shift_list".to_string(),
        );
        shift_list.add_tag(
            "_nef_chemical_shift_list.sf_category".to_string(),
            "nef_chemical_shift_list".to_string(),
        );
        shift_list.add_tag(
            "_nef_chemical_shift_list.sf_framecode".to_string(),
            "nef_chemical_shift_list_nmraster".to_string(),
        );

        let mut shift_loop = NefLoop::new(vec![
            "_nef_chemical_shift.chain_code".to_string(),
            "_nef_chemical_shift.sequence_code".to_string(),
            "_nef_chemical_shift.residue_name".to_string(),
            "_nef_chemical_shift.atom_name".to_string(),
            "_nef_chemical_shift.value".to_string(),
            "_nef_chemical_shift.value_uncertainty".to_string(),
            "_nef_chemical_shift.element".to_string(),
            "_nef_chemical_shift.isotope_number".to_string(),
        ]);

        // Add shifts for each assigned position
        for assignment in assignments {
            let position = assignment.position;
            if position > 0 && position <= sequence.len() {
                let ch = sequence.chars().nth(position - 1).unwrap_or('X');
                if let Some(aa) = amino_acid_from_char(ch) {
                    let three_letter = amino_acid_to_three_letter(aa);
                    let uncertainty = format!("{:.3}", 1.0 - assignment.confidence);

                    // Add all observed shifts for this residue
                    for (atom_name, &shift_value) in &assignment.shifts {
                        let (element, isotope) = atom_name_to_element_isotope(atom_name);

                        shift_loop.add_row(vec![
                            "A".to_string(),                          // chain_code
                            position.to_string(),                     // sequence_code
                            three_letter.to_string(),                 // residue_name
                            atom_name.to_string(),                    // atom_name
                            format!("{:.3}", shift_value),            // value
                            uncertainty.clone(),                      // uncertainty
                            element.to_string(),                      // element
                            isotope.to_string(),                      // isotope_number
                        ]);
                    }
                }
            }
        }

        shift_list.add_loop(shift_loop);
        nef.saveframes.push(shift_list);
    }

    nmraster_io::nef::NefWriter::write_file(&nef, path)?;

    Ok(())
}

/// Map atom name to element and isotope number
fn atom_name_to_element_isotope(atom_name: &AtomName) -> (&'static str, &'static str) {
    let name_str = atom_name.to_string();
    match name_str.as_str() {
        "H" | "HN" | "HA" | "HB" | "HB2" | "HB3" | "HG" | "HG2" | "HG3" | "HD" | "HD2" | "HD3" | "HE" | "HE2" | "HE3" => ("H", "1"),
        "N" | "NE" | "NZ" | "ND1" | "ND2" | "NE1" | "NE2" | "NH1" | "NH2" => ("N", "15"),
        "C" | "CA" | "CB" | "CG" | "CG1" | "CG2" | "CD" | "CD1" | "CD2" | "CE" | "CE1" | "CE2" | "CE3" | "CZ" | "CZ2" | "CZ3" | "CH2" | "CO" => ("C", "13"),
        _ => {
            // Infer from first character
            if name_str.starts_with('H') {
                ("H", "1")
            } else if name_str.starts_with('N') {
                ("N", "15")
            } else if name_str.starts_with('C') {
                ("C", "13")
            } else {
                ("?", "?")
            }
        }
    }
}

/// Convert AminoAcid enum to three-letter code
fn amino_acid_to_three_letter(aa: AminoAcid) -> &'static str {
    match aa {
        AminoAcid::Ala => "ALA",
        AminoAcid::Cys => "CYS",
        AminoAcid::Asp => "ASP",
        AminoAcid::Glu => "GLU",
        AminoAcid::Phe => "PHE",
        AminoAcid::Gly => "GLY",
        AminoAcid::His => "HIS",
        AminoAcid::Ile => "ILE",
        AminoAcid::Lys => "LYS",
        AminoAcid::Leu => "LEU",
        AminoAcid::Met => "MET",
        AminoAcid::Asn => "ASN",
        AminoAcid::Pro => "PRO",
        AminoAcid::Gln => "GLN",
        AminoAcid::Arg => "ARG",
        AminoAcid::Ser => "SER",
        AminoAcid::Thr => "THR",
        AminoAcid::Val => "VAL",
        AminoAcid::Trp => "TRP",
        AminoAcid::Tyr => "TYR",
    }
}
