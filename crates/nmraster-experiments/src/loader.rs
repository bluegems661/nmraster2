//! TOML loader for experiment definitions

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use serde::Deserialize;

use nmraster_core::AtomName;

use crate::definition::{
    AminoAcidFilter, DimensionDescriptor, ExperimentDefinition, MagnetizationStep, SignPattern,
};
use crate::error::{ExperimentError, ExperimentResult};
use crate::types::{AtomSelector, LabelingScheme, Nucleus, ResidueOffset, TransferType};

// ==================== TOML Deserialization Structs ====================

/// Raw TOML structure for experiment metadata
#[derive(Debug, Deserialize)]
struct TomlExperiment {
    name: String,
    full_name: Option<String>,
    minimum_labeling: Option<String>,
}

/// Raw TOML structure for atom selection
#[derive(Debug, Deserialize)]
#[serde(untagged)]
enum TomlAtomSelection {
    Specific { specific: Vec<String> },
    ByElement { element: String },
    Pattern { pattern: String },
}

/// Raw TOML structure for residue offset
#[derive(Debug, Deserialize)]
#[serde(untagged)]
enum TomlResidueOffset {
    Simple(String),
    Both { both: TomlBothOffset },
}

#[derive(Debug, Deserialize)]
struct TomlBothOffset {
    intra_weight: f64,
}

/// Raw TOML structure for dimension descriptor
#[derive(Debug, Deserialize)]
struct TomlDimension {
    index: usize,
    nucleus: String,
    #[serde(default = "default_isotope")]
    isotope: Option<u8>,
    atom_selection: TomlAtomSelection,
    residue_offset: TomlResidueOffset,
    #[serde(default)]
    transfer_type: Option<String>,
}

fn default_isotope() -> Option<u8> {
    None
}

/// Raw TOML structure for sign pattern
#[derive(Debug, Deserialize)]
struct TomlSignPattern {
    dimension: usize,
    positive: Vec<String>,
    negative: Vec<String>,
}

/// Raw TOML structure for amino acid filter
#[derive(Debug, Deserialize)]
struct TomlAminoAcidFilter {
    included: Option<Vec<String>>,
    excluded: Option<Vec<String>>,
}

/// Raw TOML structure for magnetization pathway
#[derive(Debug, Deserialize)]
struct TomlMagnetizationPathway {
    steps: Vec<String>,
}

/// Complete TOML structure for experiment file
#[derive(Debug, Deserialize)]
struct TomlExperimentFile {
    experiment: TomlExperiment,
    #[serde(default)]
    dimensions: Vec<TomlDimension>,
    sign_pattern: Option<TomlSignPattern>,
    amino_acid_filter: Option<TomlAminoAcidFilter>,
    magnetization_pathway: Option<TomlMagnetizationPathway>,
}

// ==================== Conversion Functions ====================

/// Parse nucleus from string
fn parse_nucleus(s: &str) -> ExperimentResult<Nucleus> {
    match s.to_uppercase().as_str() {
        "H" | "1H" => Ok(Nucleus::H),
        "C" | "13C" => Ok(Nucleus::C),
        "N" | "15N" => Ok(Nucleus::N),
        other => Err(ExperimentError::InvalidNucleus(other.to_string())),
    }
}

/// Parse transfer type from string
fn parse_transfer_type(s: &str) -> ExperimentResult<TransferType> {
    match s.to_lowercase().as_str() {
        "onebond" | "1j" => Ok(TransferType::OneBond),
        "twobond" | "2j" => Ok(TransferType::TwoBond),
        "relay" => Ok(TransferType::Relay),
        "tocsy" => Ok(TransferType::TOCSY),
        "noe" => Ok(TransferType::NOE),
        other => Err(ExperimentError::InvalidTransferType(other.to_string())),
    }
}

/// Parse labeling scheme from string
fn parse_labeling_scheme(s: &str) -> ExperimentResult<LabelingScheme> {
    match s.to_uppercase().as_str() {
        "NATURAL" => Ok(LabelingScheme::Natural),
        "N15" | "15N" => Ok(LabelingScheme::N15),
        "C13" | "13C" => Ok(LabelingScheme::C13),
        "N15C13" | "15N13C" | "DOUBLE" => Ok(LabelingScheme::N15C13),
        "DEUTERATED" | "2H" => Ok(LabelingScheme::Deuterated),
        "TRIPLE" | "TRIPLELABEL" => Ok(LabelingScheme::TripleLabel),
        other => Err(ExperimentError::InvalidLabelingScheme(other.to_string())),
    }
}

/// Convert TOML atom selection to AtomSelector
fn convert_atom_selection(toml: &TomlAtomSelection) -> AtomSelector {
    match toml {
        TomlAtomSelection::Specific { specific } => {
            AtomSelector::Specific(specific.iter().map(|s| AtomName::parse(s)).collect())
        }
        TomlAtomSelection::ByElement { element } => {
            let elem = match element.to_uppercase().as_str() {
                "H" => nmraster_topology::Element::H,
                "C" => nmraster_topology::Element::C,
                "N" => nmraster_topology::Element::N,
                "O" => nmraster_topology::Element::O,
                "S" => nmraster_topology::Element::S,
                _ => nmraster_topology::Element::C, // Default to carbon
            };
            AtomSelector::ByElement(elem)
        }
        TomlAtomSelection::Pattern { pattern } => AtomSelector::Pattern(pattern.clone()),
    }
}

/// Convert TOML residue offset to ResidueOffset
fn convert_residue_offset(toml: &TomlResidueOffset) -> ExperimentResult<ResidueOffset> {
    match toml {
        TomlResidueOffset::Simple(s) => match s.to_lowercase().as_str() {
            "intra" => Ok(ResidueOffset::Intra),
            "inter" => Ok(ResidueOffset::Inter(-1)),
            other => Err(ExperimentError::InvalidResidueOffset(other.to_string())),
        },
        TomlResidueOffset::Both { both } => Ok(ResidueOffset::Both {
            intra_weight: both.intra_weight,
        }),
    }
}

/// Convert TOML dimension to DimensionDescriptor
fn convert_dimension(toml: &TomlDimension) -> ExperimentResult<DimensionDescriptor> {
    let nucleus = parse_nucleus(&toml.nucleus)?;
    let atom_selection = convert_atom_selection(&toml.atom_selection);
    let residue_offset = convert_residue_offset(&toml.residue_offset)?;

    let mut dim = DimensionDescriptor::new(toml.index, nucleus, atom_selection, residue_offset);

    if let Some(isotope) = toml.isotope {
        dim.isotope = isotope;
    }

    if let Some(ref transfer) = toml.transfer_type {
        dim.transfer_type = parse_transfer_type(transfer)?;
    }

    Ok(dim)
}

/// Convert TOML sign pattern to SignPattern
fn convert_sign_pattern(toml: &TomlSignPattern) -> SignPattern {
    SignPattern::new(
        toml.dimension,
        toml.positive.iter().map(|s| AtomName::parse(s)).collect(),
        toml.negative.iter().map(|s| AtomName::parse(s)).collect(),
    )
}

/// Convert TOML amino acid filter to AminoAcidFilter
fn convert_amino_acid_filter(
    toml: &TomlAminoAcidFilter,
) -> ExperimentResult<AminoAcidFilter> {
    use nmraster_core::AminoAcid;

    let included = if let Some(ref inc) = toml.included {
        let mut set = std::collections::HashSet::new();
        for s in inc {
            if let Ok(aa) = AminoAcid::from_one_letter(s.chars().next().unwrap_or(' ')) {
                set.insert(aa);
            } else if s.len() == 3 {
                // Try three-letter code
                for aa in AminoAcid::all() {
                    if aa.three_letter().eq_ignore_ascii_case(s) {
                        set.insert(*aa);
                        break;
                    }
                }
            }
        }
        Some(set)
    } else {
        None
    };

    let excluded = if let Some(ref exc) = toml.excluded {
        let mut set = std::collections::HashSet::new();
        for s in exc {
            if let Ok(aa) = AminoAcid::from_one_letter(s.chars().next().unwrap_or(' ')) {
                set.insert(aa);
            } else if s.len() == 3 {
                for aa in AminoAcid::all() {
                    if aa.three_letter().eq_ignore_ascii_case(s) {
                        set.insert(*aa);
                        break;
                    }
                }
            }
        }
        Some(set)
    } else {
        None
    };

    Ok(AminoAcidFilter { included, excluded })
}

/// Convert TOML magnetization pathway to Vec<MagnetizationStep>
fn convert_magnetization_pathway(toml: &TomlMagnetizationPathway) -> Vec<MagnetizationStep> {
    toml.steps
        .iter()
        .map(|s| MagnetizationStep::new(AtomName::parse(s)))
        .collect()
}

/// Convert complete TOML file to ExperimentDefinition
fn convert_experiment(toml: TomlExperimentFile) -> ExperimentResult<ExperimentDefinition> {
    let mut dimensions = Vec::new();
    for dim_toml in &toml.dimensions {
        dimensions.push(convert_dimension(dim_toml)?);
    }

    let mut exp = ExperimentDefinition::new(&toml.experiment.name, dimensions);

    if let Some(ref full_name) = toml.experiment.full_name {
        exp = exp.with_full_name(full_name);
    }

    if let Some(ref labeling) = toml.experiment.minimum_labeling {
        exp = exp.with_labeling(parse_labeling_scheme(labeling)?);
    }

    if let Some(ref sign_pattern) = toml.sign_pattern {
        exp = exp.with_sign_pattern(convert_sign_pattern(sign_pattern));
    }

    if let Some(ref aa_filter) = toml.amino_acid_filter {
        exp = exp.with_filter(convert_amino_acid_filter(aa_filter)?);
    }

    if let Some(ref pathway) = toml.magnetization_pathway {
        exp = exp.with_pathway(convert_magnetization_pathway(pathway));
    }

    Ok(exp)
}

// ==================== Public API ====================

/// Load an experiment definition from a TOML string
pub fn load_experiment_from_str(toml_str: &str) -> ExperimentResult<ExperimentDefinition> {
    let toml: TomlExperimentFile = toml::from_str(toml_str)?;
    convert_experiment(toml)
}

/// Load an experiment definition from a file path
pub fn load_experiment_from_path(path: impl AsRef<Path>) -> ExperimentResult<ExperimentDefinition> {
    let content = fs::read_to_string(path)?;
    load_experiment_from_str(&content)
}

/// Load an experiment by name from a directory
///
/// Expects files named like "hnca.toml", "hncacb.toml", etc.
pub fn load_experiment(
    name: &str,
    data_dir: impl AsRef<Path>,
) -> ExperimentResult<ExperimentDefinition> {
    let filename = format!("{}.toml", name.to_lowercase());
    let path = data_dir.as_ref().join(&filename);

    if !path.exists() {
        return Err(ExperimentError::NotFound(name.to_string()));
    }

    load_experiment_from_path(path)
}

/// Load all experiments from a directory
pub fn load_all_experiments(
    data_dir: impl AsRef<Path>,
) -> ExperimentResult<HashMap<String, ExperimentDefinition>> {
    let mut experiments = HashMap::new();
    let dir = data_dir.as_ref();

    if !dir.exists() {
        return Ok(experiments);
    }

    for entry in fs::read_dir(dir)? {
        let entry = entry?;
        let path = entry.path();

        if path.extension().is_some_and(|ext| ext == "toml") {
            let exp = load_experiment_from_path(&path)?;
            experiments.insert(exp.name.clone(), exp);
        }
    }

    Ok(experiments)
}

#[cfg(test)]
mod tests {
    use super::*;

    const HNCA_TOML: &str = r#"
[experiment]
name = "HNCA"
full_name = "3D HNCA"
minimum_labeling = "N15C13"

[[dimensions]]
index = 0
nucleus = "H"
isotope = 1
atom_selection = { specific = ["H"] }
residue_offset = "intra"
transfer_type = "onebond"

[[dimensions]]
index = 1
nucleus = "N"
isotope = 15
atom_selection = { specific = ["N"] }
residue_offset = "intra"
transfer_type = "onebond"

[[dimensions]]
index = 2
nucleus = "C"
isotope = 13
atom_selection = { specific = ["CA"] }
residue_offset = { both = { intra_weight = 0.7 } }
transfer_type = "relay"

[magnetization_pathway]
steps = ["H", "N", "CA", "N", "H"]
"#;

    const HNCACB_TOML: &str = r#"
[experiment]
name = "HNCACB"
full_name = "3D HNCACB / CBCANH"
minimum_labeling = "N15C13"

[[dimensions]]
index = 0
nucleus = "H"
atom_selection = { specific = ["H"] }
residue_offset = "intra"

[[dimensions]]
index = 1
nucleus = "N"
atom_selection = { specific = ["N"] }
residue_offset = "intra"

[[dimensions]]
index = 2
nucleus = "C"
atom_selection = { specific = ["CA", "CB"] }
residue_offset = { both = { intra_weight = 0.6 } }

[sign_pattern]
dimension = 2
positive = ["CA"]
negative = ["CB"]
"#;

    #[test]
    fn test_parse_nucleus() {
        assert_eq!(parse_nucleus("H").unwrap(), Nucleus::H);
        assert_eq!(parse_nucleus("1H").unwrap(), Nucleus::H);
        assert_eq!(parse_nucleus("C").unwrap(), Nucleus::C);
        assert_eq!(parse_nucleus("13C").unwrap(), Nucleus::C);
        assert_eq!(parse_nucleus("N").unwrap(), Nucleus::N);
        assert_eq!(parse_nucleus("15N").unwrap(), Nucleus::N);
        assert!(parse_nucleus("X").is_err());
    }

    #[test]
    fn test_parse_transfer_type() {
        assert_eq!(parse_transfer_type("onebond").unwrap(), TransferType::OneBond);
        assert_eq!(parse_transfer_type("1j").unwrap(), TransferType::OneBond);
        assert_eq!(parse_transfer_type("relay").unwrap(), TransferType::Relay);
        assert_eq!(parse_transfer_type("tocsy").unwrap(), TransferType::TOCSY);
        assert!(parse_transfer_type("invalid").is_err());
    }

    #[test]
    fn test_parse_labeling_scheme() {
        assert_eq!(parse_labeling_scheme("N15C13").unwrap(), LabelingScheme::N15C13);
        assert_eq!(parse_labeling_scheme("15N").unwrap(), LabelingScheme::N15);
        assert_eq!(parse_labeling_scheme("natural").unwrap(), LabelingScheme::Natural);
        assert!(parse_labeling_scheme("invalid").is_err());
    }

    #[test]
    fn test_load_hnca_from_str() {
        let exp = load_experiment_from_str(HNCA_TOML).unwrap();

        assert_eq!(exp.name, "HNCA");
        assert_eq!(exp.full_name, "3D HNCA");
        assert_eq!(exp.dimensionality(), 3);
        assert_eq!(exp.minimum_labeling, LabelingScheme::N15C13);

        // Check dimensions
        let dim0 = exp.get_dimension(0).unwrap();
        assert_eq!(dim0.nucleus, Nucleus::H);
        assert!(dim0.has_intra());
        assert!(!dim0.has_inter());

        let dim2 = exp.get_dimension(2).unwrap();
        assert_eq!(dim2.nucleus, Nucleus::C);
        assert!(dim2.has_intra());
        assert!(dim2.has_inter());
        assert_eq!(dim2.transfer_type, TransferType::Relay);

        // Check magnetization pathway
        assert_eq!(exp.magnetization_pathway.len(), 5);
    }

    #[test]
    fn test_load_hncacb_from_str() {
        let exp = load_experiment_from_str(HNCACB_TOML).unwrap();

        assert_eq!(exp.name, "HNCACB");
        assert!(exp.has_sign_pattern());

        // Check sign pattern
        assert_eq!(exp.get_sign(&AtomName::CA), Some(1));
        assert_eq!(exp.get_sign(&AtomName::cb()), Some(-1));

        // Check dimension 2 has both CA and CB
        let dim2 = exp.get_dimension(2).unwrap();
        if let Some(atoms) = dim2.get_atoms() {
            assert!(atoms.contains(&AtomName::CA));
            assert!(atoms.contains(&AtomName::cb()));
        }
    }

    #[test]
    fn test_intra_inter_atoms() {
        let exp = load_experiment_from_str(HNCA_TOML).unwrap();

        let intra = exp.get_intra_atoms();
        assert!(intra.iter().any(|a| **a == AtomName::H));
        assert!(intra.iter().any(|a| **a == AtomName::N));
        assert!(intra.iter().any(|a| **a == AtomName::CA));

        let inter = exp.get_inter_atoms();
        assert!(inter.iter().any(|a| **a == AtomName::CA));
    }
}

// ==================== Integration Tests ====================

#[cfg(test)]
mod integration_tests {
    use super::*;
    use std::path::PathBuf;

    /// Get the path to the data/experiments directory
    fn get_experiments_dir() -> PathBuf {
        let mut path = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        path.pop(); // go up from nmraster-experiments
        path.pop(); // go up from crates
        path.push("data");
        path.push("experiments");
        path
    }

    #[test]
    fn test_load_experiment_from_disk_hsqc() {
        let dir = get_experiments_dir();
        let hsqc_path = dir.join("hsqc.toml");

        // Skip test if data directory doesn't exist (e.g., in isolated test environments)
        if !hsqc_path.exists() {
            eprintln!("Skipping integration test: {} not found", hsqc_path.display());
            return;
        }

        let exp = load_experiment_from_path(&hsqc_path).unwrap();

        assert_eq!(exp.name, "HSQC");
        assert_eq!(exp.dimensionality(), 2);
        assert_eq!(exp.minimum_labeling, LabelingScheme::N15);

        // HSQC should only have intra-residue atoms
        assert!(exp.has_intra_atoms());
        assert!(!exp.has_inter_atoms());
        assert!(!exp.has_sign_pattern());
    }

    #[test]
    fn test_load_experiment_by_name() {
        let dir = get_experiments_dir();

        if !dir.exists() {
            eprintln!("Skipping integration test: {} not found", dir.display());
            return;
        }

        let exp = load_experiment("hnco", &dir).unwrap();

        assert_eq!(exp.name, "HNCO");
        assert_eq!(exp.dimensionality(), 3);
        assert_eq!(exp.minimum_labeling, LabelingScheme::N15C13);

        // HNCO observes inter-residue C'
        assert!(exp.has_intra_atoms());
        assert!(exp.has_inter_atoms());
    }

    #[test]
    fn test_load_all_experiments() {
        let dir = get_experiments_dir();

        if !dir.exists() {
            eprintln!("Skipping integration test: {} not found", dir.display());
            return;
        }

        let experiments = load_all_experiments(&dir).unwrap();

        // Should have at least the core experiments
        assert!(experiments.len() >= 5, "Expected at least 5 experiments, got {}", experiments.len());

        // Check that critical experiments are present
        assert!(experiments.contains_key("HSQC"));
        assert!(experiments.contains_key("HNCO"));
        assert!(experiments.contains_key("HNCACB"));

        // Verify each experiment loaded correctly
        for (name, exp) in &experiments {
            assert_eq!(name, &exp.name, "Experiment key should match name");
            assert!(exp.dimensionality() >= 2, "Experiment {} should have at least 2D", name);
            assert!(!exp.dimensions.is_empty(), "Experiment {} should have dimensions", name);
        }
    }

    #[test]
    fn test_validate_hsqc() {
        let dir = get_experiments_dir();
        if !dir.exists() { return; }

        let exp = load_experiment("hsqc", &dir).unwrap();

        assert_eq!(exp.name, "HSQC");
        assert_eq!(exp.full_name, "2D 15N-HSQC");
        assert_eq!(exp.dimensionality(), 2);

        // Dimension 0: H
        let dim0 = exp.get_dimension(0).unwrap();
        assert_eq!(dim0.nucleus, Nucleus::H);
        assert_eq!(dim0.isotope, 1);
        assert!(dim0.has_intra());
        assert!(!dim0.has_inter());

        // Dimension 1: N
        let dim1 = exp.get_dimension(1).unwrap();
        assert_eq!(dim1.nucleus, Nucleus::N);
        assert_eq!(dim1.isotope, 15);
        assert!(dim1.has_intra());
        assert!(!dim1.has_inter());

        // Should have magnetization pathway
        assert!(!exp.magnetization_pathway.is_empty());
    }

    #[test]
    fn test_validate_hnco() {
        let dir = get_experiments_dir();
        if !dir.exists() { return; }

        let exp = load_experiment("hnco", &dir).unwrap();

        assert_eq!(exp.name, "HNCO");
        assert_eq!(exp.full_name, "3D HNCO");
        assert_eq!(exp.dimensionality(), 3);

        // Dimension 2: C (inter-residue only)
        let dim2 = exp.get_dimension(2).unwrap();
        assert_eq!(dim2.nucleus, Nucleus::C);
        assert!(!dim2.has_intra());
        assert!(dim2.has_inter());

        // Get inter atoms - should include C'
        let inter_atoms = exp.get_inter_atoms();
        assert!(!inter_atoms.is_empty());
    }

    #[test]
    fn test_validate_hncacb_sign_pattern() {
        let dir = get_experiments_dir();
        if !dir.exists() { return; }

        let exp = load_experiment("hncacb", &dir).unwrap();

        assert_eq!(exp.name, "HNCACB");
        assert!(exp.has_sign_pattern());

        // Check sign pattern
        assert_eq!(exp.get_sign(&AtomName::CA), Some(1));
        assert_eq!(exp.get_sign(&AtomName::cb()), Some(-1));

        // Dimension 2 should observe both intra and inter
        let dim2 = exp.get_dimension(2).unwrap();
        assert!(dim2.has_intra());
        assert!(dim2.has_inter());

        // Check intra weight (should be 0.6 for HNCACB)
        match dim2.residue_offset {
            ResidueOffset::Both { intra_weight } => {
                assert!((intra_weight - 0.6).abs() < 1e-6);
            }
            _ => panic!("Expected Both offset for HNCACB dimension 2"),
        }
    }

    #[test]
    fn test_validate_hn_ca_co() {
        let dir = get_experiments_dir();
        if !dir.exists() { return; }

        let exp = load_experiment("hn_ca_co", &dir).unwrap();

        assert_eq!(exp.name, "HN(CA)CO");
        assert_eq!(exp.dimensionality(), 3);

        // Should observe intra C' stronger than inter
        let dim2 = exp.get_dimension(2).unwrap();
        assert!(dim2.has_intra());
        assert!(dim2.has_inter());

        match dim2.residue_offset {
            ResidueOffset::Both { intra_weight } => {
                assert!(intra_weight > 0.5, "Intra should be stronger");
            }
            _ => panic!("Expected Both offset"),
        }
    }

    #[test]
    fn test_validate_hn_co_cacb_sign_pattern() {
        let dir = get_experiments_dir();
        if !dir.exists() { return; }

        let exp = load_experiment("hn_co_cacb", &dir).unwrap();

        assert_eq!(exp.name, "HN(CO)CACB");
        assert!(exp.has_sign_pattern());

        // Should be inter-residue only
        let dim2 = exp.get_dimension(2).unwrap();
        assert!(!dim2.has_intra());
        assert!(dim2.has_inter());

        // Should have sign pattern
        assert_eq!(exp.get_sign(&AtomName::CA), Some(1));
        assert_eq!(exp.get_sign(&AtomName::cb()), Some(-1));
    }

    #[test]
    fn test_all_experiments_have_valid_dimensions() {
        let dir = get_experiments_dir();
        if !dir.exists() { return; }

        let experiments = load_all_experiments(&dir).unwrap();

        for (name, exp) in &experiments {
            // Each dimension should have valid index
            for (i, dim) in exp.dimensions.iter().enumerate() {
                assert_eq!(dim.index, i,
                    "Experiment {} dimension {} has wrong index", name, i);
            }

            // Each dimension should have at least one atom selection
            for dim in &exp.dimensions {
                match &dim.atom_selection {
                    AtomSelector::Specific(atoms) => {
                        assert!(!atoms.is_empty(),
                            "Experiment {} dimension {} has empty atom selection", name, dim.index);
                    }
                    _ => {} // ByElement and Pattern are always valid
                }
            }
        }
    }

    #[test]
    fn test_all_experiments_have_valid_labeling() {
        let dir = get_experiments_dir();
        if !dir.exists() { return; }

        let experiments = load_all_experiments(&dir).unwrap();

        for (name, exp) in &experiments {
            // All experiments should require some labeling (at minimum natural)
            assert!(
                exp.minimum_labeling == LabelingScheme::Natural ||
                exp.minimum_labeling == LabelingScheme::N15 ||
                exp.minimum_labeling == LabelingScheme::C13 ||
                exp.minimum_labeling == LabelingScheme::N15C13 ||
                exp.minimum_labeling == LabelingScheme::Deuterated ||
                exp.minimum_labeling == LabelingScheme::TripleLabel,
                "Experiment {} has invalid labeling scheme", name
            );
        }
    }

    #[test]
    fn test_experiment_not_found_error() {
        let dir = get_experiments_dir();

        let result = load_experiment("nonexistent_experiment", &dir);
        assert!(result.is_err());

        if let Err(ExperimentError::NotFound(name)) = result {
            assert_eq!(name, "nonexistent_experiment");
        } else {
            panic!("Expected NotFound error");
        }
    }

    #[test]
    fn test_sign_patterns_reference_valid_dimensions() {
        let dir = get_experiments_dir();
        if !dir.exists() { return; }

        let experiments = load_all_experiments(&dir).unwrap();

        for (name, exp) in &experiments {
            if let Some(ref sign_pattern) = exp.sign_pattern {
                assert!(
                    sign_pattern.dimension < exp.dimensionality(),
                    "Experiment {} sign pattern references dimension {} but only has {} dimensions",
                    name, sign_pattern.dimension, exp.dimensionality()
                );

                // Sign pattern should have at least one positive and one negative
                assert!(!sign_pattern.positive.is_empty(),
                    "Experiment {} sign pattern has no positive atoms", name);
                assert!(!sign_pattern.negative.is_empty(),
                    "Experiment {} sign pattern has no negative atoms", name);
            }
        }
    }

    #[test]
    fn test_intra_inter_weights_sum_to_one() {
        let dir = get_experiments_dir();
        if !dir.exists() { return; }

        let experiments = load_all_experiments(&dir).unwrap();

        for (name, exp) in &experiments {
            for dim in &exp.dimensions {
                let intra_weight = dim.residue_offset.intra_weight();
                let inter_weight = dim.residue_offset.inter_weight();
                let sum = intra_weight + inter_weight;

                assert!(
                    (sum - 1.0).abs() < 1e-6,
                    "Experiment {} dimension {} has weights that don't sum to 1.0: intra={}, inter={}, sum={}",
                    name, dim.index, intra_weight, inter_weight, sum
                );
            }
        }
    }
}
