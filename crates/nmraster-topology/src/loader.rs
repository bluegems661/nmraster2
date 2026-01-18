//! TOML loader for amino acid topology definitions

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use serde::Deserialize;

use nmraster_core::{AminoAcid, AtomName};

use crate::atom_definition::{AtomDefinition, Bond, ChiAngle};
use crate::error::{TopologyError, TopologyResult};
use crate::topology::AminoAcidTopology;
use crate::types::{Element, Hybridization};

/// Raw TOML structure for amino acid information
#[derive(Debug, Deserialize)]
struct TomlAminoAcid {
    code: String,
    #[allow(dead_code)]
    three_letter: String,
    #[allow(dead_code)]
    one_letter: String,
}

/// Raw TOML structure for atom definition
#[derive(Debug, Deserialize)]
struct TomlAtom {
    name: String,
    element: String,
    hybridization: Option<String>,
    attached_to: Option<String>,
    stereo_partner: Option<String>,
    equivalent_group: Option<String>,
    multiplicity: Option<u8>,
    equivalent_atoms: Option<Vec<String>>,
}

/// Raw TOML structure for bond
#[derive(Debug, Deserialize)]
struct TomlBond {
    atom1: String,
    atom2: String,
}

/// Raw TOML structure for chi angle
#[derive(Debug, Deserialize)]
struct TomlChiAngle {
    name: String,
    atoms: Vec<String>,
}

/// Raw TOML structure for complete topology file
#[derive(Debug, Deserialize)]
struct TomlTopology {
    amino_acid: TomlAminoAcid,
    #[serde(default)]
    atoms: Vec<TomlAtom>,
    #[serde(default)]
    bonds: Vec<TomlBond>,
    #[serde(default)]
    chi_angles: Vec<TomlChiAngle>,
}

/// Parse element from string
fn parse_element(s: &str) -> TopologyResult<Element> {
    match s.to_uppercase().as_str() {
        "H" => Ok(Element::H),
        "C" => Ok(Element::C),
        "N" => Ok(Element::N),
        "O" => Ok(Element::O),
        "S" => Ok(Element::S),
        other => Err(TopologyError::InvalidElement(other.to_string())),
    }
}

/// Parse hybridization from string
fn parse_hybridization(s: &str) -> TopologyResult<Hybridization> {
    match s.to_lowercase().as_str() {
        "sp" => Ok(Hybridization::Sp),
        "sp2" => Ok(Hybridization::Sp2),
        "sp3" => Ok(Hybridization::Sp3),
        other => Err(TopologyError::InvalidHybridization(other.to_string())),
    }
}

/// Parse amino acid from string
fn parse_amino_acid(s: &str) -> TopologyResult<AminoAcid> {
    // Try three-letter code first
    if s.len() == 3 {
        if let Some(aa) = AminoAcid::all()
            .iter()
            .find(|a| a.three_letter().eq_ignore_ascii_case(s))
            .copied()
        {
            return Ok(aa);
        }
    }

    // Try one-letter code
    if s.len() == 1 {
        if let Ok(aa) = AminoAcid::from_one_letter(s.chars().next().unwrap()) {
            return Ok(aa);
        }
    }

    Err(TopologyError::InvalidAminoAcid(s.to_string()))
}

/// Convert TomlAtom to AtomDefinition
fn convert_atom(toml_atom: &TomlAtom) -> TopologyResult<AtomDefinition> {
    let name = AtomName::parse(&toml_atom.name);
    let element = parse_element(&toml_atom.element)?;

    let mut atom = AtomDefinition::new(name, element);

    if let Some(ref hyb) = toml_atom.hybridization {
        atom.hybridization = Some(parse_hybridization(hyb)?);
    }

    if let Some(ref parent) = toml_atom.attached_to {
        atom.attached_to = Some(AtomName::parse(parent));
    }

    if let Some(ref partner) = toml_atom.stereo_partner {
        atom.stereo_partner = Some(AtomName::parse(partner));
    }

    if let Some(ref group) = toml_atom.equivalent_group {
        atom.equivalent_group = Some(group.clone());
        atom.multiplicity = toml_atom.multiplicity;
    }

    if let Some(ref equiv) = toml_atom.equivalent_atoms {
        atom.equivalent_atoms = equiv.iter().map(|s| AtomName::parse(s)).collect();
    }

    Ok(atom)
}

/// Convert TomlBond to Bond
fn convert_bond(toml_bond: &TomlBond) -> Bond {
    Bond::new(
        AtomName::parse(&toml_bond.atom1),
        AtomName::parse(&toml_bond.atom2),
    )
}

/// Convert TomlChiAngle to ChiAngle
fn convert_chi_angle(toml_chi: &TomlChiAngle) -> TopologyResult<ChiAngle> {
    if toml_chi.atoms.len() != 4 {
        return Err(TopologyError::MissingField(format!(
            "Chi angle {} requires exactly 4 atoms, got {}",
            toml_chi.name,
            toml_chi.atoms.len()
        )));
    }

    let atoms = [
        AtomName::parse(&toml_chi.atoms[0]),
        AtomName::parse(&toml_chi.atoms[1]),
        AtomName::parse(&toml_chi.atoms[2]),
        AtomName::parse(&toml_chi.atoms[3]),
    ];

    Ok(ChiAngle::new(&toml_chi.name, atoms))
}

/// Convert complete TOML structure to AminoAcidTopology
fn convert_topology(toml: TomlTopology) -> TopologyResult<AminoAcidTopology> {
    let amino_acid = parse_amino_acid(&toml.amino_acid.code)?;
    let mut topology = AminoAcidTopology::new(amino_acid);

    for toml_atom in &toml.atoms {
        let atom = convert_atom(toml_atom)?;
        topology.add_atom(atom);
    }

    for toml_bond in &toml.bonds {
        topology.add_bond(convert_bond(toml_bond));
    }

    for toml_chi in &toml.chi_angles {
        topology.add_chi_angle(convert_chi_angle(toml_chi)?);
    }

    Ok(topology)
}

/// Load topology from a TOML string
pub fn load_topology_from_str(toml_str: &str) -> TopologyResult<AminoAcidTopology> {
    let toml: TomlTopology = toml::from_str(toml_str)?;
    convert_topology(toml)
}

/// Load topology from a file path
pub fn load_topology_from_path(path: impl AsRef<Path>) -> TopologyResult<AminoAcidTopology> {
    let content = fs::read_to_string(path)?;
    load_topology_from_str(&content)
}

/// Load topology for a specific amino acid from a directory
///
/// Expects files named like "ala.toml", "arg.toml", etc.
pub fn load_topology(
    amino_acid: AminoAcid,
    data_dir: impl AsRef<Path>,
) -> TopologyResult<AminoAcidTopology> {
    let filename = format!("{}.toml", amino_acid.three_letter().to_lowercase());
    let path = data_dir.as_ref().join(&filename);

    if !path.exists() {
        return Err(TopologyError::NotFound(amino_acid.three_letter().to_string()));
    }

    load_topology_from_path(path)
}

/// Load all 20 amino acid topologies from a directory
pub fn load_all_topologies(
    data_dir: impl AsRef<Path>,
) -> TopologyResult<HashMap<AminoAcid, AminoAcidTopology>> {
    let mut topologies = HashMap::new();

    for aa in AminoAcid::all() {
        let topology = load_topology(*aa, data_dir.as_ref())?;
        topologies.insert(*aa, topology);
    }

    Ok(topologies)
}

#[cfg(test)]
mod tests {
    use super::*;

    const ALANINE_TOML: &str = r#"
[amino_acid]
code = "ALA"
three_letter = "Ala"
one_letter = "A"

[[atoms]]
name = "N"
element = "N"
hybridization = "sp2"

[[atoms]]
name = "H"
element = "H"
attached_to = "N"

[[atoms]]
name = "CA"
element = "C"
hybridization = "sp3"

[[atoms]]
name = "HA"
element = "H"
attached_to = "CA"

[[atoms]]
name = "C"
element = "C"
hybridization = "sp2"

[[atoms]]
name = "O"
element = "O"

[[atoms]]
name = "CB"
element = "C"
hybridization = "sp3"

[[atoms]]
name = "HB%"
element = "H"
attached_to = "CB"
equivalent_group = "HB"
multiplicity = 3
equivalent_atoms = ["HB1", "HB2", "HB3"]

[[bonds]]
atom1 = "N"
atom2 = "H"

[[bonds]]
atom1 = "N"
atom2 = "CA"

[[bonds]]
atom1 = "CA"
atom2 = "HA"

[[bonds]]
atom1 = "CA"
atom2 = "C"

[[bonds]]
atom1 = "CA"
atom2 = "CB"

[[bonds]]
atom1 = "C"
atom2 = "O"

[[bonds]]
atom1 = "CB"
atom2 = "HB%"
"#;

    #[test]
    fn test_parse_element() {
        assert_eq!(parse_element("H").unwrap(), Element::H);
        assert_eq!(parse_element("C").unwrap(), Element::C);
        assert_eq!(parse_element("n").unwrap(), Element::N);
        assert!(parse_element("X").is_err());
    }

    #[test]
    fn test_parse_hybridization() {
        assert_eq!(parse_hybridization("sp").unwrap(), Hybridization::Sp);
        assert_eq!(parse_hybridization("SP2").unwrap(), Hybridization::Sp2);
        assert_eq!(parse_hybridization("sp3").unwrap(), Hybridization::Sp3);
        assert!(parse_hybridization("sp4").is_err());
    }

    #[test]
    fn test_parse_amino_acid() {
        assert_eq!(parse_amino_acid("ALA").unwrap(), AminoAcid::Ala);
        assert_eq!(parse_amino_acid("ala").unwrap(), AminoAcid::Ala);
        assert_eq!(parse_amino_acid("A").unwrap(), AminoAcid::Ala);
        assert!(parse_amino_acid("XXX").is_err());
    }

    #[test]
    fn test_load_alanine_from_str() {
        let topo = load_topology_from_str(ALANINE_TOML).unwrap();

        assert_eq!(topo.code, AminoAcid::Ala);
        assert_eq!(topo.atom_count(), 8);
        assert_eq!(topo.bond_count(), 7);

        // Check backbone atoms
        assert!(topo.get_atom(&AtomName::N).is_some());
        assert!(topo.get_atom(&AtomName::CA).is_some());
        assert!(topo.get_atom(&AtomName::C).is_some());

        // Check sidechain
        assert!(topo.get_atom(&AtomName::cb()).is_some());
        assert!(topo.get_atom(&AtomName::parse("HB%")).is_some());

        // Check degenerate expansion
        let hb_expanded = topo.expand_degenerate(&AtomName::parse("HB%"));
        assert_eq!(hb_expanded.len(), 3);
    }

    #[test]
    fn test_load_bonds() {
        let topo = load_topology_from_str(ALANINE_TOML).unwrap();

        assert!(topo.is_bonded(&AtomName::N, &AtomName::CA));
        assert!(topo.is_bonded(&AtomName::CA, &AtomName::cb()));
        assert!(topo.is_bonded(&AtomName::cb(), &AtomName::parse("HB%")));
    }

    #[test]
    fn test_attached_hydrogens() {
        let topo = load_topology_from_str(ALANINE_TOML).unwrap();

        let n_h = topo.get_attached_hydrogens(&AtomName::N);
        assert_eq!(n_h.len(), 1);

        let cb_h = topo.get_attached_hydrogens(&AtomName::cb());
        assert_eq!(cb_h.len(), 1); // HB%
    }
}

// ==================== Integration Tests ====================

#[cfg(test)]
mod integration_tests {
    use super::*;
    use std::path::PathBuf;

    /// Get the path to the data/topology directory
    fn get_topology_dir() -> PathBuf {
        let mut path = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        path.pop(); // go up from nmraster-topology
        path.pop(); // go up from crates
        path.push("data");
        path.push("topology");
        path
    }

    #[test]
    fn test_load_topology_from_disk_alanine() {
        let dir = get_topology_dir();
        let ala_path = dir.join("ala.toml");

        // Skip test if data directory doesn't exist
        if !ala_path.exists() {
            eprintln!("Skipping integration test: {} not found", ala_path.display());
            return;
        }

        let topo = load_topology_from_path(&ala_path).unwrap();

        assert_eq!(topo.code, AminoAcid::Ala);
        assert!(topo.atom_count() >= 7, "Alanine should have at least 7 atoms");

        // Check backbone atoms
        assert!(topo.get_atom(&AtomName::N).is_some());
        assert!(topo.get_atom(&AtomName::H).is_some());
        assert!(topo.get_atom(&AtomName::CA).is_some());
        assert!(topo.get_atom(&AtomName::C).is_some());
        assert!(topo.get_atom(&AtomName::O).is_some());

        // Check sidechain
        assert!(topo.get_atom(&AtomName::cb()).is_some());
    }

    #[test]
    fn test_load_topology_by_amino_acid() {
        let dir = get_topology_dir();

        if !dir.exists() {
            eprintln!("Skipping integration test: {} not found", dir.display());
            return;
        }

        let topo = load_topology(AminoAcid::Gly, &dir).unwrap();

        assert_eq!(topo.code, AminoAcid::Gly);
        assert!(topo.atom_count() >= 6, "Glycine should have at least 6 atoms");
    }

    #[test]
    fn test_load_all_topologies() {
        let dir = get_topology_dir();

        if !dir.exists() {
            eprintln!("Skipping integration test: {} not found", dir.display());
            return;
        }

        let topologies = load_all_topologies(&dir).unwrap();

        // Should have all 20 standard amino acids
        assert_eq!(topologies.len(), 20, "Expected 20 amino acid topologies");

        // Check that all standard amino acids are present
        for aa in AminoAcid::all() {
            assert!(topologies.contains_key(aa),
                "Missing topology for {}", aa.three_letter());
        }

        // Verify each topology loaded correctly
        for (aa, topo) in &topologies {
            assert_eq!(aa, &topo.code, "Amino acid key should match topology code");
            assert!(topo.atom_count() >= 5,
                "{} should have at least 5 atoms (N, CA, C, O, H or HA)", aa.three_letter());
        }
    }

    #[test]
    fn test_validate_glycine_special_case() {
        let dir = get_topology_dir();
        if !dir.exists() { return; }

        let gly = load_topology(AminoAcid::Gly, &dir).unwrap();

        // Glycine has no CB (no sidechain)
        assert!(gly.get_atom(&AtomName::cb()).is_none(),
            "Glycine should not have CB atom");

        // Glycine has two HA protons (prochiral)
        assert!(gly.get_atom(&AtomName::parse("HA2")).is_some() ||
                gly.get_atom(&AtomName::parse("HA")).is_some(),
            "Glycine should have HA2 or HA");

        // Should have backbone atoms
        assert!(gly.get_atom(&AtomName::N).is_some());
        assert!(gly.get_atom(&AtomName::CA).is_some());
        assert!(gly.get_atom(&AtomName::C).is_some());
        assert!(gly.get_atom(&AtomName::O).is_some());
    }

    #[test]
    fn test_validate_proline_no_amide_proton() {
        let dir = get_topology_dir();
        if !dir.exists() { return; }

        let pro = load_topology(AminoAcid::Pro, &dir).unwrap();

        // Proline has NO amide proton (cyclic structure)
        assert!(pro.get_atom(&AtomName::H).is_none(),
            "Proline should not have amide H atom");

        // But should have N and cyclic sidechain
        assert!(pro.get_atom(&AtomName::N).is_some());
        assert!(pro.get_atom(&AtomName::CA).is_some());
        assert!(pro.get_atom(&AtomName::cb()).is_some());
        assert!(pro.get_atom(&AtomName::parse("CG")).is_some());
        assert!(pro.get_atom(&AtomName::parse("CD")).is_some());

        // CD should be bonded to N (closing the ring)
        assert!(pro.is_bonded(&AtomName::parse("CD"), &AtomName::N),
            "Proline CD should be bonded to N");
    }

    #[test]
    fn test_all_have_backbone_atoms() {
        let dir = get_topology_dir();
        if !dir.exists() { return; }

        let topologies = load_all_topologies(&dir).unwrap();

        for (aa, topo) in &topologies {
            // All amino acids have N, CA, C, O
            assert!(topo.get_atom(&AtomName::N).is_some(),
                "{} should have N atom", aa.three_letter());
            assert!(topo.get_atom(&AtomName::CA).is_some(),
                "{} should have CA atom", aa.three_letter());
            assert!(topo.get_atom(&AtomName::C).is_some(),
                "{} should have C atom", aa.three_letter());
            assert!(topo.get_atom(&AtomName::O).is_some(),
                "{} should have O atom", aa.three_letter());

            // All except Proline have H
            if *aa != AminoAcid::Pro {
                assert!(topo.get_atom(&AtomName::H).is_some(),
                    "{} should have H atom", aa.three_letter());
            }

            // All except Glycine have CB
            if *aa != AminoAcid::Gly {
                assert!(topo.get_atom(&AtomName::cb()).is_some(),
                    "{} should have CB atom", aa.three_letter());
            }
        }
    }

    #[test]
    fn test_all_have_reasonable_bond_counts() {
        let dir = get_topology_dir();
        if !dir.exists() { return; }

        let topologies = load_all_topologies(&dir).unwrap();

        for (aa, topo) in &topologies {
            let bond_count = topo.bond_count();

            // Minimum bonds: N-CA, CA-C, C-O (3 backbone bonds)
            assert!(bond_count >= 3,
                "{} should have at least 3 bonds, got {}", aa.three_letter(), bond_count);

            // Maximum reasonable bonds for largest amino acids (Trp, Arg, Tyr)
            assert!(bond_count <= 40,
                "{} has unreasonably many bonds: {}", aa.three_letter(), bond_count);

            // Check that bond count scales with atom count
            let atom_count = topo.atom_count();
            assert!(bond_count < atom_count * 2,
                "{} has more bonds ({}) than reasonable for {} atoms",
                aa.three_letter(), bond_count, atom_count);
        }
    }

    #[test]
    fn test_chi_angles_have_four_atoms() {
        let dir = get_topology_dir();
        if !dir.exists() { return; }

        let topologies = load_all_topologies(&dir).unwrap();

        for (aa, topo) in &topologies {
            for chi in &topo.chi_angles {
                // Each chi angle must have exactly 4 atoms
                assert_eq!(chi.atoms.len(), 4,
                    "{} chi angle {} should have 4 atoms, got {}",
                    aa.three_letter(), chi.name, chi.atoms.len());
            }
        }
    }

    #[test]
    fn test_validate_aromatic_rings() {
        let dir = get_topology_dir();
        if !dir.exists() { return; }

        // Phenylalanine has aromatic ring
        let phe = load_topology(AminoAcid::Phe, &dir).unwrap();
        assert!(phe.get_atom(&AtomName::parse("CG")).is_some());
        assert!(phe.get_atom(&AtomName::parse("CD1")).is_some());
        assert!(phe.get_atom(&AtomName::parse("CD2")).is_some());
        assert!(phe.get_atom(&AtomName::parse("CE1")).is_some());
        assert!(phe.get_atom(&AtomName::parse("CE2")).is_some());
        assert!(phe.get_atom(&AtomName::parse("CZ")).is_some());

        // Tyrosine has aromatic ring with OH
        let tyr = load_topology(AminoAcid::Tyr, &dir).unwrap();
        assert!(tyr.get_atom(&AtomName::parse("CG")).is_some());
        assert!(tyr.get_atom(&AtomName::parse("CZ")).is_some());
        assert!(tyr.get_atom(&AtomName::parse("OH")).is_some() ||
                tyr.get_atom(&AtomName::parse("HH")).is_some(),
            "Tyrosine should have OH hydroxyl");

        // Tryptophan has indole ring
        let trp = load_topology(AminoAcid::Trp, &dir).unwrap();
        assert!(trp.get_atom(&AtomName::parse("CG")).is_some());
        assert!(trp.get_atom(&AtomName::parse("CD1")).is_some());
        assert!(trp.get_atom(&AtomName::parse("NE1")).is_some());
        assert!(trp.get_atom(&AtomName::parse("CE2")).is_some());
        assert!(trp.get_atom(&AtomName::parse("CZ2")).is_some());
    }

    #[test]
    fn test_validate_charged_sidechains() {
        let dir = get_topology_dir();
        if !dir.exists() { return; }

        // Lysine has NH3+ at end
        let lys = load_topology(AminoAcid::Lys, &dir).unwrap();
        assert!(lys.get_atom(&AtomName::parse("NZ")).is_some(),
            "Lysine should have NZ");

        // Arginine has guanidinium group
        let arg = load_topology(AminoAcid::Arg, &dir).unwrap();
        assert!(arg.get_atom(&AtomName::parse("CZ")).is_some());
        assert!(arg.get_atom(&AtomName::parse("NH1")).is_some() ||
                arg.get_atom(&AtomName::parse("NE")).is_some(),
            "Arginine should have guanidinium nitrogens");

        // Aspartate has carboxyl
        let asp = load_topology(AminoAcid::Asp, &dir).unwrap();
        assert!(asp.get_atom(&AtomName::parse("CG")).is_some());
        assert!(asp.get_atom(&AtomName::parse("OD1")).is_some() ||
                asp.get_atom(&AtomName::parse("OD2")).is_some(),
            "Aspartate should have carboxyl oxygens");

        // Glutamate has carboxyl
        let glu = load_topology(AminoAcid::Glu, &dir).unwrap();
        assert!(glu.get_atom(&AtomName::parse("CD")).is_some());
        assert!(glu.get_atom(&AtomName::parse("OE1")).is_some() ||
                glu.get_atom(&AtomName::parse("OE2")).is_some(),
            "Glutamate should have carboxyl oxygens");
    }

    #[test]
    fn test_backbone_connectivity() {
        let dir = get_topology_dir();
        if !dir.exists() { return; }

        let topologies = load_all_topologies(&dir).unwrap();

        for (aa, topo) in &topologies {
            // N-CA bond
            assert!(topo.is_bonded(&AtomName::N, &AtomName::CA),
                "{} should have N-CA bond", aa.three_letter());

            // CA-C bond
            assert!(topo.is_bonded(&AtomName::CA, &AtomName::C),
                "{} should have CA-C bond", aa.three_letter());

            // C-O bond
            assert!(topo.is_bonded(&AtomName::C, &AtomName::O),
                "{} should have C-O bond", aa.three_letter());

            // N-H bond (except proline)
            if *aa != AminoAcid::Pro {
                assert!(topo.is_bonded(&AtomName::N, &AtomName::H),
                    "{} should have N-H bond", aa.three_letter());
            }
        }
    }

    #[test]
    fn test_topology_not_found_error() {
        // Try to load a non-existent amino acid by creating a fake directory
        let fake_dir = PathBuf::from("/nonexistent/directory");
        let result = load_topology(AminoAcid::Ala, &fake_dir);

        assert!(result.is_err());
    }

    #[test]
    fn test_all_topologies_parse_without_errors() {
        let dir = get_topology_dir();
        if !dir.exists() { return; }

        // This test ensures all 20 TOML files are valid and parse correctly
        let result = load_all_topologies(&dir);

        assert!(result.is_ok(),
            "Failed to load all topologies: {:?}", result.err());

        let topologies = result.unwrap();
        assert_eq!(topologies.len(), 20,
            "Expected 20 topologies but got {}", topologies.len());
    }
}
