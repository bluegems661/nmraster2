//! Amino acid enumeration and utilities

use std::fmt;
use std::str::FromStr;
use thiserror::Error;

/// Error type for amino acid parsing
#[derive(Debug, Error)]
pub enum AminoAcidError {
    #[error("Unknown amino acid code: {0}")]
    UnknownCode(String),
}

/// The 20 standard amino acids
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum AminoAcid {
    Ala, // A - Alanine
    Arg, // R - Arginine
    Asn, // N - Asparagine
    Asp, // D - Aspartic acid
    Cys, // C - Cysteine
    Gln, // Q - Glutamine
    Glu, // E - Glutamic acid
    Gly, // G - Glycine
    His, // H - Histidine
    Ile, // I - Isoleucine
    Leu, // L - Leucine
    Lys, // K - Lysine
    Met, // M - Methionine
    Phe, // F - Phenylalanine
    Pro, // P - Proline
    Ser, // S - Serine
    Thr, // T - Threonine
    Trp, // W - Tryptophan
    Tyr, // Y - Tyrosine
    Val, // V - Valine
}

impl AminoAcid {
    /// Returns all 20 standard amino acids
    pub fn all() -> &'static [AminoAcid] {
        &[
            AminoAcid::Ala,
            AminoAcid::Arg,
            AminoAcid::Asn,
            AminoAcid::Asp,
            AminoAcid::Cys,
            AminoAcid::Gln,
            AminoAcid::Glu,
            AminoAcid::Gly,
            AminoAcid::His,
            AminoAcid::Ile,
            AminoAcid::Leu,
            AminoAcid::Lys,
            AminoAcid::Met,
            AminoAcid::Phe,
            AminoAcid::Pro,
            AminoAcid::Ser,
            AminoAcid::Thr,
            AminoAcid::Trp,
            AminoAcid::Tyr,
            AminoAcid::Val,
        ]
    }

    /// Returns the one-letter code
    pub fn one_letter(&self) -> char {
        match self {
            AminoAcid::Ala => 'A',
            AminoAcid::Arg => 'R',
            AminoAcid::Asn => 'N',
            AminoAcid::Asp => 'D',
            AminoAcid::Cys => 'C',
            AminoAcid::Gln => 'Q',
            AminoAcid::Glu => 'E',
            AminoAcid::Gly => 'G',
            AminoAcid::His => 'H',
            AminoAcid::Ile => 'I',
            AminoAcid::Leu => 'L',
            AminoAcid::Lys => 'K',
            AminoAcid::Met => 'M',
            AminoAcid::Phe => 'F',
            AminoAcid::Pro => 'P',
            AminoAcid::Ser => 'S',
            AminoAcid::Thr => 'T',
            AminoAcid::Trp => 'W',
            AminoAcid::Tyr => 'Y',
            AminoAcid::Val => 'V',
        }
    }

    /// Returns the three-letter code
    pub fn three_letter(&self) -> &'static str {
        match self {
            AminoAcid::Ala => "ALA",
            AminoAcid::Arg => "ARG",
            AminoAcid::Asn => "ASN",
            AminoAcid::Asp => "ASP",
            AminoAcid::Cys => "CYS",
            AminoAcid::Gln => "GLN",
            AminoAcid::Glu => "GLU",
            AminoAcid::Gly => "GLY",
            AminoAcid::His => "HIS",
            AminoAcid::Ile => "ILE",
            AminoAcid::Leu => "LEU",
            AminoAcid::Lys => "LYS",
            AminoAcid::Met => "MET",
            AminoAcid::Phe => "PHE",
            AminoAcid::Pro => "PRO",
            AminoAcid::Ser => "SER",
            AminoAcid::Thr => "THR",
            AminoAcid::Trp => "TRP",
            AminoAcid::Tyr => "TYR",
            AminoAcid::Val => "VAL",
        }
    }

    /// Parse from one-letter code
    pub fn from_one_letter(c: char) -> Result<Self, AminoAcidError> {
        match c.to_ascii_uppercase() {
            'A' => Ok(AminoAcid::Ala),
            'R' => Ok(AminoAcid::Arg),
            'N' => Ok(AminoAcid::Asn),
            'D' => Ok(AminoAcid::Asp),
            'C' => Ok(AminoAcid::Cys),
            'Q' => Ok(AminoAcid::Gln),
            'E' => Ok(AminoAcid::Glu),
            'G' => Ok(AminoAcid::Gly),
            'H' => Ok(AminoAcid::His),
            'I' => Ok(AminoAcid::Ile),
            'L' => Ok(AminoAcid::Leu),
            'K' => Ok(AminoAcid::Lys),
            'M' => Ok(AminoAcid::Met),
            'F' => Ok(AminoAcid::Phe),
            'P' => Ok(AminoAcid::Pro),
            'S' => Ok(AminoAcid::Ser),
            'T' => Ok(AminoAcid::Thr),
            'W' => Ok(AminoAcid::Trp),
            'Y' => Ok(AminoAcid::Tyr),
            'V' => Ok(AminoAcid::Val),
            _ => Err(AminoAcidError::UnknownCode(c.to_string())),
        }
    }

    /// Parse from three-letter code
    pub fn from_three_letter(code: &str) -> Result<Self, AminoAcidError> {
        match code.to_ascii_uppercase().as_str() {
            "ALA" => Ok(AminoAcid::Ala),
            "ARG" => Ok(AminoAcid::Arg),
            "ASN" => Ok(AminoAcid::Asn),
            "ASP" => Ok(AminoAcid::Asp),
            "CYS" => Ok(AminoAcid::Cys),
            "GLN" => Ok(AminoAcid::Gln),
            "GLU" => Ok(AminoAcid::Glu),
            "GLY" => Ok(AminoAcid::Gly),
            "HIS" => Ok(AminoAcid::His),
            "ILE" => Ok(AminoAcid::Ile),
            "LEU" => Ok(AminoAcid::Leu),
            "LYS" => Ok(AminoAcid::Lys),
            "MET" => Ok(AminoAcid::Met),
            "PHE" => Ok(AminoAcid::Phe),
            "PRO" => Ok(AminoAcid::Pro),
            "SER" => Ok(AminoAcid::Ser),
            "THR" => Ok(AminoAcid::Thr),
            "TRP" => Ok(AminoAcid::Trp),
            "TYR" => Ok(AminoAcid::Tyr),
            "VAL" => Ok(AminoAcid::Val),
            _ => Err(AminoAcidError::UnknownCode(code.to_string())),
        }
    }

    /// Returns true if this amino acid has a CB atom (all except Glycine)
    pub fn has_cb(&self) -> bool {
        !matches!(self, AminoAcid::Gly)
    }

    /// Returns true if this is an aromatic amino acid (Phe, Tyr, Trp, His)
    pub fn is_aromatic(&self) -> bool {
        matches!(
            self,
            AminoAcid::Phe | AminoAcid::Tyr | AminoAcid::Trp | AminoAcid::His
        )
    }

    /// Returns true if this amino acid has no backbone amide proton (Pro)
    pub fn lacks_amide_proton(&self) -> bool {
        matches!(self, AminoAcid::Pro)
    }

    /// Returns ALL sidechain atoms for this amino acid (beyond backbone H, N, CA, HA, C)
    ///
    /// Includes CB and all further sidechain atoms: carbons, nitrogens, and protons.
    /// Based on IUPAC nomenclature from topology files.
    /// Excludes oxygen (O, OD1, OD2, OE1, OE2, OG, OG1, OH) and sulfur (SG, SD)
    /// which are typically not observed in standard protein NMR.
    pub fn sidechain_atoms(&self) -> &'static [&'static str] {
        match self {
            // Glycine - no sidechain, but has HA2/HA3 instead of HA
            AminoAcid::Gly => &["HA2", "HA3"],

            // Alanine - just CB and methyl protons
            AminoAcid::Ala => &["CB", "HB1", "HB2", "HB3"],

            // Valine - branched at CB
            AminoAcid::Val => &["CB", "HB", "CG1", "HG11", "HG12", "HG13", "CG2", "HG21", "HG22", "HG23"],

            // Leucine - branched at CG
            AminoAcid::Leu => &["CB", "HB2", "HB3", "CG", "HG", "CD1", "HD11", "HD12", "HD13", "CD2", "HD21", "HD22", "HD23"],

            // Isoleucine - branched at CB
            AminoAcid::Ile => &["CB", "HB", "CG1", "HG12", "HG13", "CG2", "HG21", "HG22", "HG23", "CD1", "HD11", "HD12", "HD13"],

            // Proline - cyclic, no amide H
            AminoAcid::Pro => &["CB", "HB2", "HB3", "CG", "HG2", "HG3", "CD", "HD2", "HD3"],

            // Phenylalanine - aromatic benzyl
            AminoAcid::Phe => &["CB", "HB2", "HB3", "CG", "CD1", "HD1", "CD2", "HD2", "CE1", "HE1", "CE2", "HE2", "CZ", "HZ"],

            // Tyrosine - hydroxybenzyl
            AminoAcid::Tyr => &["CB", "HB2", "HB3", "CG", "CD1", "HD1", "CD2", "HD2", "CE1", "HE1", "CE2", "HE2", "CZ", "HH"],

            // Tryptophan - indole
            AminoAcid::Trp => &["CB", "HB2", "HB3", "CG", "CD1", "HD1", "CD2", "NE1", "HE1", "CE2", "CE3", "HE3", "CZ2", "HZ2", "CZ3", "HZ3", "CH2", "HH2"],

            // Histidine - imidazole
            AminoAcid::His => &["CB", "HB2", "HB3", "CG", "ND1", "HD1", "CD2", "HD2", "CE1", "HE1", "NE2", "HE2"],

            // Lysine - basic amino
            AminoAcid::Lys => &["CB", "HB2", "HB3", "CG", "HG2", "HG3", "CD", "HD2", "HD3", "CE", "HE2", "HE3", "NZ", "HZ1", "HZ2", "HZ3"],

            // Arginine - guanidinium
            AminoAcid::Arg => &["CB", "HB2", "HB3", "CG", "HG2", "HG3", "CD", "HD2", "HD3", "NE", "HE", "CZ", "NH1", "HH11", "HH12", "NH2", "HH21", "HH22"],

            // Aspartate - carboxyl
            AminoAcid::Asp => &["CB", "HB2", "HB3", "CG"],

            // Asparagine - carboxamide
            AminoAcid::Asn => &["CB", "HB2", "HB3", "CG", "ND2", "HD21", "HD22"],

            // Glutamate - carboxyl
            AminoAcid::Glu => &["CB", "HB2", "HB3", "CG", "HG2", "HG3", "CD"],

            // Glutamine - carboxamide
            AminoAcid::Gln => &["CB", "HB2", "HB3", "CG", "HG2", "HG3", "CD", "NE2", "HE21", "HE22"],

            // Methionine - thioether
            AminoAcid::Met => &["CB", "HB2", "HB3", "CG", "HG2", "HG3", "CE", "HE1", "HE2", "HE3"],

            // Serine - hydroxyl
            AminoAcid::Ser => &["CB", "HB2", "HB3", "HG"],

            // Threonine - hydroxyl + methyl
            AminoAcid::Thr => &["CB", "HB", "HG1", "CG2", "HG21", "HG22", "HG23"],

            // Cysteine - thiol
            AminoAcid::Cys => &["CB", "HB2", "HB3", "HG"],
        }
    }
}

impl fmt::Display for AminoAcid {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.three_letter())
    }
}

impl FromStr for AminoAcid {
    type Err = AminoAcidError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        if s.len() == 1 {
            AminoAcid::from_one_letter(s.chars().next().unwrap())
        } else {
            AminoAcid::from_three_letter(s)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_all_amino_acids() {
        assert_eq!(AminoAcid::all().len(), 20);
    }

    #[test]
    fn test_one_letter_codes() {
        assert_eq!(AminoAcid::Ala.one_letter(), 'A');
        assert_eq!(AminoAcid::Gly.one_letter(), 'G');
        assert_eq!(AminoAcid::Trp.one_letter(), 'W');
    }

    #[test]
    fn test_three_letter_codes() {
        assert_eq!(AminoAcid::Ala.three_letter(), "ALA");
        assert_eq!(AminoAcid::Gly.three_letter(), "GLY");
        assert_eq!(AminoAcid::Trp.three_letter(), "TRP");
    }

    #[test]
    fn test_from_one_letter() {
        assert_eq!(AminoAcid::from_one_letter('A').unwrap(), AminoAcid::Ala);
        assert_eq!(AminoAcid::from_one_letter('g').unwrap(), AminoAcid::Gly);
        assert!(AminoAcid::from_one_letter('X').is_err());
    }

    #[test]
    fn test_from_three_letter() {
        assert_eq!(
            AminoAcid::from_three_letter("ALA").unwrap(),
            AminoAcid::Ala
        );
        assert_eq!(
            AminoAcid::from_three_letter("gly").unwrap(),
            AminoAcid::Gly
        );
        assert!(AminoAcid::from_three_letter("XXX").is_err());
    }

    #[test]
    fn test_from_str() {
        assert_eq!("A".parse::<AminoAcid>().unwrap(), AminoAcid::Ala);
        assert_eq!("ALA".parse::<AminoAcid>().unwrap(), AminoAcid::Ala);
    }

    #[test]
    fn test_has_cb() {
        assert!(AminoAcid::Ala.has_cb());
        assert!(!AminoAcid::Gly.has_cb());
    }

    #[test]
    fn test_is_aromatic() {
        assert!(AminoAcid::Phe.is_aromatic());
        assert!(AminoAcid::Tyr.is_aromatic());
        assert!(AminoAcid::Trp.is_aromatic());
        assert!(AminoAcid::His.is_aromatic());
        assert!(!AminoAcid::Ala.is_aromatic());
    }

    #[test]
    fn test_lacks_amide_proton() {
        assert!(AminoAcid::Pro.lacks_amide_proton());
        assert!(!AminoAcid::Ala.lacks_amide_proton());
    }

    #[test]
    fn test_display() {
        assert_eq!(format!("{}", AminoAcid::Ala), "ALA");
    }

    #[test]
    fn test_sidechain_atoms() {
        // Gly has HA2/HA3 instead of HA
        assert_eq!(AminoAcid::Gly.sidechain_atoms(), &["HA2", "HA3"]);

        // Ala has CB and HB protons
        assert_eq!(AminoAcid::Ala.sidechain_atoms(), &["CB", "HB1", "HB2", "HB3"]);

        // Leu has full sidechain
        assert!(AminoAcid::Leu.sidechain_atoms().contains(&"CG"));
        assert!(AminoAcid::Leu.sidechain_atoms().contains(&"CD1"));
        assert!(AminoAcid::Leu.sidechain_atoms().contains(&"HD11"));

        // Phe has aromatic carbons and protons
        assert!(AminoAcid::Phe.sidechain_atoms().contains(&"CZ"));
        assert!(AminoAcid::Phe.sidechain_atoms().contains(&"HZ"));

        // Trp has the most atoms (indole ring)
        assert_eq!(AminoAcid::Trp.sidechain_atoms().len(), 18);

        // Arg has guanidinium nitrogens
        assert!(AminoAcid::Arg.sidechain_atoms().contains(&"NE"));
        assert!(AminoAcid::Arg.sidechain_atoms().contains(&"NH1"));
        assert!(AminoAcid::Arg.sidechain_atoms().contains(&"NH2"));
    }
}
