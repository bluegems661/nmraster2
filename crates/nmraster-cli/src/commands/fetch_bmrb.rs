//! Fetch peak lists from BMRB entries
//!
//! This command downloads chemical shift data from the BMRB database and generates
//! peak lists for specified experiments (HSQC, HNCACB, HNCO, etc.) for a given
//! residue range.

use crate::error::{CliError, CliResult};
use clap::Args;
use serde::Deserialize;
use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;

#[derive(Args)]
pub struct FetchBmrbArgs {
    /// BMRB entry ID (e.g., 5432 for ubiquitin)
    #[arg(long)]
    bmrb: u32,

    /// Residue range to extract (e.g., "1-10" or "5,7,10-15")
    #[arg(long)]
    residues: String,

    /// Experiments to generate peak lists for (hsqc, hncacb, hnco)
    #[arg(long, value_delimiter = ',')]
    experiments: Vec<String>,

    /// Output directory for peak lists
    #[arg(long, default_value = ".")]
    output: PathBuf,

    /// Add noise to chemical shifts (ppm) for testing robustness
    #[arg(long)]
    noise: Option<f64>,
}

#[derive(Debug, Deserialize)]
struct BmrbShift {
    #[serde(rename = "Comp_index_ID")]
    residue_id: u32,

    #[serde(rename = "Comp_ID")]
    residue_type: String,

    #[serde(rename = "Atom_ID")]
    atom_name: String,

    #[serde(rename = "Atom_type")]
    atom_element: String,

    #[serde(rename = "Val")]
    shift: f64,
}

#[derive(Debug, Deserialize)]
struct BmrbResponse {
    #[serde(rename = "Atom_chem_shift")]
    shifts: Vec<BmrbShift>,
}

/// Parses residue range string like "1-10" or "5,7,10-15" into a Vec<u32>
fn parse_residue_range(range_str: &str) -> CliResult<Vec<u32>> {
    let mut residues = Vec::new();

    for part in range_str.split(',') {
        let part = part.trim();
        if part.contains('-') {
            let bounds: Vec<&str> = part.split('-').collect();
            if bounds.len() != 2 {
                return Err(CliError::InvalidInput(format!(
                    "Invalid range format: {}",
                    part
                )));
            }
            let start: u32 = bounds[0].parse().map_err(|_| {
                CliError::InvalidInput(format!("Invalid residue number: {}", bounds[0]))
            })?;
            let end: u32 = bounds[1].parse().map_err(|_| {
                CliError::InvalidInput(format!("Invalid residue number: {}", bounds[1]))
            })?;
            for i in start..=end {
                residues.push(i);
            }
        } else {
            let res: u32 = part.parse().map_err(|_| {
                CliError::InvalidInput(format!("Invalid residue number: {}", part))
            })?;
            residues.push(res);
        }
    }

    residues.sort();
    residues.dedup();
    Ok(residues)
}

/// Data returned from BMRB fetch
struct BmrbData {
    shifts: HashMap<(u32, String), f64>,
    sequence: HashMap<u32, String>, // residue_id -> 3-letter code
}

/// Fetches chemical shifts and sequence from BMRB REST API
async fn fetch_bmrb_data(entry_id: u32) -> CliResult<BmrbData> {
    let url = format!(
        "https://api.bmrb.io/v2/entry/{}?format=json",
        entry_id
    );

    let response = reqwest::get(&url)
        .await
        .map_err(|e| CliError::NetworkError(format!("Failed to fetch BMRB data: {}", e)))?;

    if !response.status().is_success() {
        return Err(CliError::NetworkError(format!(
            "BMRB API returned status: {}",
            response.status()
        )));
    }

    let data: serde_json::Value = response
        .json()
        .await
        .map_err(|e| CliError::ParseError(format!("Failed to parse BMRB JSON: {}", e)))?;

    let mut shifts = HashMap::new();
    let mut sequence = HashMap::new();

    // Navigate to the entry object
    if let Some(entry_obj) = data.get(&entry_id.to_string()) {
        if let Some(saveframes) = entry_obj.get("saveframes").and_then(|v| v.as_array()) {
            for saveframe in saveframes {
                if let Some(loops) = saveframe.get("loops").and_then(|v| v.as_array()) {
                    for loop_data in loops {
                        if let Some(category) = loop_data.get("category").and_then(|v| v.as_str()) {
                            // Extract chemical shifts
                            if category == "_Atom_chem_shift" {
                                if let Some(data_array) = loop_data.get("data").and_then(|v| v.as_array()) {
                                    for row in data_array {
                                        if let Some(row_array) = row.as_array() {
                                            if row_array.len() >= 11 {
                                                // Column 4: Comp_index_ID (residue number)
                                                // Column 6: Comp_ID (3-letter residue code)
                                                // Column 7: Atom_ID (atom name like HA, N, CA, etc.)
                                                // Column 10: Val (chemical shift value)
                                                let res_id = row_array[4].as_str().and_then(|s| s.parse::<u32>().ok());
                                                let res_type = row_array[6].as_str().map(|s| s.to_string());
                                                let atom_name = row_array[7].as_str().map(|s| s.to_string());
                                                let shift = row_array[10].as_str().and_then(|s| s.parse::<f64>().ok());

                                                if let (Some(res), Some(atom), Some(val)) = (res_id, atom_name.clone(), shift) {
                                                    shifts.insert((res, atom), val);
                                                }
                                                // Also capture sequence from shift data
                                                if let (Some(res), Some(aa)) = (res_id, res_type) {
                                                    sequence.entry(res).or_insert(aa);
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                            // Also try to extract sequence from Entity_poly_seq
                            if category == "_Entity_poly_seq" {
                                if let Some(data_array) = loop_data.get("data").and_then(|v| v.as_array()) {
                                    for row in data_array {
                                        if let Some(row_array) = row.as_array() {
                                            if row_array.len() >= 3 {
                                                // Column 1: Num (residue number)
                                                // Column 2: Mon_ID (3-letter code)
                                                let res_id = row_array[1].as_str().and_then(|s| s.parse::<u32>().ok());
                                                let res_type = row_array[2].as_str().map(|s| s.to_string());

                                                if let (Some(res), Some(aa)) = (res_id, res_type) {
                                                    sequence.insert(res, aa);
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    if shifts.is_empty() {
        return Err(CliError::ParseError(format!(
            "No chemical shifts found in BMRB entry {}",
            entry_id
        )));
    }

    Ok(BmrbData { shifts, sequence })
}

/// Convert 3-letter amino acid code to 1-letter code
fn three_to_one(three: &str) -> Option<char> {
    match three.to_uppercase().as_str() {
        "ALA" => Some('A'),
        "ARG" => Some('R'),
        "ASN" => Some('N'),
        "ASP" => Some('D'),
        "CYS" => Some('C'),
        "GLN" => Some('Q'),
        "GLU" => Some('E'),
        "GLY" => Some('G'),
        "HIS" => Some('H'),
        "ILE" => Some('I'),
        "LEU" => Some('L'),
        "LYS" => Some('K'),
        "MET" => Some('M'),
        "PHE" => Some('F'),
        "PRO" => Some('P'),
        "SER" => Some('S'),
        "THR" => Some('T'),
        "TRP" => Some('W'),
        "TYR" => Some('Y'),
        "VAL" => Some('V'),
        _ => None,
    }
}

/// Generates an HSQC peak list from chemical shift data
fn generate_hsqc_peaklist(
    shifts: &HashMap<(u32, String), f64>,
    residues: &[u32],
    _noise: Option<f64>,
) -> String {
    let mut lines = vec!["      Assignment         w1         w2      Volume".to_string()];

    for &res_id in residues {
        // BMRB uses "HN" for backbone amide protons
        let h_shift = shifts.get(&(res_id, "HN".to_string())).or_else(|| shifts.get(&(res_id, "H".to_string())));
        let n_shift = shifts.get(&(res_id, "N".to_string()));

        if let (Some(&h), Some(&n)) = (h_shift, n_shift) {
            lines.push(format!(
                "           ?-?   {:8.3}  {:8.3}    1000000",
                h, n
            ));
        }
    }

    lines.join("\n") + "\n"
}

/// Generates an HNCACB peak list from chemical shift data
///
/// HNCACB has a sign pattern: CA peaks are positive, CB peaks are negative.
/// The intensity column reflects both sign (CA/CB) and magnitude (intra/inter):
/// - Intra peaks (i): stronger intensity (1000000)
/// - Inter peaks (i-1): weaker intensity (600000, ~60% of intra)
fn generate_hncacb_peaklist(
    shifts: &HashMap<(u32, String), f64>,
    residues: &[u32],
    _noise: Option<f64>,
) -> String {
    // Intensity values: intra peaks are stronger than inter peaks
    const INTRA_INTENSITY: i64 = 1000000;
    const INTER_INTENSITY: i64 = 600000;  // ~60% of intra (typical for HNCACB)

    // Include intensity column with sign information (CA positive, CB negative)
    let mut lines = vec!["      Assignment         w1         w2         w3   Intensity".to_string()];

    for &res_id in residues {
        // BMRB uses "HN" for backbone amide protons
        let h_shift = shifts.get(&(res_id, "HN".to_string())).or_else(|| shifts.get(&(res_id, "H".to_string())));
        let n_shift = shifts.get(&(res_id, "N".to_string()));
        let ca_shift = shifts.get(&(res_id, "CA".to_string()));
        let cb_shift = shifts.get(&(res_id, "CB".to_string()));

        if let (Some(&h), Some(&n)) = (h_shift, n_shift) {
            // CA(i) peak - POSITIVE intensity, STRONG (intra)
            if let Some(&ca) = ca_shift {
                lines.push(format!(
                    "         ?-?-?   {:8.3}  {:8.3}  {:8.3}   {}",
                    h, n, ca, INTRA_INTENSITY
                ));
            }

            // CB(i) peak (if not Gly) - NEGATIVE intensity, STRONG (intra)
            if let Some(&cb) = cb_shift {
                lines.push(format!(
                    "         ?-?-?   {:8.3}  {:8.3}  {:8.3}  -{}",
                    h, n, cb, INTRA_INTENSITY
                ));
            }

            // CA(i-1) peak - POSITIVE intensity, WEAK (inter)
            if res_id > 1 {
                if let Some(&ca_prev) = shifts.get(&(res_id - 1, "CA".to_string())) {
                    lines.push(format!(
                        "         ?-?-?   {:8.3}  {:8.3}  {:8.3}   {}",
                        h, n, ca_prev, INTER_INTENSITY
                    ));
                }
            }

            // CB(i-1) peak (if not Gly) - NEGATIVE intensity, WEAK (inter)
            if res_id > 1 {
                if let Some(&cb_prev) = shifts.get(&(res_id - 1, "CB".to_string())) {
                    lines.push(format!(
                        "         ?-?-?   {:8.3}  {:8.3}  {:8.3}  -{}",
                        h, n, cb_prev, INTER_INTENSITY
                    ));
                }
            }
        }
    }

    lines.join("\n") + "\n"
}

/// Generates an HNCO peak list from chemical shift data
fn generate_hnco_peaklist(
    shifts: &HashMap<(u32, String), f64>,
    residues: &[u32],
    _noise: Option<f64>,
) -> String {
    let mut lines = vec!["      Assignment         w1         w2         w3".to_string()];

    for &res_id in residues {
        // BMRB uses "HN" for backbone amide protons
        let h_shift = shifts.get(&(res_id, "HN".to_string())).or_else(|| shifts.get(&(res_id, "H".to_string())));
        let n_shift = shifts.get(&(res_id, "N".to_string()));

        // HNCO gives C'(i-1)
        if res_id > 1 {
            let c_shift = shifts.get(&(res_id - 1, "C".to_string()));

            if let (Some(&h), Some(&n), Some(&c)) = (h_shift, n_shift, c_shift) {
                lines.push(format!(
                    "         ?-?-?   {:8.3}  {:8.3}  {:8.3}",
                    h, n, c
                ));
            }
        }
    }

    lines.join("\n") + "\n"
}

pub fn execute(args: FetchBmrbArgs) -> CliResult<()> {
    // Parse residue range
    let residues = parse_residue_range(&args.residues)?;
    println!("Fetching BMRB entry {} for residues: {:?}", args.bmrb, residues);

    // Fetch chemical shifts and sequence from BMRB
    let runtime = tokio::runtime::Runtime::new()
        .map_err(|e| CliError::RuntimeError(format!("Failed to create async runtime: {}", e)))?;

    let bmrb_data = runtime.block_on(fetch_bmrb_data(args.bmrb))?;
    println!("  - Fetched {} chemical shifts", bmrb_data.shifts.len());
    println!("  - Fetched sequence for {} residues", bmrb_data.sequence.len());

    // Create output directory
    fs::create_dir_all(&args.output).map_err(|e| {
        CliError::IoError(format!("Failed to create output directory: {}", e))
    })?;

    // Generate sequence file (only for requested residues)
    if !bmrb_data.sequence.is_empty() {
        let sequence: String = residues
            .iter()
            .filter_map(|res_id| {
                bmrb_data.sequence.get(res_id)
                    .and_then(|three_letter| three_to_one(three_letter))
            })
            .collect();

        if sequence.is_empty() {
            println!("  - Warning: No sequence data for requested residues");
        } else {
            let seq_path = args.output.join("sequence.txt");
            fs::write(&seq_path, &sequence).map_err(|e| {
                CliError::IoError(format!("Failed to write sequence file: {}", e))
            })?;
            println!("  - Generated {} ({} residues)", seq_path.display(), sequence.len());
        }
    }

    // Generate requested peak lists
    for exp_name in &args.experiments {
        let exp_lower = exp_name.to_lowercase();
        let filename = format!("{}.list", exp_lower);
        let output_path = args.output.join(&filename);

        let peaklist = match exp_lower.as_str() {
            "hsqc" => generate_hsqc_peaklist(&bmrb_data.shifts, &residues, args.noise),
            "hncacb" => generate_hncacb_peaklist(&bmrb_data.shifts, &residues, args.noise),
            "hnco" => generate_hnco_peaklist(&bmrb_data.shifts, &residues, args.noise),
            _ => {
                return Err(CliError::InvalidInput(format!(
                    "Unsupported experiment: {}. Use hsqc, hncacb, or hnco.",
                    exp_name
                )));
            }
        };

        fs::write(&output_path, peaklist).map_err(|e| {
            CliError::IoError(format!("Failed to write peak list {}: {}", filename, e))
        })?;

        println!("  - Generated {}", output_path.display());
    }

    println!("\nDone! Files written to {}", args.output.display());
    Ok(())
}
