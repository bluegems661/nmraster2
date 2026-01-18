//! Dump KDE model data to JSON for visualization
//!
//! Usage: cargo run --example dump_kde -- data/kde_models/ALA.kde CA HA

use nmraster_statistics::kde::storage::TrainedKDE;
use serde_json::json;
use std::env;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!("Usage: {} <kde_file> [atom1] [atom2]", args[0]);
        eprintln!("Example: {} data/kde_models/ALA.kde CA HA", args[0]);
        std::process::exit(1);
    }

    let path = &args[1];
    let kde = TrainedKDE::load(path)?;

    // Get multivariate KDE data
    let mv_kde = kde.get_multivariate();
    let atoms = mv_kde.atom_names();
    let bandwidths = mv_kde.bandwidths();

    // If specific atoms requested, dump just those pairs
    if args.len() >= 4 {
        let atom1 = &args[2];
        let atom2 = &args[3];

        if let Some((data1, data2)) = mv_kde.get_atom_data(atom1, atom2) {
            let output = json!({
                "amino_acid": kde.metadata.atoms.first().map(|_| path.split('/').last().unwrap_or("").replace(".kde", "")),
                "n_samples": kde.metadata.n_samples,
                "atom1": atom1,
                "atom2": atom2,
                "data1": data1,
                "data2": data2,
                "bandwidth1": bandwidths[atoms.iter().position(|a| a == atom1).unwrap()],
                "bandwidth2": bandwidths[atoms.iter().position(|a| a == atom2).unwrap()],
            });
            println!("{}", serde_json::to_string(&output)?);
        } else {
            eprintln!("Atoms not found. Available: {:?}", atoms);
            std::process::exit(1);
        }
    } else {
        // Dump metadata only
        let output = json!({
            "amino_acid": path.split('/').last().unwrap_or("").replace(".kde", ""),
            "n_samples": kde.metadata.n_samples,
            "atoms": atoms,
            "bandwidths": bandwidths,
        });
        println!("{}", serde_json::to_string_pretty(&output)?);
    }

    Ok(())
}
