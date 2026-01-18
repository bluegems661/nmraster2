//! Train-KDE command - rebuild KDE models from BMRB data

use clap::Parser;
use std::path::PathBuf;
use tracing::info;

use crate::error::{CliError, CliResult};

#[derive(Parser)]
pub struct TrainKdeArgs {
    /// Path to BMRB chemical shift data (Parquet format)
    #[arg(long)]
    pub bmrb_data: PathBuf,

    /// Output directory for trained KDE models
    #[arg(short, long)]
    pub output: PathBuf,

    /// Minimum number of samples per amino acid (default: 100)
    #[arg(long, default_value = "100")]
    pub min_samples: usize,
}

pub fn execute(args: TrainKdeArgs) -> CliResult<()> {
    info!("Starting KDE model training");
    info!("  BMRB data: {}", args.bmrb_data.display());
    info!("  Output directory: {}", args.output.display());
    info!("  Minimum samples: {}", args.min_samples);

    // Check input exists
    if !args.bmrb_data.exists() {
        return Err(CliError::FileNotFound(
            args.bmrb_data.display().to_string(),
        ));
    }

    // Create output directory
    std::fs::create_dir_all(&args.output)?;

    // TODO: Implement actual KDE training
    // This would involve:
    // 1. Load chemical shifts from Parquet file
    // 2. For each amino acid:
    //    a. Extract all observed shifts for each atom type
    //    b. Filter by minimum samples
    //    c. Train multivariate KDE
    //    d. Save to binary file
    //
    // The actual training logic exists in scripts/train_kde_models.rs
    // We should refactor that into a library function

    info!("⚠ KDE training not yet implemented in CLI");
    info!("  Please use the train_kde_models binary directly:");
    info!("  cargo run --bin train_kde_models");

    Err(CliError::TrainingFailed(
        "KDE training not yet implemented in CLI. Use train_kde_models binary.".to_string(),
    ))
}
