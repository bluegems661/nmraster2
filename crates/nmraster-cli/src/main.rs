//! NMrASTER CLI - Command-line interface for NMR resonance assignment
//!
//! # Commands
//!
//! - `nmraster assign` - Run backbone assignment on NMR data
//! - `nmraster validate` - Perform target-decoy FDR analysis
//! - `nmraster export` - Convert between peak list formats
//! - `nmraster train-kde` - Rebuild KDE models from BMRB data
//!
//! # Example Usage
//!
//! ```bash
//! # Basic assignment workflow
//! nmraster assign \
//!     --sequence protein.fasta \
//!     --peaks hsqc.list hnca.list hncacb.list \
//!     --experiments experiments/hsqc.toml experiments/hnca.toml experiments/hncacb.toml \
//!     --kde-models data/kde_models/ \
//!     --output assignment.nef
//!
//! # Export peak list to different format
//! nmraster export --input hsqc.list --output hsqc.nef --format nef
//!
//! # Train KDE models from BMRB
//! nmraster train-kde --bmrb-data bmrb_shifts.parquet --output kde_models/
//! ```

use clap::{Parser, Subcommand};
use tracing_subscriber::EnvFilter;

mod commands;
mod error;

use error::CliResult;

/// NMrASTER - Unified NMR Assignment Platform
#[derive(Parser)]
#[command(name = "nmraster")]
#[command(version, about, long_about = None)]
struct Cli {
    #[command(subcommand)]
    command: Commands,

    /// Enable verbose logging
    #[arg(short, long, global = true)]
    verbose: bool,

    /// Enable debug logging
    #[arg(short, long, global = true)]
    debug: bool,
}

#[derive(Subcommand)]
enum Commands {
    /// Run backbone assignment on NMR data
    Assign(commands::assign::AssignArgs),

    /// Perform target-decoy FDR analysis
    Validate(commands::validate::ValidateArgs),

    /// Convert between peak list formats
    Export(commands::export::ExportArgs),

    /// Rebuild KDE models from BMRB data
    TrainKde(commands::train_kde::TrainKdeArgs),

    /// Fetch peak lists from BMRB entries
    FetchBmrb(commands::fetch_bmrb::FetchBmrbArgs),
}

fn main() -> CliResult<()> {
    let cli = Cli::parse();

    // Initialize logging
    let filter = if cli.debug {
        EnvFilter::new("debug")
    } else if cli.verbose {
        EnvFilter::new("info")
    } else {
        EnvFilter::new("warn")
    };

    tracing_subscriber::fmt()
        .with_env_filter(filter)
        .with_target(false)
        .init();

    // Execute command
    match cli.command {
        Commands::Assign(args) => commands::assign::execute(args),
        Commands::Validate(args) => commands::validate::execute(args),
        Commands::Export(args) => commands::export::execute(args),
        Commands::TrainKde(args) => commands::train_kde::execute(args),
        Commands::FetchBmrb(args) => commands::fetch_bmrb::execute(args),
    }
}
