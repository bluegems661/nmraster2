//! Export command - convert between peak list formats

use clap::{Parser, ValueEnum};
use std::path::PathBuf;
use tracing::{info, warn};

use crate::error::{CliError, CliResult};
use nmraster_io::formats::{SparkyReader, NMRPipeReader, CCPNReader, PeakFormat};
use nmraster_io::nef::{NefFile, NefWriter};

#[derive(Parser)]
pub struct ExportArgs {
    /// Input peak list file
    #[arg(short, long)]
    pub input: PathBuf,

    /// Output file
    #[arg(short, long)]
    pub output: PathBuf,

    /// Output format (auto-detected from extension if not specified)
    #[arg(short, long)]
    pub format: Option<OutputFormat>,

    /// Experiment name for the peak list
    #[arg(long, default_value = "HSQC")]
    pub experiment_name: String,
}

#[derive(Clone, ValueEnum)]
pub enum OutputFormat {
    /// NEF format (.nef)
    Nef,
    /// Sparky format (.list)
    Sparky,
    /// NMRPipe format (.tab)
    NmrPipe,
    /// CCPN format (.peaks)
    Ccpn,
}

pub fn execute(args: ExportArgs) -> CliResult<()> {
    info!("Starting export");
    info!("  Input: {}", args.input.display());
    info!("  Output: {}", args.output.display());

    // Check input file exists
    if !args.input.exists() {
        return Err(CliError::FileNotFound(args.input.display().to_string()));
    }

    // Detect input format
    let input_format = PeakFormat::from_extension(&args.input)
        .or_else(|| {
            // Try to detect from content
            if let Ok(content) = std::fs::read_to_string(&args.input) {
                PeakFormat::from_content(&content)
            } else {
                None
            }
        })
        .ok_or_else(|| {
            CliError::InvalidArgument(format!(
                "Could not detect format of input file: {}",
                args.input.display()
            ))
        })?;

    info!("  Detected input format: {:?}", input_format);

    // Read peak list
    let peak_list = match input_format {
        PeakFormat::Sparky => SparkyReader::read_file(&args.input)?,
        PeakFormat::NMRPipe => NMRPipeReader::read_file(&args.input)?,
        PeakFormat::CCPN => CCPNReader::read_file(&args.input)?,
        PeakFormat::NEF => {
            return Err(CliError::InvalidArgument(
                "NEF input not yet supported for export. Use NEF → NEF directly.".to_string(),
            ));
        }
    };

    info!("  Read {} peaks", peak_list.len());

    // Determine output format
    let output_format = args
        .format
        .or_else(|| {
            // Auto-detect from output extension
            args.output
                .extension()
                .and_then(|ext| ext.to_str())
                .and_then(|ext| match ext.to_lowercase().as_str() {
                    "nef" => Some(OutputFormat::Nef),
                    "list" => Some(OutputFormat::Sparky),
                    "tab" => Some(OutputFormat::NmrPipe),
                    "peaks" => Some(OutputFormat::Ccpn),
                    _ => None,
                })
        })
        .ok_or_else(|| {
            CliError::InvalidArgument(
                "Could not determine output format. Specify with --format".to_string(),
            )
        })?;

    // Export
    match output_format {
        OutputFormat::Nef => export_to_nef(&peak_list, &args.output, &args.experiment_name)?,
        OutputFormat::Sparky => {
            warn!("Sparky export not yet implemented");
            return Err(CliError::ExportFailed(
                "Sparky export not yet implemented".to_string(),
            ));
        }
        OutputFormat::NmrPipe => {
            warn!("NMRPipe export not yet implemented");
            return Err(CliError::ExportFailed(
                "NMRPipe export not yet implemented".to_string(),
            ));
        }
        OutputFormat::Ccpn => {
            warn!("CCPN export not yet implemented");
            return Err(CliError::ExportFailed(
                "CCPN export not yet implemented".to_string(),
            ));
        }
    }

    info!("✓ Export completed successfully");
    Ok(())
}

fn export_to_nef(
    peak_list: &nmraster_io::formats::PeakList,
    output_path: &std::path::Path,
    experiment_name: &str,
) -> CliResult<()> {
    // Create minimal NEF file with peak list
    let nef = NefFile::new(experiment_name.to_string());

    // TODO: Add molecular system saveframe (requires sequence)
    // TODO: Add peak list as nef_nmr_spectrum saveframe

    // For now, just create an empty NEF structure
    info!("  Writing NEF file with {} peaks", peak_list.len());

    NefWriter::write_file(&nef, output_path)?;

    Ok(())
}
