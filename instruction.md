# NMrASTER CLI Instructions

NMrASTER (NMR Resonance Assignment using Soft clustering, Topology, Evidence Reasoning) is a command-line tool for automated protein backbone resonance assignment from NMR spectroscopy data.

## Quick Start

```bash
# Build the release binary
cargo build --release

# Run your first assignment
./target/release/nmraster assign \
    --sequence protein.fasta \
    --peaks hsqc.list hncacb.list hnco.list \
    --experiments data/experiments/hsqc.toml data/experiments/hncacb.toml data/experiments/hnco.toml \
    --kde-models data/kde_models \
    --output assignments.nef
```

## Building

### Prerequisites
- Rust 1.70+ with Cargo

### Build Commands

```bash
# Debug build (faster compilation, slower runtime)
cargo build

# Release build (optimized, recommended for production)
cargo build --release

# Run tests
cargo test
```

The binary will be at `./target/release/nmraster` (or `./target/debug/nmraster` for debug builds).

## Global Flags

These flags work with all commands:

| Flag | Description |
|------|-------------|
| `-v, --verbose` | Enable info-level logging |
| `-d, --debug` | Enable debug-level logging |
| `-h, --help` | Show help message |
| `-V, --version` | Show version |

## Commands

### `assign` - Run Backbone Assignment

The primary workflow command. Assigns NMR peaks to protein backbone residues.

```bash
nmraster assign [OPTIONS] --sequence <PATH> --peaks <PATH>... --experiments <PATH>... --kde-models <PATH> --output <PATH>
```

#### Required Arguments

| Argument | Description |
|----------|-------------|
| `--sequence <PATH>` | Protein sequence file (FASTA or plain text) |
| `--peaks <PATH>...` | Peak list files (one per experiment) |
| `--experiments <PATH>...` | Experiment definition TOML files (must match peak count) |
| `--kde-models <PATH>` | Directory containing trained KDE models |
| `-o, --output <PATH>` | Output NEF file path |

#### Optional Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--topologies <PATH>` | `data/topologies` | Amino acid topology directory |
| `--schedule <SCHEDULE>` | `default` | Annealing schedule: `default`, `fast`, or `tight` |
| `--max-bp-iterations <N>` | `100` | Belief propagation iterations per stage |
| `--min-confidence <FLOAT>` | `0.5` | Confidence threshold (0.0-1.0) |

#### Example

```bash
nmraster assign \
    --sequence examples/bmrb_test/ubiquitin_sequence.txt \
    --peaks examples/bmrb_test/hsqc.list \
           examples/bmrb_test/hncacb.list \
           examples/bmrb_test/hnco.list \
    --experiments data/experiments/hsqc.toml \
                  data/experiments/hncacb.toml \
                  data/experiments/hnco.toml \
    --kde-models data/kde_models \
    --output assignment.nef \
    --schedule default \
    --min-confidence 0.6 \
    -v
```

### `export` - Convert Peak List Formats

Convert between different NMR peak list formats.

```bash
nmraster export [OPTIONS] --input <PATH> --output <PATH>
```

#### Arguments

| Argument | Description |
|----------|-------------|
| `-i, --input <PATH>` | Input peak list file |
| `-o, --output <PATH>` | Output file |
| `--format <FORMAT>` | Output format: `nef`, `sparky`, `nmrpipe`, `ccpn` (auto-detected from extension) |
| `--experiment-name <NAME>` | Experiment name for peak list (default: `HSQC`) |

#### Supported Formats

| Format | Extension | Read | Write |
|--------|-----------|------|-------|
| Sparky | `.list` | Yes | Partial |
| NMRPipe | `.tab` | Yes | Partial |
| CCPN | `.peaks` | Yes | Partial |
| NEF | `.nef` | Yes | Yes |

#### Example

```bash
nmraster export \
    --input peaks.list \
    --output peaks.nef \
    --format nef
```

### `fetch-bmrb` - Download BMRB Data

Download peak lists and protein sequence from the BMRB database. This is useful for testing the assignment pipeline with known reference data.

```bash
nmraster fetch-bmrb --bmrb <ID> --residues <RANGE> --experiments <LIST> [OPTIONS]
```

#### Arguments

| Argument | Description |
|----------|-------------|
| `--bmrb <ID>` | BMRB entry ID (e.g., `5432` for ubiquitin, `6457` for S100B) |
| `--residues <RANGE>` | Residue selection: `1-10`, `5,7,10-15` |
| `--experiments <LIST>` | Comma-separated experiments: `hsqc,hncacb,hnco` |
| `--output <DIR>` | Output directory (default: current directory) |
| `--noise <PPM>` | Add noise to shifts for testing (optional) |

#### Supported Experiments

`hsqc`, `hncacb`, `hnco`

#### Output Files

The command generates:
- `sequence.txt` - Protein sequence in 1-letter code
- `hsqc.list` - 2D HSQC peak list (if requested)
- `hncacb.list` - 3D HNCACB peak list (if requested)
- `hnco.list` - 3D HNCO peak list (if requested)

#### Example

```bash
nmraster fetch-bmrb \
    --bmrb 6457 \
    --residues 1-10 \
    --experiments hsqc,hncacb,hnco \
    --output ./bmrb_6457
```

### `validate` - Validate Assignments

Compare predicted assignments against reference data.

**Status: Not yet implemented (Phase 5)**

```bash
nmraster validate --reference <PATH> --predicted <PATH> [OPTIONS]
```

#### Arguments

| Argument | Description |
|----------|-------------|
| `--reference <PATH>` | Ground truth NEF file |
| `--predicted <PATH>` | Predicted NEF file from `assign` |
| `-o, --output <PATH>` | Output report file (optional) |
| `--min-confidence <FLOAT>` | Confidence threshold (default: `0.5`) |

### `train-kde` - Train KDE Models

Train kernel density estimation models from BMRB data.

**Status: CLI interface in progress**

For model training, use the standalone binary:

```bash
cargo run --release --bin train_kde_models
```

## Input File Formats

### Peak Lists

**Sparky format** (`.list`):
```
      Assignment         w1         w2        Volume
       G10N-H      118.523      8.123   2.345e+06
       A11N-H      122.789      8.456   1.567e+06
```

**NMRPipe format** (`.tab`): Tab-separated with INDEX and DATA columns

**CCPN format** (`.peaks`): CCPN Analysis export format

### Sequence Files

Plain text or FASTA format:
```
MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG
```

Or FASTA:
```
>ubiquitin
MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG
```

## Output

### NEF Format

The output is a NEF (NMR Exchange Format) file containing:

- **Molecular system**: Protein sequence
- **Chemical shift list**: Assigned positions with shifts
- **Confidence scores**: Encoded as uncertainty values (lower = higher confidence)

## Data Requirements

### Experiment Definitions

Located in `data/experiments/`. Available experiments:

| File | Experiment | Dimensions |
|------|------------|------------|
| `hsqc.toml` | 15N-HSQC | 2D (H, N) |
| `hnca.toml` | HNCA | 3D (H, N, CA) |
| `hncacb.toml` | HNCACB | 3D (H, N, CA/CB) |
| `hnco.toml` | HNCO | 3D (H, N, CO) |
| `hn_co_ca.toml` | HN(CO)CA | 3D |
| `hn_ca_co.toml` | HN(CA)CO | 3D |
| `hn_co_cacb.toml` | HN(CO)CACB | 3D |
| `cc_co_nh.toml` | CC(CO)NH | 3D |
| `hbha_co_nh.toml` | HBHA(CO)NH | 3D |
| `hcch_tocsy.toml` | HCCH-TOCSY | 3D |
| `c_hsqc.toml` | 13C-HSQC | 2D |
| `n_tocsy_hsqc.toml` | N-TOCSY-HSQC | 3D |

### KDE Models

Pre-trained models for chemical shift probability distributions. Located in `data/kde_models/` or train your own from BMRB data.

### Topologies

Amino acid definitions in `data/topology/`. One TOML file per amino acid defining atom connectivity.

## Typical Workflow

### Option A: Using Your Own Data

1. **Prepare input data**:
   - Protein sequence file (FASTA or plain text)
   - Peak lists from 2-4 experiments (HSQC + 3D experiments)

2. **Run assignment**:
   ```bash
   nmraster assign \
       --sequence myprotein.fasta \
       --peaks hsqc.list hncacb.list hnco.list \
       --experiments data/experiments/hsqc.toml \
                     data/experiments/hncacb.toml \
                     data/experiments/hnco.toml \
       --kde-models data/kde_models \
       --output assignments.nef \
       -v
   ```

3. **Review output**: Open the NEF file to examine assignments and confidence scores.

### Option B: Testing with BMRB Data

1. **Fetch data from BMRB**:
   ```bash
   nmraster fetch-bmrb \
       --bmrb 6457 \
       --residues 1-20 \
       --experiments hsqc,hncacb,hnco \
       --output ./test_data
   ```
   This creates `sequence.txt`, `hsqc.list`, `hncacb.list`, and `hnco.list`.

2. **Run assignment**:
   ```bash
   nmraster assign \
       --sequence ./test_data/sequence.txt \
       --peaks ./test_data/hsqc.list \
              ./test_data/hncacb.list \
              ./test_data/hnco.list \
       --experiments data/experiments/hsqc.toml \
                     data/experiments/hncacb.toml \
                     data/experiments/hnco.toml \
       --kde-models data/kde_models \
       --output ./test_data/assignments.nef \
       -v
   ```

3. **Review output**: Compare the NEF assignments against the known BMRB shifts.

## Annealing Schedules

The assignment uses progressive tolerance annealing:

| Schedule | Description | Stages |
|----------|-------------|--------|
| `default` | Balanced accuracy/speed | 5 stages |
| `fast` | Fewer iterations, quicker | 3 stages |
| `tight` | Stricter tolerances | 5 stages |

Tolerance progression (default):
- Stage 1: H +/-0.10, N +/-1.0 ppm (loose)
- Stage 3: H +/-0.05, N +/-0.5 ppm (medium)
- Stage 5: H +/-0.03, N +/-0.3 ppm (tight)

## Troubleshooting

### Common Issues

**"No KDE models found"**: Ensure `--kde-models` points to directory with trained models.

**"Peak/experiment count mismatch"**: Number of `--peaks` files must equal number of `--experiments` files.

**"Unknown experiment"**: Check experiment TOML file exists and is valid.

**Low assignment confidence**: Try:
- Adding more experiment types
- Using `--schedule tight` for stricter matching
- Lowering `--min-confidence` to see more assignments

### Debug Mode

Use `-d` flag for detailed logging:

```bash
nmraster assign ... -d
```

This shows belief propagation iterations, peak clustering, and probability calculations.
