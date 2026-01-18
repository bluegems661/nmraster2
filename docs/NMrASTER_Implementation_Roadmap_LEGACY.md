# NMrASTER: Unified NMR Assignment Platform

## Implementation Roadmap & Technical Specification

**Version 1.0 | January 2026**

---

## Executive Summary

NMrASTER is a novel, unified NMR protein assignment platform built in Rust that treats assignment as a single probabilistic inference problem rather than a fragmented pipeline. The system combines factor graphs with belief propagation, BMRB-derived chemical shift statistics, and a comprehensive experiment library to achieve fully automated backbone and sidechain assignment from peak lists.

### Key Innovations

1. **Observation-based unified assignment**: Every peak is a factor graph observation processed simultaneously
2. **Coarse-to-fine tolerance annealing**: Progressive tightening from broad chemical shift windows to optimal linewidth
3. **Joint KDE spin system typing**: Multi-atom probability distributions for amino acid classification
4. **Extensible experiment library**: Physical descriptors for each dimension enabling automatic inter/intra residue matching
5. **Hybrid inference**: Factor graphs + Convex Combination BP + Hungarian extraction for guaranteed convergence

### Target Performance

- Process 200-residue proteins with ~2000 peaks in <10 seconds on Apple M3
- Achieve >95% backbone assignment accuracy on well-resolved spectra
- Provide calibrated uncertainty estimates via target-decoy FDR

---

## Critical Design Principles

### PRINCIPLE 1: KDE-Only Chemical Shift Knowledge (NO HARDCODED RANGES)

**This is the most important design principle of the entire system.**

All chemical shift knowledge MUST come from BMRB-derived Kernel Density Estimate (KDE) distributions. 

**NEVER use:**
- Hardcoded chemical shift ranges like `(50.0, 60.0)` for CA
- If-else chains checking shift values against constants
- Lookup tables with mean/std values for filtering
- Any form of `shift > X && shift < Y` logic for amino acid typing

**ALWAYS use:**
- `KernelDensityEstimate::log_density(shift)` for probability evaluation
- Product of marginal KDEs for spin system typing
- KDE-derived tolerances for peak matching

**Why this matters:**
1. Chemical shifts are NOT uniformly distributed within ranges
2. Distributions overlap significantly between amino acid types
3. Secondary structure, pH, temperature affect shifts - KDEs capture this variance
4. Hardcoded ranges throw away discriminative information at distribution tails
5. KDEs naturally handle rare amino acids with limited data (wider bandwidth)

**Example of WRONG approach:**
```rust
// âŒ NEVER DO THIS
fn is_glycine(ca_shift: f64) -> bool {
    ca_shift > 43.0 && ca_shift < 47.0  // WRONG: hardcoded range
}

fn classify_amino_acid(ca: f64, cb: Option<f64>) -> AminoAcid {
    if cb.is_none() { return AminoAcid::Gly; }  // WRONG: rule-based
    let cb = cb.unwrap();
    if cb < 25.0 { return AminoAcid::Ala; }     // WRONG: hardcoded threshold
    // ... more rules
}
```

**Example of CORRECT approach:**
```rust
// âœ… ALWAYS DO THIS
fn classify_amino_acid(
    shifts: &HashMap<AtomName, f64>,
    kde_library: &KDELibrary,
    sequence_counts: &HashMap<AminoAcid, usize>,
) -> HashMap<AminoAcid, f64> {
    let mut log_probs = HashMap::new();
    
    for aa in AminoAcid::all() {
        let prior = sequence_counts.get(&aa).copied().unwrap_or(0) as f64;
        if prior == 0.0 { continue; }
        
        let mut log_prob = prior.ln();
        
        for (atom, &shift) in shifts {
            if let Some(kde) = kde_library.get(aa, atom) {
                log_prob += kde.log_density(shift);  // KDE evaluation
            }
        }
        
        log_probs.insert(aa, log_prob);
    }
    
    normalize_log_probs(log_probs)  // Returns probability distribution
}
```

### PRINCIPLE 2: Tolerances Derived from KDE Bandwidth

Chemical shift matching tolerances should be derived from KDE properties, not hardcoded:

```rust
// âœ… CORRECT: Tolerance from KDE bandwidth
fn matching_tolerance(kde: &KernelDensityEstimate, confidence: f64) -> f64 {
    // Use bandwidth as base tolerance, scaled by desired confidence
    kde.bandwidth * confidence_to_sigma(confidence)
}

// âŒ WRONG: Hardcoded tolerance
const H_TOLERANCE: f64 = 0.02;  // Never do this
const N_TOLERANCE: f64 = 0.3;   // Never do this
```

### PRINCIPLE 3: All Probabilities Flow Through Factor Graph

Every decision in the assignment process should be represented as a factor in the factor graph:
- Chemical shift likelihoods â†’ Unary factors using KDE evaluation
- Sequential connectivity â†’ Pairwise factors
- Amino acid count constraints â†’ Global factors
- Peak grouping â†’ Consistency factors

No "pre-filtering" or "rule-based pruning" outside the factor graph.

---

## Project Architecture Overview

```
nmraster/
â”œâ”€â”€ crates/
â”‚   â”œâ”€â”€ nmraster-core/           # Core data structures & traits
â”‚   â”œâ”€â”€ nmraster-topology/       # Amino acid topology & NEF atoms
â”‚   â”œâ”€â”€ nmraster-experiments/    # Pulse program library
â”‚   â”œâ”€â”€ nmraster-statistics/     # BMRB KDE distributions
â”‚   â”œâ”€â”€ nmraster-inference/      # Factor graph & BP engine
â”‚   â”œâ”€â”€ nmraster-io/             # NEF/NMR-STAR/peak list I/O
â”‚   â””â”€â”€ nmraster-cli/            # Command-line interface
â”œâ”€â”€ data/
â”‚   â”œâ”€â”€ topology/                 # Amino acid definitions
â”‚   â”œâ”€â”€ experiments/              # Experiment definitions (TOML)
â”‚   â””â”€â”€ statistics/               # Cached BMRB KDE data
â””â”€â”€ tests/
    â””â”€â”€ fixtures/                 # Test data from BMRB
```

---

## Phase 1: Foundation (Weeks 1-4)

### Milestone 1.1: Project Scaffolding & Core Types (Week 1)

**Deliverables:**
- Cargo workspace with all crate stubs
- Core type definitions
- Basic error handling infrastructure

**Key Types in `nmraster-core`:**

```rust
/// NEF-compliant atom identifier
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct AtomId {
    pub chain_code: String,
    pub sequence_code: i32,
    pub residue_name: AminoAcid,
    pub atom_name: AtomName,
}

/// Chemical shift observation from a spectrum
#[derive(Debug, Clone)]
pub struct ChemicalShift {
    pub value: f64,
    pub error: Option<f64>,
    pub atom_id: Option<AtomId>,  // None if unassigned
}

/// N-dimensional peak observation
#[derive(Debug, Clone)]
pub struct Peak {
    pub id: PeakId,
    pub dimensions: Vec<PeakDimension>,
    pub intensity: f64,
    pub volume: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct PeakDimension {
    pub chemical_shift: f64,
    pub linewidth: Option<f64>,
    pub assignment: Option<AtomId>,
}

/// Spin system: collection of chemical shifts for one residue
#[derive(Debug, Clone)]
pub struct SpinSystem {
    pub id: SpinSystemId,
    pub shifts: HashMap<AtomName, ChemicalShift>,
    pub residue_type_probabilities: HashMap<AminoAcid, f64>,
    pub sequence_position: Option<i32>,
}
```

### Milestone 1.2: Amino Acid Topology (Weeks 1-2)

**Deliverables:**
- Complete NEF atom naming implementation for all 20 standard amino acids
- Topology graph structure (atom connectivity, bond types)
- Support for stereospecific (HB2/HB3), non-stereospecific (HBx/HBy), and degenerate (HB%) naming
- Protonation state variants (N-term, C-term, His tautomers, etc.)

**NEF Atom Name Categories:**

| Category | Pattern | Example | Description |
|----------|---------|---------|-------------|
| Backbone | H, N, CA, HA, C, O | - | Universal backbone atoms |
| Stereospecific | Xn (n=2,3) | HB2, HB3 | Assigned prochiral |
| Non-stereospecific | Xx, Xy | HBx, HBy | Unassigned prochiral |
| Degenerate | X% | HB%, HG% | Overlapped/equivalent |
| Methyl | Xn% | HG1%, HG2% | Methyl group protons |

**Data Structure:**

```rust
/// Amino acid topology definition
#[derive(Debug, Clone)]
pub struct AminoAcidTopology {
    pub code: AminoAcid,
    pub atoms: HashMap<AtomName, AtomDefinition>,
    pub bonds: Vec<Bond>,
    pub chi_angles: Vec<ChiAngle>,
}

#[derive(Debug, Clone)]
pub struct AtomDefinition {
    pub name: AtomName,
    pub element: Element,
    pub hybridization: Hybridization,
    pub stereo_partner: Option<AtomName>,  // For prochiral atoms
    pub equivalent_group: Option<String>,   // For degenerate atoms (e.g., "HB%")
    // NOTE: NO hardcoded shift ranges here - ALL chemical shift knowledge
    // comes from BMRB-derived KDE distributions in nmraster-statistics
}

/// Atom naming with NEF conventions
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum AtomName {
    // Backbone
    H, N, CA, HA, HA2, HA3, C, O,
    // Generic sidechain pattern
    Named(String),  // e.g., "CB", "HB2", "HBx", "HB%"
}

impl AtomName {
    /// Check if this is a wildcard/degenerate name
    pub fn is_degenerate(&self) -> bool;
    
    /// Get all concrete atoms this name could refer to
    pub fn expand(&self, topology: &AminoAcidTopology) -> Vec<AtomName>;
    
    /// Check if two atom names could refer to the same atom
    pub fn matches(&self, other: &AtomName) -> bool;
}
```

**Topology Files (TOML format):**

```toml
# data/topology/ala.toml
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
name = "CB"
element = "C"
hybridization = "sp3"

[[atoms]]
name = "HB%"  # Methyl - always degenerate
element = "H"
attached_to = "CB"
multiplicity = 3
equivalent_atoms = ["HB1", "HB2", "HB3"]

[[atoms]]
name = "C"
element = "C"
hybridization = "sp2"

[[atoms]]
name = "O"
element = "O"

[[bonds]]
atom1 = "N"
atom2 = "CA"

[[bonds]]
atom1 = "CA"
atom2 = "CB"

# ... etc
```

### Milestone 1.3: Experiment Library Foundation (Weeks 2-4)

**Deliverables:**
- Experiment definition schema with physical dimension descriptors
- All 12 specified experiments implemented
- Inter/intra residue transfer pathway encoding
- Amino acid filtering support (e.g., aromatic-only experiments)
- Extensible design for 4D+ experiments

**J-Coupling Constants (Critical for understanding magnetization pathways):**

| Coupling | Value (Hz) | Used In | Notes |
|----------|------------|---------|-------|
| Â¹J(N-H) | ~92 | All HN-detected | INEPT transfer |
| Â¹J(N-CÎ±) | ~11 | HNCA (intra) | Stronger, same residue |
| Â²J(N-CÎ±) | ~7 | HNCA (inter) | Weaker, preceding residue |
| Â¹J(N-C') | ~15 | HNCO, HN(CO)CA | Through carbonyl |
| Â¹J(CÎ±-C') | ~55 | HN(CO)CA, HN(CA)CO | Aliphatic-carbonyl |
| Â¹J(CÎ±-CÎ²) | ~35 | HNCACB | Branching to sidechain |
| Â¹J(CÎ±-HÎ±) | ~140 | HBHA(CO)NH | Direct C-H |
| Â¹J(C-C) aliphatic | ~35 | HCCH-TOCSY | Sidechain TOCSY |

**Core Experiment Types:**

| Experiment | Dims | Nuclei | Intra Atoms | Inter Atoms | Notes |
|------------|------|--------|-------------|-------------|-------|
| 2D 15N-HSQC | 2 | H, N | H, N | - | Root spectrum |
| 3D HNCA | 3 | H, N, C | CA(i) | CA(i-1) | Intra ~2x stronger |
| 3D HN(CO)CA | 3 | H, N, C | - | CA(i-1) | Inter only |
| 3D HN(CA)CO | 3 | H, N, C | C'(i) | C'(i-1) | Intra ~2x stronger |
| 3D HNCO | 3 | H, N, C | - | C'(i-1) | Inter only, highest sensitivity |
| 3D HNCACB | 3 | H, N, C | CA(i), CB(i) | CA(i-1), CB(i-1) | **CA positive, CB negative** |
| 3D HN(CO)CACB | 3 | H, N, C | - | CA(i-1), CB(i-1) | Inter only, signed |
| 2D 13C-HSQC | 2 | H, C | All HC pairs | - | Sidechain anchor |
| 3D CC(CO)NH | 3 | H, N, C | - | All C(i-1) | TOCSY carbons |
| 3D HCCH-TOCSY | 3 | H, C, H | All HC(i) | - | Sidechain only |
| 3D 15N-TOCSY-HSQC | 3 | H, N, H | All H(i) | - | Through-bond H |
| 3D HBHA(CO)NH | 3 | H, N, H | - | HA(i-1), HB(i-1) | Inter only |

**Sign Convention for HNCACB/CBCA(CO)NH:**
- **CÎ± peaks: POSITIVE** (same phase as HSQC diagonal)
- **CÎ² peaks: NEGATIVE** (inverted phase)
- This allows automatic CA vs CB discrimination during peak picking
- Exception: Glycine has no CÎ², only CÎ± (may appear negative in some implementations)

**Experiment Definition Schema:**

```rust
/// Physical description of what a dimension measures
#[derive(Debug, Clone)]
pub struct DimensionDescriptor {
    pub nucleus: Nucleus,           // H, C, N
    pub isotope: u8,                // 1, 13, 15
    pub atom_selection: AtomSelector,
    pub residue_offset: ResidueOffset,  // Intra (0) or Inter (-1, +1)
    pub transfer_type: TransferType,
}

#[derive(Debug, Clone)]
pub enum AtomSelector {
    Specific(Vec<AtomName>),        // e.g., [CA] or [CA, CB]
    ByElement(Element),             // All carbons, all protons
    ByRegion(ChemicalShiftRegion),  // Aliphatic, aromatic, etc.
    Pattern(String),                // Regex-like: "H[ABDEG]*"
}

#[derive(Debug, Clone)]
pub enum ResidueOffset {
    Intra,                          // Same residue (i)
    Inter(i32),                     // Offset residue (i-1, i+1)
    Both { intra_weight: f64 },     // Both with relative intensity
}

#[derive(Debug, Clone)]
pub enum TransferType {
    OneBond,                        // J-coupling (HSQC)
    TwoBond,                        // 2J
    Relay,                          // Through intermediate (HNCA via CO)
    TOCSY,                          // Isotropic mixing
    NOE,                            // Through-space
}

/// Complete experiment definition
#[derive(Debug, Clone)]
pub struct ExperimentDefinition {
    pub name: String,
    pub dimensions: Vec<DimensionDescriptor>,
    pub amino_acid_filter: Option<AminoAcidFilter>,
    pub sign_pattern: Option<SignPattern>,  // For HNCACB: CA+, CB-
    pub minimum_labeling: LabelingScheme,
    pub magnetization_pathway: Vec<MagnetizationStep>,
}

#[derive(Debug, Clone)]
pub struct AminoAcidFilter {
    pub included: Option<HashSet<AminoAcid>>,
    pub excluded: Option<HashSet<AminoAcid>>,
}

/// Sign patterns for experiments like HNCACB
#[derive(Debug, Clone)]
pub struct SignPattern {
    pub dimension: usize,
    pub positive: Vec<AtomName>,  // CA
    pub negative: Vec<AtomName>,  // CB
}
```

**Experiment Definition File (TOML):**

```toml
# data/experiments/hnca.toml
[experiment]
name = "HNCA"
full_name = "3D HNCA"
dimensions = 3
minimum_labeling = ["15N", "13C"]

[[dimensions]]
index = 0
nucleus = "1H"
atom_selection = { specific = ["H"] }
residue_offset = "intra"
transfer_type = "onebond"

[[dimensions]]
index = 1
nucleus = "15N"
atom_selection = { specific = ["N"] }
residue_offset = "intra"
transfer_type = "onebond"

[[dimensions]]
index = 2
nucleus = "13C"
atom_selection = { specific = ["CA"] }
residue_offset = { both = { intra_weight = 0.7 } }  # Stronger intra
transfer_type = "relay"

[magnetization_pathway]
steps = ["H", "N", "CA", "N", "H"]
```

```toml
# data/experiments/hncacb.toml
[experiment]
name = "HNCACB"
full_name = "3D HNCACB / CBCANH"
dimensions = 3

[[dimensions]]
index = 0
nucleus = "1H"
atom_selection = { specific = ["H"] }
residue_offset = "intra"

[[dimensions]]
index = 1
nucleus = "15N"
atom_selection = { specific = ["N"] }
residue_offset = "intra"

[[dimensions]]
index = 2
nucleus = "13C"
atom_selection = { specific = ["CA", "CB"] }
residue_offset = { both = { intra_weight = 0.6 } }

[sign_pattern]
dimension = 2
positive = ["CA"]
negative = ["CB"]
```

---

## Phase 2: Statistical Engine (Weeks 5-8)

### Milestone 2.1: BMRB Data Pipeline (Weeks 5-6)

**Deliverables:**
- BMRB chemical shift download and parsing
- Data cleaning and outlier filtering
- Storage in efficient binary format

**BMRB REST API Reference:**

Base URL: `https://api.bmrb.io/v2`

| Endpoint | Method | Description |
|----------|--------|-------------|
| `/entry/{id}` | GET | Full entry in JSON (default) or NMR-STAR |
| `/entry/{id}?format=json` | GET | Explicit JSON format |
| `/entry/{id}?format=rawnmrstar` | GET | NMR-STAR text format |
| `/entry/{id}?saveframe_category=assigned_chemical_shifts` | GET | Only chemical shift data |
| `/list_entries?database=macromolecules` | GET | List all protein entry IDs |
| `/search/chemical_shifts?comp_id=ALA&atom_id=CA` | GET | Query shifts by residue/atom |

**Rate Limits:** 50 requests/second (no authentication required)

**Chemical Shift JSON Structure:**
```json
{
  "entry_id": "4493",
  "assigned_chemical_shifts": [{
    "loop_name": "_Atom_chem_shift",
    "tags": ["ID", "Comp_index_ID", "Comp_ID", "Atom_ID", "Atom_type", 
             "Val", "Val_err", "Ambiguity_code"],
    "data": [
      [1, 1, "MET", "CA", "C", "55.123", "0.1", "1"],
      [2, 1, "MET", "CB", "C", "32.456", "0.1", "1"],
      ...
    ]
  }]
}
```

**Key Fields:**
- `Comp_index_ID`: Residue sequence number
- `Comp_ID`: Three-letter amino acid code
- `Atom_ID`: Atom name (CA, CB, H, N, etc.)
- `Val`: Chemical shift in ppm
- `Val_err`: Uncertainty (often missing, shown as `.`)
- `Ambiguity_code`: 1=unique, 2-9=various ambiguity levels

**Data Pipeline:**

```rust
/// BMRB entry chemical shift data
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BMRBEntry {
    pub entry_id: u32,
    pub protein_name: String,
    pub sequence: String,
    pub ph: Option<f64>,
    pub temperature: Option<f64>,
    pub field_strength: Option<f64>,
    pub shifts: Vec<BMRBShift>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BMRBShift {
    pub residue_number: i32,
    pub residue_type: AminoAcid,
    pub atom_name: AtomName,
    pub chemical_shift: f64,
    pub error: Option<f64>,
    pub ambiguity_code: Option<u8>,
}

/// BMRB download and processing
pub struct BMRBPipeline {
    client: reqwest::Client,
    cache_dir: PathBuf,
    rate_limiter: RateLimiter,
}

impl BMRBPipeline {
    const BASE_URL: &'static str = "https://api.bmrb.io/v2";
    const RATE_LIMIT: u32 = 40;  // Stay under 50/sec limit
    
    /// Download all protein chemical shifts from BMRB
    pub async fn download_all(&self) -> Result<Vec<BMRBEntry>> {
        // 1. Get list of all entry IDs
        let entry_ids = self.fetch_entry_list().await?;
        
        // 2. Download each entry with rate limiting
        let mut entries = Vec::new();
        for id in entry_ids {
            self.rate_limiter.wait().await;
            
            match self.fetch_entry(id).await {
                Ok(entry) => entries.push(entry),
                Err(e) => tracing::warn!("Failed to fetch entry {}: {}", id, e),
            }
        }
        
        Ok(entries)
    }
    
    async fn fetch_entry(&self, id: u32) -> Result<BMRBEntry> {
        let url = format!(
            "{}/entry/{}?saveframe_category=assigned_chemical_shifts",
            Self::BASE_URL, id
        );
        
        let response: serde_json::Value = self.client
            .get(&url)
            .send()
            .await?
            .json()
            .await?;
        
        self.parse_entry_json(id, &response)
    }
    
    /// Filter outliers using IQR method
    /// Removes shifts outside [Q1 - iqr_factor*IQR, Q3 + iqr_factor*IQR]
    pub fn filter_outliers(&self, shifts: &[f64], iqr_factor: f64) -> Vec<f64> {
        let mut sorted = shifts.to_vec();
        sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
        
        let n = sorted.len();
        let q1 = sorted[n / 4];
        let q3 = sorted[3 * n / 4];
        let iqr = q3 - q1;
        
        let lower = q1 - iqr_factor * iqr;
        let upper = q3 + iqr_factor * iqr;
        
        shifts.iter()
            .filter(|&&x| x >= lower && x <= upper)
            .copied()
            .collect()
    }
    
    /// Group shifts by (amino_acid, atom_name) for KDE construction
    pub fn group_shifts(&self, entries: &[BMRBEntry]) 
        -> HashMap<(AminoAcid, AtomName), Vec<f64>> {
        let mut groups: HashMap<(AminoAcid, AtomName), Vec<f64>> = HashMap::new();
        
        for entry in entries {
            for shift in &entry.shifts {
                // Only include unambiguous shifts (ambiguity_code == 1)
                if shift.ambiguity_code != Some(1) && shift.ambiguity_code.is_some() {
                    continue;
                }
                
                groups
                    .entry((shift.residue_type, shift.atom_name.clone()))
                    .or_default()
                    .push(shift.chemical_shift);
            }
        }
        
        groups
    }
}
```

**Expected Statistics (approximate counts from BMRB):**

| Amino Acid | CA shifts | CB shifts | N shifts | H shifts |
|------------|-----------|-----------|----------|----------|
| Ala | ~45,000 | ~45,000 | ~44,000 | ~43,000 |
| Gly | ~35,000 | - | ~34,000 | ~33,000 |
| Val | ~30,000 | ~30,000 | ~29,000 | ~28,000 |
| ... | ... | ... | ... | ... |

### Milestone 2.2: KDE Engine (Weeks 6-7)

**Deliverables:**
- 1D KDE for individual atom types
- Bandwidth selection (Silverman's rule + cross-validation)
- Efficient evaluation using FFT-based convolution

**KDE Implementation:**

```rust
/// Kernel Density Estimation for chemical shifts
#[derive(Debug, Clone)]
pub struct KernelDensityEstimate {
    /// Sorted data points
    data: Vec<f64>,
    /// Bandwidth (standard deviation of Gaussian kernel)
    bandwidth: f64,
    /// Pre-computed grid for fast evaluation
    grid: Option<KDEGrid>,
}

#[derive(Debug, Clone)]
struct KDEGrid {
    min: f64,
    max: f64,
    step: f64,
    density: Vec<f64>,  // Pre-computed density values
}

impl KernelDensityEstimate {
    /// Create KDE from data with automatic bandwidth selection
    pub fn new(data: Vec<f64>) -> Self {
        let bandwidth = Self::silverman_bandwidth(&data);
        Self { data, bandwidth, grid: None }
    }
    
    /// Silverman's rule of thumb for bandwidth
    fn silverman_bandwidth(data: &[f64]) -> f64 {
        let n = data.len() as f64;
        let std = statistical::std_dev(data);
        let iqr = statistical::iqr(data);
        let scale = std.min(iqr / 1.34);
        0.9 * scale * n.powf(-0.2)
    }
    
    /// Evaluate density at a point
    pub fn density(&self, x: f64) -> f64 {
        if let Some(grid) = &self.grid {
            return self.interpolate_grid(grid, x);
        }
        
        let n = self.data.len() as f64;
        let h = self.bandwidth;
        
        self.data.iter()
            .map(|&xi| gaussian_kernel((x - xi) / h))
            .sum::<f64>() / (n * h)
    }
    
    /// Log-density (more numerically stable for products)
    pub fn log_density(&self, x: f64) -> f64 {
        self.density(x).ln()
    }
    
    /// Pre-compute grid for fast repeated evaluation
    pub fn precompute_grid(&mut self, min: f64, max: f64, n_points: usize) {
        let step = (max - min) / (n_points - 1) as f64;
        let density: Vec<f64> = (0..n_points)
            .map(|i| {
                let x = min + i as f64 * step;
                self.density_slow(x)
            })
            .collect();
        
        self.grid = Some(KDEGrid { min, max, step, density });
    }
}

fn gaussian_kernel(x: f64) -> f64 {
    (-0.5 * x * x).exp() / (2.0 * std::f64::consts::PI).sqrt()
}
```

### Milestone 2.3: Joint KDE for Spin System Typing (Weeks 7-8)

**Deliverables:**
- Multi-dimensional KDE for spin system classification
- Efficient product-of-marginals approximation
- Amino acid type probability computation

**Joint KDE Implementation:**

```rust
/// Joint probability distribution over chemical shifts for amino acid typing
#[derive(Debug, Clone)]
pub struct SpinSystemTyper {
    /// KDE for each (amino_acid, atom_name) pair
    marginals: HashMap<(AminoAcid, AtomName), KernelDensityEstimate>,
    /// Prior probabilities for each amino acid (from sequence composition)
    priors: HashMap<AminoAcid, f64>,
}

impl SpinSystemTyper {
    /// Load pre-computed KDEs from cache
    pub fn load(cache_path: &Path) -> Result<Self>;
    
    /// Compute type probabilities for a spin system
    /// Uses product of marginals approximation:
    /// P(AA | shifts) âˆ P(AA) Ã— âˆ P(shift_i | AA, atom_i)
    pub fn type_probabilities(
        &self,
        shifts: &HashMap<AtomName, f64>,
        sequence_counts: &HashMap<AminoAcid, usize>,
    ) -> HashMap<AminoAcid, f64> {
        let mut log_probs: HashMap<AminoAcid, f64> = HashMap::new();
        
        for aa in AminoAcid::all() {
            // Prior from sequence composition
            let count = *sequence_counts.get(&aa).unwrap_or(&0) as f64;
            if count == 0.0 {
                continue;  // Can't be this type if not in sequence
            }
            
            let mut log_prob = count.ln();  // Log prior
            
            // Product of marginal likelihoods
            for (atom, &shift) in shifts {
                if let Some(kde) = self.marginals.get(&(aa, atom.clone())) {
                    log_prob += kde.log_density(shift);
                }
                // Missing atoms don't penalize (could be unobserved)
            }
            
            log_probs.insert(aa, log_prob);
        }
        
        // Normalize to probabilities
        normalize_log_probs(log_probs)
    }
    
    /// Compute joint probability for multiple spin systems being specific types
    /// Used for sequential matching: P(SS1=Ala, SS2=Val | shifts, connectivity)
    pub fn joint_type_probability(
        &self,
        assignments: &[(SpinSystemId, AminoAcid)],
        spin_systems: &HashMap<SpinSystemId, SpinSystem>,
        remaining_counts: &HashMap<AminoAcid, usize>,
    ) -> f64;
}

fn normalize_log_probs(log_probs: HashMap<AminoAcid, f64>) -> HashMap<AminoAcid, f64> {
    let max_log = log_probs.values().cloned().fold(f64::NEG_INFINITY, f64::max);
    
    let sum: f64 = log_probs.values()
        .map(|&lp| (lp - max_log).exp())
        .sum();
    
    log_probs.into_iter()
        .map(|(aa, lp)| (aa, (lp - max_log).exp() / sum))
        .collect()
}
```

**Cached Statistics Format:**

```rust
/// Binary format for cached KDE data
#[derive(Serialize, Deserialize)]
pub struct CachedStatistics {
    pub version: String,
    pub bmrb_version: String,
    pub generation_date: DateTime<Utc>,
    pub n_entries: usize,
    pub n_shifts: usize,
    pub distributions: Vec<CachedDistribution>,
}

#[derive(Serialize, Deserialize)]
pub struct CachedDistribution {
    pub amino_acid: AminoAcid,
    pub atom_name: AtomName,
    pub n_points: usize,
    pub bandwidth: f64,
    pub grid_min: f64,
    pub grid_max: f64,
    pub grid_step: f64,
    pub grid_density: Vec<f32>,  // f32 for storage efficiency
}
```

---

## Phase 3: Factor Graph & Belief Propagation (Weeks 9-14)

### Milestone 3.1: Factor Graph Structure (Weeks 9-10)

**Deliverables:**
- Generic factor graph implementation
- Variable and factor node types for NMR assignment
- Efficient sparse message storage

**Factor Graph Types:**

```rust
/// Variable node in factor graph
#[derive(Debug, Clone)]
pub enum Variable {
    /// Peak-to-atom assignment: which atom does this peak dimension correspond to?
    PeakAssignment {
        peak_id: PeakId,
        dimension: usize,
        possible_atoms: Vec<AtomId>,
    },
    
    /// Spin system grouping: which spin system does this peak belong to?
    SpinSystemMembership {
        peak_id: PeakId,
        possible_spin_systems: Vec<SpinSystemId>,
    },
    
    /// Spin system type: what amino acid type is this spin system?
    SpinSystemType {
        spin_system_id: SpinSystemId,
        possible_types: Vec<AminoAcid>,
    },
    
    /// Sequence assignment: which sequence position is this spin system?
    SequencePosition {
        spin_system_id: SpinSystemId,
        possible_positions: Vec<i32>,
    },
}

/// Factor node in factor graph
#[derive(Debug, Clone)]
pub enum Factor {
    /// Chemical shift compatibility: P(shift | atom_type)
    ChemicalShiftLikelihood {
        variable: VariableId,
        kde_evaluations: HashMap<AtomId, f64>,
    },
    
    /// Same-residue constraint: peaks from same spin system must be consistent
    SpinSystemConsistency {
        variables: Vec<VariableId>,  // Multiple peak assignments
    },
    
    /// Sequential connectivity: inter peaks must match intra peaks of neighbor
    SequentialConnectivity {
        intra_system: SpinSystemId,
        inter_system: SpinSystemId,
        tolerance: f64,
    },
    
    /// Amino acid type compatibility: spin system shifts must match type
    TypeCompatibility {
        spin_system: SpinSystemId,
        type_variable: VariableId,
    },
    
    /// Uniqueness constraint: each sequence position assigned exactly once
    SequenceUniqueness {
        position: i32,
        competing_systems: Vec<SpinSystemId>,
    },
    
    /// Amino acid count constraint: correct number of each type
    TypeCount {
        amino_acid: AminoAcid,
        expected_count: usize,
        assigned_systems: Vec<SpinSystemId>,
    },
}

/// Factor graph for NMR assignment
pub struct AssignmentFactorGraph {
    variables: Vec<Variable>,
    factors: Vec<Factor>,
    /// Adjacency: variable -> connected factors
    var_to_factors: HashMap<VariableId, Vec<FactorId>>,
    /// Adjacency: factor -> connected variables
    factor_to_vars: HashMap<FactorId, Vec<VariableId>>,
    /// Current messages: (from, to) -> message
    messages: HashMap<(NodeId, NodeId), Message>,
}

/// Message in belief propagation
#[derive(Debug, Clone)]
pub struct Message {
    /// Log-probability for each possible value
    pub log_probs: Vec<f64>,
    /// Corresponding values (indices into variable domain)
    pub values: Vec<usize>,
}
```

### Milestone 3.2: Belief Propagation Engine (Weeks 10-12)

**Deliverables:**
- Loopy BP with damping
- Convex Combination BP (CCBP) for guaranteed convergence
- Residual-based message scheduling
- Convergence monitoring

**BP Implementation:**

```rust
/// Belief propagation configuration
#[derive(Debug, Clone)]
pub struct BPConfig {
    /// Maximum iterations
    pub max_iterations: usize,
    /// Convergence threshold (max message change)
    pub convergence_threshold: f64,
    /// Damping factor for message updates (0.0-1.0)
    pub damping: f64,
    /// Use CCBP for guaranteed convergence
    pub use_ccbp: bool,
    /// Message scheduling strategy
    pub scheduling: MessageScheduling,
}

#[derive(Debug, Clone)]
pub enum MessageScheduling {
    /// Update all messages each iteration
    Synchronous,
    /// Update messages in fixed order
    Sequential,
    /// Update highest-residual messages first
    ResidualBP { queue_size: usize },
}

/// Belief propagation engine
pub struct BeliefPropagation {
    config: BPConfig,
}

impl BeliefPropagation {
    /// Run BP until convergence
    pub fn run(&self, graph: &mut AssignmentFactorGraph) -> BPResult {
        let mut iteration = 0;
        let mut max_residual = f64::INFINITY;
        
        // Initialize messages uniformly
        self.initialize_messages(graph);
        
        while iteration < self.config.max_iterations 
              && max_residual > self.config.convergence_threshold {
            
            max_residual = match self.config.scheduling {
                MessageScheduling::Synchronous => 
                    self.synchronous_update(graph),
                MessageScheduling::ResidualBP { queue_size } => 
                    self.residual_bp_update(graph, queue_size),
                MessageScheduling::Sequential =>
                    self.sequential_update(graph),
            };
            
            iteration += 1;
        }
        
        BPResult {
            converged: max_residual <= self.config.convergence_threshold,
            iterations: iteration,
            final_residual: max_residual,
        }
    }
    
    /// Variable-to-factor message
    fn var_to_factor_message(
        &self,
        graph: &AssignmentFactorGraph,
        var: VariableId,
        target_factor: FactorId,
    ) -> Message {
        // Product of all incoming factor messages except target
        let incoming: Vec<&Message> = graph.var_to_factors[&var]
            .iter()
            .filter(|&&f| f != target_factor)
            .map(|&f| &graph.messages[&(NodeId::Factor(f), NodeId::Var(var))])
            .collect();
        
        self.product_messages(&incoming)
    }
    
    /// Factor-to-variable message
    fn factor_to_var_message(
        &self,
        graph: &AssignmentFactorGraph,
        factor: FactorId,
        target_var: VariableId,
    ) -> Message {
        // Marginalize factor over all variables except target
        let factor_data = &graph.factors[factor.0];
        let other_vars: Vec<_> = graph.factor_to_vars[&factor]
            .iter()
            .filter(|&&v| v != target_var)
            .collect();
        
        self.marginalize_factor(graph, factor_data, &other_vars, target_var)
    }
    
    /// Apply damping to message update
    fn damp_message(&self, old: &Message, new: &Message) -> Message {
        let alpha = self.config.damping;
        Message {
            log_probs: old.log_probs.iter()
                .zip(&new.log_probs)
                .map(|(&o, &n)| alpha * o + (1.0 - alpha) * n)
                .collect(),
            values: new.values.clone(),
        }
    }
    
    /// Compute marginal beliefs for a variable
    pub fn marginal(&self, graph: &AssignmentFactorGraph, var: VariableId) 
        -> HashMap<usize, f64> {
        let incoming: Vec<_> = graph.var_to_factors[&var]
            .iter()
            .map(|&f| &graph.messages[&(NodeId::Factor(f), NodeId::Var(var))])
            .collect();
        
        let product = self.product_messages(&incoming);
        self.normalize_to_probs(&product)
    }
}

/// Convex Combination BP for guaranteed convergence
pub struct ConvexCombinationBP {
    base_bp: BeliefPropagation,
    /// Convex combination weight (typically 0.5)
    lambda: f64,
}

impl ConvexCombinationBP {
    /// CCBP update: new_msg = Î» * BP_msg + (1-Î») * old_msg
    /// Guarantees convergence on any graph topology
    pub fn run(&self, graph: &mut AssignmentFactorGraph) -> BPResult {
        // Similar to standard BP but with convex combination updates
        // Reference: Grim & Felzenszwalb, "Convex Combination Belief Propagation"
        todo!()
    }
}
```

### Milestone 3.3: Coarse-to-Fine Tolerance Annealing (Weeks 12-13)

**Deliverables:**
- Tolerance schedule definition
- Adaptive tolerance based on linewidth
- Integration with BP iterations

**Tolerance Annealing:**

```rust
/// Tolerance annealing configuration
#[derive(Debug, Clone)]
pub struct ToleranceSchedule {
    /// Starting tolerance (ppm) - loose
    pub initial: ToleranceSet,
    /// Final tolerance (ppm) - tight
    pub final_: ToleranceSet,
    /// Number of annealing stages
    pub n_stages: usize,
    /// Annealing curve
    pub curve: AnnealingCurve,
}

#[derive(Debug, Clone)]
pub struct ToleranceSet {
    pub h: f64,   // 1H tolerance (ppm)
    pub n: f64,   // 15N tolerance (ppm)  
    pub c: f64,   // 13C tolerance (ppm)
}

impl ToleranceSet {
    pub fn loose() -> Self {
        Self { h: 0.1, n: 1.0, c: 1.0 }
    }
    
    pub fn tight() -> Self {
        Self { h: 0.02, n: 0.2, c: 0.2 }
    }
    
    pub fn optimal_linewidth() -> Self {
        // Based on typical protein linewidths at 600-800 MHz
        Self { h: 0.03, n: 0.3, c: 0.3 }
    }
}

#[derive(Debug, Clone)]
pub enum AnnealingCurve {
    Linear,
    Exponential { rate: f64 },
    Sigmoid { steepness: f64 },
}

/// Annealed assignment engine
pub struct AnnealedAssignment {
    schedule: ToleranceSchedule,
    bp: BeliefPropagation,
}

impl AnnealedAssignment {
    /// Run full annealed assignment
    pub fn run(&self, peaks: &[Peak], sequence: &str) -> AssignmentResult {
        let mut current_tolerances = self.schedule.initial.clone();
        let mut graph = self.build_initial_graph(peaks, sequence, &current_tolerances);
        
        for stage in 0..self.schedule.n_stages {
            // Update tolerances
            current_tolerances = self.interpolate_tolerances(stage);
            
            // Rebuild factor potentials with new tolerances
            self.update_tolerances(&mut graph, &current_tolerances);
            
            // Run BP to convergence
            let result = self.bp.run(&mut graph);
            
            // Prune unlikely assignments based on current beliefs
            if stage < self.schedule.n_stages - 1 {
                self.prune_low_probability(&mut graph, 0.01);
            }
        }
        
        // Extract final assignment
        self.extract_assignment(&graph)
    }
    
    /// Penalize tolerance that's too tight (would exclude correct assignments)
    fn linewidth_penalty(&self, proposed_tol: f64, observed_linewidth: f64) -> f64 {
        if proposed_tol < observed_linewidth * 0.5 {
            // Exponential penalty for going below half the linewidth
            let ratio = observed_linewidth * 0.5 / proposed_tol;
            (ratio - 1.0).exp()
        } else {
            0.0
        }
    }
}
```

### Milestone 3.4: Sequential Matching & Count Constraints (Weeks 13-14)

**Deliverables:**
- Inter/intra peak correlation factors
- Sequential backbone connectivity factors
- Amino acid count enforcement (relaxed â†’ strict)

**Sequential Matching:**

```rust
/// Sequential connectivity scoring
pub struct SequentialMatcher {
    /// Experiments that provide inter/intra correlations
    experiments: Vec<ExperimentDefinition>,
}

impl SequentialMatcher {
    /// Find potential sequential links between spin systems
    pub fn find_sequential_links(
        &self,
        spin_systems: &[SpinSystem],
        peaks_by_experiment: &HashMap<String, Vec<Peak>>,
        tolerance: &ToleranceSet,
    ) -> Vec<SequentialLink> {
        let mut links = Vec::new();
        
        for (i, ss_i) in spin_systems.iter().enumerate() {
            for (j, ss_j) in spin_systems.iter().enumerate() {
                if i == j { continue; }
                
                // Check if ss_j could follow ss_i (j = i+1 in sequence)
                let score = self.sequential_score(ss_i, ss_j, peaks_by_experiment, tolerance);
                
                if score > 0.0 {
                    links.push(SequentialLink {
                        predecessor: ss_i.id,
                        successor: ss_j.id,
                        score,
                        supporting_peaks: self.find_supporting_peaks(ss_i, ss_j, peaks_by_experiment),
                    });
                }
            }
        }
        
        links
    }
    
    /// Score sequential connection based on inter/intra peak matching
    fn sequential_score(
        &self,
        ss_i: &SpinSystem,  // Potential predecessor (residue i)
        ss_j: &SpinSystem,  // Potential successor (residue i+1)
        peaks: &HashMap<String, Vec<Peak>>,
        tolerance: &ToleranceSet,
    ) -> f64 {
        let mut total_score = 0.0;
        let mut n_matches = 0;
        
        // For each experiment with inter-residue correlations
        for exp in &self.experiments {
            for dim in &exp.dimensions {
                if let ResidueOffset::Both { intra_weight } = &dim.residue_offset {
                    // Find intra peaks of ss_i and inter peaks of ss_j
                    // They should match on the carbon dimension
                    
                    // Example: HNCA
                    // ss_i intra: (H_i, N_i, CA_i) - stronger
                    // ss_j inter: (H_j, N_j, CA_i) - weaker (same CA!)
                    
                    let matches = self.find_matching_carbons(
                        ss_i, ss_j, &exp.name, peaks, tolerance, dim
                    );
                    
                    for m in matches {
                        total_score += m.score;
                        n_matches += 1;
                    }
                }
            }
        }
        
        if n_matches == 0 {
            return 0.0;
        }
        
        total_score / n_matches as f64
    }
}

/// Amino acid count constraint with relaxation
pub struct CountConstraint {
    /// Target counts from sequence
    target_counts: HashMap<AminoAcid, usize>,
    /// Current relaxation factor (1.0 = exact, 2.0 = allow 2x count)
    relaxation: f64,
}

impl CountConstraint {
    /// Create factor potential for count constraint
    pub fn as_factor(&self, assigned_types: &[AminoAcid]) -> f64 {
        let current_counts = self.count_types(assigned_types);
        
        let mut log_penalty = 0.0;
        
        for (aa, &target) in &self.target_counts {
            let current = *current_counts.get(aa).unwrap_or(&0);
            let max_allowed = (target as f64 * self.relaxation).ceil() as usize;
            
            if current > max_allowed {
                // Hard penalty for exceeding relaxed limit
                log_penalty += f64::NEG_INFINITY;
            } else if current > target {
                // Soft penalty for exceeding exact count
                let excess = current - target;
                log_penalty -= (excess as f64).powi(2);
            }
        }
        
        log_penalty.exp()
    }
    
    /// Tighten relaxation (call during annealing)
    pub fn tighten(&mut self, new_relaxation: f64) {
        self.relaxation = new_relaxation.max(1.0);
    }
}
```

---

## Phase 4: I/O & Integration (Weeks 15-17)

### Milestone 4.1: NEF Format Support (Weeks 15-16)

**Deliverables:**
- Full NEF 1.1 parser
- NEF writer for assignment output
- Validation against NEF specification

**NEF I/O:**

```rust
/// NEF file parser and writer
pub struct NEFHandler;

impl NEFHandler {
    /// Parse NEF file
    pub fn parse(path: &Path) -> Result<NEFData> {
        let content = fs::read_to_string(path)?;
        let mut parser = StarParser::new(&content);
        
        let mut data = NEFData::default();
        
        while let Some(saveframe) = parser.next_saveframe()? {
            match saveframe.category.as_str() {
                "nef_nmr_meta_data" => {
                    data.metadata = Self::parse_metadata(saveframe)?;
                }
                "nef_molecular_system" => {
                    data.molecular_system = Self::parse_molecular_system(saveframe)?;
                }
                "nef_chemical_shift_list" => {
                    data.shift_lists.push(Self::parse_shift_list(saveframe)?);
                }
                "nef_nmr_spectrum" => {
                    data.spectra.push(Self::parse_spectrum(saveframe)?);
                }
                "nef_peak_list" => {
                    data.peak_lists.push(Self::parse_peak_list(saveframe)?);
                }
                _ => {
                    // Store unknown saveframes for pass-through
                    data.other_saveframes.push(saveframe);
                }
            }
        }
        
        Ok(data)
    }
    
    /// Write NEF file with assignments
    pub fn write(data: &NEFData, path: &Path) -> Result<()> {
        let mut writer = StarWriter::new();
        
        // Write header
        writer.write_data_block(&data.metadata.uuid)?;
        
        // Write metadata
        writer.write_saveframe("nef_nmr_meta_data", |sf| {
            sf.write_tag("format_name", "nmr_exchange_format")?;
            sf.write_tag("format_version", "1.1")?;
            sf.write_tag("program_name", "NMrASTER")?;
            sf.write_tag("program_version", env!("CARGO_PKG_VERSION"))?;
            Ok(())
        })?;
        
        // Write molecular system
        Self::write_molecular_system(&mut writer, &data.molecular_system)?;
        
        // Write chemical shift lists
        for shift_list in &data.shift_lists {
            Self::write_shift_list(&mut writer, shift_list)?;
        }
        
        // Write peak lists with assignments
        for peak_list in &data.peak_lists {
            Self::write_peak_list(&mut writer, peak_list)?;
        }
        
        fs::write(path, writer.finish()?)
    }
}

/// NEF data structures
#[derive(Debug, Clone, Default)]
pub struct NEFData {
    pub metadata: NEFMetadata,
    pub molecular_system: MolecularSystem,
    pub shift_lists: Vec<ChemicalShiftList>,
    pub spectra: Vec<SpectrumDefinition>,
    pub peak_lists: Vec<PeakList>,
    pub other_saveframes: Vec<Saveframe>,
}

#[derive(Debug, Clone)]
pub struct MolecularSystem {
    pub chains: Vec<Chain>,
}

#[derive(Debug, Clone)]
pub struct Chain {
    pub chain_code: String,
    pub sequence: Vec<Residue>,
}

#[derive(Debug, Clone)]
pub struct Residue {
    pub sequence_code: i32,
    pub residue_name: String,
    pub linking: Linking,
    pub cis_peptide: Option<bool>,
}
```

### Milestone 4.2: Peak List Formats (Week 16)

**Deliverables:**
- Sparky peak list parser
- NMRPipe/NMRDraw peak list parser
- CCPN/Analysis peak list parser
- Generic CSV/TSV parser

**Peak List I/O:**

```rust
/// Unified peak list parser
pub struct PeakListParser;

impl PeakListParser {
    /// Auto-detect format and parse
    pub fn parse(path: &Path) -> Result<PeakList> {
        let content = fs::read_to_string(path)?;
        
        // Try to detect format
        let format = Self::detect_format(&content)?;
        
        match format {
            PeakFormat::Sparky => Self::parse_sparky(&content),
            PeakFormat::NMRPipe => Self::parse_nmrpipe(&content),
            PeakFormat::CCPN => Self::parse_ccpn(&content),
            PeakFormat::CSV => Self::parse_csv(&content),
            PeakFormat::NEF => Self::parse_nef(&content),
        }
    }
    
    fn parse_sparky(content: &str) -> Result<PeakList> {
        // Sparky format:
        //      Assignment         w1         w2        Volume
        //         ?-?-?      176.523      8.256   1.234e+07
        let mut peaks = Vec::new();
        
        for line in content.lines().skip(1) {  // Skip header
            let parts: Vec<_> = line.split_whitespace().collect();
            if parts.len() < 3 { continue; }
            
            let assignment = parts[0];
            let shifts: Vec<f64> = parts[1..parts.len()-1]
                .iter()
                .filter_map(|s| s.parse().ok())
                .collect();
            let volume: Option<f64> = parts.last()?.parse().ok();
            
            peaks.push(Peak {
                id: PeakId(peaks.len()),
                dimensions: shifts.iter()
                    .map(|&s| PeakDimension {
                        chemical_shift: s,
                        linewidth: None,
                        assignment: Self::parse_sparky_assignment(assignment),
                    })
                    .collect(),
                intensity: volume.unwrap_or(0.0),
                volume,
            });
        }
        
        Ok(PeakList { peaks, ..Default::default() })
    }
}
```

### Milestone 4.3: CLI Interface (Week 17)

**Deliverables:**
- Command-line interface with subcommands
- Configuration file support
- Progress reporting and logging
- **BMRB benchmark testing mode**

**CLI Structure:**

```rust
use clap::{Parser, Subcommand};

#[derive(Parser)]
#[command(name = "nmraster")]
#[command(about = "Unified NMR protein assignment")]
pub struct Cli {
    #[command(subcommand)]
    pub command: Commands,
    
    /// Verbosity level
    #[arg(short, long, action = clap::ArgAction::Count)]
    pub verbose: u8,
    
    /// Configuration file
    #[arg(short, long)]
    pub config: Option<PathBuf>,
}

#[derive(Subcommand)]
pub enum Commands {
    /// Run automatic assignment
    Assign {
        /// Input NEF or peak list files
        #[arg(required = true)]
        inputs: Vec<PathBuf>,
        
        /// Protein sequence (FASTA or raw)
        #[arg(short, long)]
        sequence: PathBuf,
        
        /// Output NEF file
        #[arg(short, long, default_value = "assignment.nef")]
        output: PathBuf,
        
        /// Experiments to use (auto-detect if not specified)
        #[arg(short, long)]
        experiments: Vec<String>,
    },
    
    /// Benchmark against BMRB entry with known assignments
    Benchmark {
        /// BMRB entry ID (e.g., 2361 for ubiquitin)
        #[arg(long)]
        bmrb: u32,
        
        /// Comma-separated list of experiments to simulate
        #[arg(long, value_delimiter = ',')]
        experiments: Vec<String>,
        
        /// Tolerance set to use
        #[arg(long, default_value = "optimal")]
        tolerance: TolerancePreset,
        
        /// Show live iteration progress
        #[arg(long, default_value = "true")]
        live: bool,
        
        /// Output detailed report to file
        #[arg(long)]
        report: Option<PathBuf>,
        
        /// Add synthetic noise to shifts (ppm standard deviation)
        #[arg(long, default_value = "0.0")]
        noise: f64,
        
        /// Percentage of peaks to randomly remove (0-100)
        #[arg(long, default_value = "0")]
        missing: u8,
    },
    
    /// Validate NEF file
    Validate {
        input: PathBuf,
    },
    
    /// Generate BMRB statistics cache
    BuildStats {
        /// Output directory
        #[arg(short, long, default_value = "data/statistics")]
        output: PathBuf,
    },
    
    /// Export assignment to various formats
    Export {
        input: PathBuf,
        
        #[arg(short, long)]
        format: ExportFormat,
        
        output: PathBuf,
    },
    
    /// List available experiments
    ListExperiments,
    
    /// Download and cache BMRB entry
    FetchBmrb {
        /// BMRB entry ID
        bmrb_id: u32,
        
        /// Output directory
        #[arg(short, long, default_value = "data/bmrb")]
        output: PathBuf,
    },
}

#[derive(Clone, ValueEnum)]
pub enum ExportFormat {
    Nef,
    Sparky,
    Xeasy,
    Csv,
}

#[derive(Clone, ValueEnum)]
pub enum TolerancePreset {
    Loose,
    Optimal,
    Tight,
    Custom,
}
```

### Milestone 4.4: BMRB Benchmark Testing Framework (Week 17)

**Deliverables:**
- Automatic BMRB entry download and parsing
- Synthetic peak list generation from deposited shifts
- Live iteration progress display
- Detailed assignment accuracy reporting

**Example Usage:**

```bash
# Basic benchmark against ubiquitin (BMRB 2361)
nmraster benchmark --bmrb 2361 --experiments hnca,hncacb,hncaco

# With more experiments and noise simulation
nmraster benchmark --bmrb 4493 --experiments hnca,hncoca,hncacb,hncocacb,hnco,hncaco \
    --noise 0.02 --missing 10 --report benchmark_report.txt

# Verbose mode to see all iterations
nmraster benchmark --bmrb 2361 --experiments hnca,hncacb -vvv
```

**Live Iteration Output:**

```
â•”â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•—
â•‘  NMrASTER Benchmark: BMRB 2361 (Ubiquitin, 76 residues)                     â•‘
â• â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•£
â•‘  Experiments: HNCA, HNCACB, HN(CA)CO                                         â•‘
â•‘  Simulated peaks: 456 (152 per experiment)                                   â•‘
â•‘  Noise: Â±0.00 ppm | Missing: 0%                                              â•‘
â•šâ•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•

Stage 1/5: Tolerance H=0.10, N=1.00, C=1.00 ppm
â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
  Iter   Residual   Assigned   Correct   Accuracy   Spin Systems   Sequential
â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
     1   4.23e+00       12/76     12/12    100.0%          34/76        8 links
     5   1.87e+00       28/76     27/28     96.4%          52/76       22 links
    10   8.42e-01       41/76     40/41     97.6%          64/76       35 links
    20   3.21e-01       52/76     51/52     98.1%          71/76       48 links
    35   9.87e-02       58/76     57/58     98.3%          74/76       54 links
   âœ“ Converged at iteration 47 (residual: 4.21e-02)

Stage 2/5: Tolerance H=0.07, N=0.70, C=0.70 ppm
â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
  Iter   Residual   Assigned   Correct   Accuracy   Spin Systems   Sequential
â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
     1   2.15e-01       58/76     57/58     98.3%          74/76       54 links
    10   5.43e-02       64/76     63/64     98.4%          75/76       61 links
   âœ“ Converged at iteration 18 (residual: 2.87e-02)

[... stages 3-4 ...]

Stage 5/5: Tolerance H=0.03, N=0.30, C=0.30 ppm (optimal linewidth)
â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
  Iter   Residual   Assigned   Correct   Accuracy   Spin Systems   Sequential
â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
     1   8.72e-02       71/76     70/71     98.6%          76/76       69 links
     5   2.14e-02       74/76     73/74     98.6%          76/76       72 links
   âœ“ Converged at iteration 12 (residual: 8.43e-03)

â•”â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•—
â•‘                              FINAL RESULTS                                    â•‘
â• â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•£
â•‘  Total time:           2.34 seconds                                          â•‘
â•‘  BP iterations:        142 (across 5 stages)                                 â•‘
â•‘  Spin systems formed:  76/76 (100.0%)                                        â•‘
â•‘  Sequential links:     75/75 (100.0%)                                        â•‘
â• â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•£
â•‘  BACKBONE ASSIGNMENT                                                         â•‘
â•‘  â”œâ”€ Assigned:          74/76 residues (97.4%)                                â•‘
â•‘  â”œâ”€ Correct:           73/74 (98.6%)                                         â•‘
â•‘  â”œâ”€ Incorrect:         1/74 (1.4%)                                           â•‘
â•‘  â””â”€ Unassigned:        2/76 (M1, G76 - termini)                              â•‘
â• â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•£
â•‘  ASSIGNMENT CONFIDENCE                                                       â•‘
â•‘  â”œâ”€ High (>0.95):      68 residues                                           â•‘
â•‘  â”œâ”€ Medium (0.80-0.95): 5 residues                                           â•‘
â•‘  â””â”€ Low (<0.80):        1 residue                                            â•‘
â•šâ•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
```

**Detailed Report Output (`--report benchmark_report.txt`):**

```
NMrASTER BENCHMARK REPORT
==========================
Generated: 2026-01-15 14:32:17 UTC
BMRB Entry: 2361
Protein: Ubiquitin (Human)
Sequence: MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG

EXPERIMENT CONFIGURATION
------------------------
  HNCA:      3D, dims=[H,N,CA], intra+inter CA
  HNCACB:    3D, dims=[H,N,C], intra+inter CA/CB (signed)
  HN(CA)CO:  3D, dims=[H,N,C], intra+inter C'

SIMULATION PARAMETERS
---------------------
  Noise Ïƒ:     0.00 ppm
  Missing:     0%
  Total peaks: 456

PER-RESIDUE ASSIGNMENT DETAILS
==============================
Res#  AA   Status      Confidence  CA Î”ppm   CB Î”ppm   N Î”ppm    H Î”ppm    Notes
----  ---  ----------  ----------  --------  --------  --------  --------  -----
   1  M    Unassigned  -           -         -         -         -         N-terminus, no amide
   2  Q    Correct     0.98        0.02      0.01      0.05      0.01      
   3  I    Correct     0.99        0.01      0.02      0.03      0.00      
   4  F    Correct     0.97        0.03      0.04      0.08      0.01      
   5  V    Correct     0.99        0.01      0.01      0.02      0.00      
   6  K    Correct     0.96        0.02      0.03      0.06      0.01      
   7  T    Correct     0.98        0.01      0.02      0.04      0.01      
   8  L    Correct     0.99        0.00      0.01      0.02      0.00      
   9  T    Correct     0.97        0.02      0.02      0.05      0.01      
  10  G    Correct     0.99        0.01      -         0.03      0.00      No CB
  ...
  23  E    INCORRECT   0.72        0.45      0.38      0.21      0.03      Confused with E24
  24  N    Correct     0.94        0.04      0.05      0.09      0.01      
  ...
  76  G    Unassigned  -           -         -         -         -         C-terminus, weak signals

SPIN SYSTEM TYPING ANALYSIS
===========================
SpinSys  True AA  Predicted  P(correct)  P(2nd best)  Distinguishing atoms
-------  -------  ---------  ----------  -----------  --------------------
SS_001   M        M          0.89        V: 0.06      CB (32.1 vs 32.8 ppm)
SS_002   Q        Q          0.94        E: 0.04      CG (33.4 ppm)
SS_003   I        I          0.97        L: 0.02      CB (38.2 vs 42.1 ppm)
SS_004   F        F          0.92        Y: 0.05      CB aromatic region
SS_005   V        V          0.98        I: 0.01      CB (32.8 vs 38.2 ppm)
...

SEQUENTIAL CONNECTIVITY ANALYSIS
================================
Link      Score   CA match   CB match   Status
--------  ------  ---------  ---------  ------
M1â†’Q2     -       -          -          N-term (no link)
Q2â†’I3     0.94    0.02 ppm   0.03 ppm   âœ“ Correct
I3â†’F4     0.97    0.01 ppm   0.02 ppm   âœ“ Correct
F4â†’V5     0.93    0.03 ppm   0.04 ppm   âœ“ Correct
...
E23â†’N24   0.45    0.42 ppm   0.35 ppm   âœ— Weak (caused misassignment)
...

ERROR ANALYSIS
==============
Misassignment at E23:
  - True assignment: E23 (Glu)
  - Predicted: E24 (Glu, swapped with N24)
  - Cause: Near-degenerate CA/CB shifts between E23/E24
  - CA difference: 0.08 ppm (within tolerance)
  - CB difference: 0.05 ppm (within tolerance)
  - Sequential link E22â†’E23 score: 0.67 (ambiguous)
  - Sequential link E22â†’E24 score: 0.71 (slightly favored)
  - Recommendation: Tighter tolerance or additional experiments (HNCO)

SUMMARY STATISTICS
==================
Metric                          Value
------------------------------  -----------
Total residues                  76
Assignable (non-terminal)       74
Correctly assigned              73 (98.6%)
Incorrectly assigned            1 (1.4%)
Unassigned                      2 (2.6%)
Mean confidence (correct)       0.967
Mean confidence (incorrect)     0.720
Assignment time                 2.34 s
Peak memory usage               45 MB
```

**Benchmark Framework Implementation:**

```rust
/// BMRB benchmark testing framework
pub struct BenchmarkRunner {
    bmrb_cache: PathBuf,
    stats: SpinSystemTyper,
}

impl BenchmarkRunner {
    /// Run benchmark against BMRB entry
    pub async fn run(&self, config: BenchmarkConfig) -> BenchmarkResult {
        // 1. Fetch BMRB entry
        let entry = self.fetch_bmrb_entry(config.bmrb_id).await?;
        
        // 2. Generate synthetic peak lists from deposited shifts
        let peaks = self.generate_synthetic_peaks(
            &entry,
            &config.experiments,
            config.noise,
            config.missing,
        )?;
        
        // 3. Run assignment with progress callback
        let progress = if config.live {
            Some(LiveProgressDisplay::new(&entry, &config))
        } else {
            None
        };
        
        let engine = AssignmentEngine::new()
            .with_progress_callback(move |state| {
                if let Some(p) = &progress {
                    p.update(&state);
                }
            });
        
        let assignment = engine.assign(&peaks, &entry.sequence)?;
        
        // 4. Compare against ground truth
        let comparison = self.compare_assignments(
            &assignment,
            &entry.deposited_shifts,
        );
        
        // 5. Generate detailed report
        BenchmarkResult {
            entry_id: config.bmrb_id,
            protein_name: entry.protein_name,
            sequence: entry.sequence,
            experiments: config.experiments,
            comparison,
            timing: engine.timing_stats(),
            iteration_history: engine.iteration_history(),
        }
    }
    
    /// Generate synthetic peaks from BMRB shifts
    fn generate_synthetic_peaks(
        &self,
        entry: &BMRBEntry,
        experiments: &[String],
        noise: f64,
        missing_pct: u8,
    ) -> Result<HashMap<String, PeakList>> {
        let mut rng = rand::thread_rng();
        let mut peaks_by_exp = HashMap::new();
        
        for exp_name in experiments {
            let exp = ExperimentLibrary::get(exp_name)?;
            let mut peaks = Vec::new();
            
            for residue_num in 1..=entry.sequence.len() as i32 {
                // Generate peaks based on experiment magnetization pathway
                let peak_templates = exp.expected_peaks_for_residue(residue_num);
                
                for template in peak_templates {
                    // Look up shifts from BMRB entry
                    let mut dimensions = Vec::new();
                    let mut all_found = true;
                    
                    for (dim_idx, atom_spec) in template.atoms.iter().enumerate() {
                        let shift = entry.get_shift(
                            atom_spec.residue_offset + residue_num,
                            &atom_spec.atom_name,
                        );
                        
                        match shift {
                            Some(s) => {
                                // Add Gaussian noise
                                let noisy = if noise > 0.0 {
                                    s + rng.sample::<f64, _>(rand_distr::StandardNormal) * noise
                                } else {
                                    s
                                };
                                dimensions.push(PeakDimension {
                                    chemical_shift: noisy,
                                    linewidth: None,
                                    assignment: None,  // Hide for testing
                                });
                            }
                            None => {
                                all_found = false;
                                break;
                            }
                        }
                    }
                    
                    // Randomly drop peaks based on missing percentage
                    let keep = rng.gen_range(0..100) >= missing_pct;
                    
                    if all_found && keep {
                        peaks.push(Peak {
                            id: PeakId(peaks.len()),
                            dimensions,
                            intensity: 1.0,  // Uniform for synthetic
                            volume: Some(1.0),
                        });
                    }
                }
            }
            
            peaks_by_exp.insert(exp_name.clone(), PeakList { peaks, ..Default::default() });
        }
        
        Ok(peaks_by_exp)
    }
    
    /// Compare predicted vs deposited assignments
    fn compare_assignments(
        &self,
        predicted: &AssignmentResult,
        deposited: &[BMRBShift],
    ) -> AssignmentComparison {
        let mut correct = 0;
        let mut incorrect = 0;
        let mut unassigned = 0;
        let mut details = Vec::new();
        
        // Build lookup from deposited shifts
        let deposited_map: HashMap<(i32, AtomName), f64> = deposited
            .iter()
            .map(|s| ((s.residue_number, s.atom_name.clone()), s.chemical_shift))
            .collect();
        
        for (spin_system_id, assignment) in &predicted.spin_system_assignments {
            let ss = &predicted.spin_systems[spin_system_id];
            
            match assignment {
                Some(assigned_pos) => {
                    // Check if all atoms match deposited values
                    let mut all_match = true;
                    let mut atom_deltas = Vec::new();
                    
                    for (atom_name, observed_shift) in &ss.shifts {
                        if let Some(&deposited_shift) = deposited_map.get(&(*assigned_pos, atom_name.clone())) {
                            let delta = (observed_shift.value - deposited_shift).abs();
                            atom_deltas.push((atom_name.clone(), delta));
                            
                            // Allow small tolerance for "correct"
                            if delta > 0.5 {  // 0.5 ppm threshold
                                all_match = false;
                            }
                        }
                    }
                    
                    if all_match {
                        correct += 1;
                    } else {
                        incorrect += 1;
                    }
                    
                    details.push(ResidueComparisonDetail {
                        residue_number: *assigned_pos,
                        spin_system_id: *spin_system_id,
                        status: if all_match { AssignmentStatus::Correct } else { AssignmentStatus::Incorrect },
                        confidence: predicted.confidences[spin_system_id],
                        atom_deltas,
                    });
                }
                None => {
                    unassigned += 1;
                }
            }
        }
        
        AssignmentComparison {
            total_residues: predicted.sequence.len(),
            correct,
            incorrect,
            unassigned,
            accuracy: correct as f64 / (correct + incorrect) as f64,
            details,
        }
    }
}

/// Live progress display during benchmark
struct LiveProgressDisplay {
    term: Term,
    start_time: Instant,
}

impl LiveProgressDisplay {
    fn update(&self, state: &BPIterationState) {
        // Clear previous lines and redraw
        self.term.clear_last_lines(2).unwrap();
        
        println!(
            "  {:>4}   {:.2e}   {:>5}/{:<5}  {:>5}/{:<5}   {:>5.1}%   {:>10}   {:>5} links",
            state.iteration,
            state.residual,
            state.assigned,
            state.total_residues,
            state.correct,
            state.assigned,
            state.accuracy * 100.0,
            format!("{}/{}", state.spin_systems_formed, state.total_residues),
            state.sequential_links,
        );
    }
}
```

**Test Data Caching:**

```rust
/// BMRB entry cache management
pub struct BMRBCache {
    cache_dir: PathBuf,
}

impl BMRBCache {
    /// Fetch entry, using cache if available
    pub async fn get(&self, entry_id: u32) -> Result<BMRBEntry> {
        let cache_path = self.cache_dir.join(format!("{}.json", entry_id));
        
        if cache_path.exists() {
            let content = fs::read_to_string(&cache_path)?;
            return Ok(serde_json::from_str(&content)?);
        }
        
        // Download from BMRB REST API
        let url = format!(
            "https://api.bmrb.io/v2/entry/{}?format=json",
            entry_id
        );
        
        let response = reqwest::get(&url).await?.json::<BMRBEntry>().await?;
        
        // Cache for future use
        fs::create_dir_all(&self.cache_dir)?;
        fs::write(&cache_path, serde_json::to_string_pretty(&response)?)?;
        
        Ok(response)
    }
    
    /// List popular benchmark entries
    pub fn recommended_benchmarks() -> Vec<BenchmarkSuggestion> {
        vec![
            BenchmarkSuggestion {
                bmrb_id: 2361,
                name: "Ubiquitin",
                residues: 76,
                difficulty: "Easy",
                notes: "Well-resolved, classic benchmark",
            },
            BenchmarkSuggestion {
                bmrb_id: 4493,
                name: "GB1",
                residues: 56,
                difficulty: "Easy",
                notes: "Small, well-dispersed",
            },
            BenchmarkSuggestion {
                bmrb_id: 15383,
                name: "Lysozyme",
                residues: 129,
                difficulty: "Medium",
                notes: "Larger protein, some overlap",
            },
            BenchmarkSuggestion {
                bmrb_id: 17439,
                name: "Î±-Synuclein",
                residues: 140,
                difficulty: "Hard",
                notes: "IDP, significant overlap",
            },
        ]
    }
}
```

---

## Phase 5: Validation & Optimization (Weeks 18-20)

### Milestone 5.1: Test Suite & Benchmarks (Week 18)

**Deliverables:**
- Unit tests for all modules
- Integration tests with BMRB test data
- Benchmark suite for performance tracking

**Test Strategy:**

```rust
#[cfg(test)]
mod tests {
    use super::*;
    
    // Unit tests for topology
    #[test]
    fn test_nef_atom_expansion() {
        let ala = AminoAcidTopology::load("ALA").unwrap();
        
        // HB% should expand to HB1, HB2, HB3
        let hb_degenerate = AtomName::Named("HB%".into());
        let expanded = hb_degenerate.expand(&ala);
        assert_eq!(expanded.len(), 3);
    }
    
    // Integration tests with real data
    #[test]
    fn test_ubiquitin_assignment() {
        let peaks = PeakListParser::parse("tests/fixtures/ubiquitin/peaks.nef").unwrap();
        let sequence = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG";
        
        let engine = AssignmentEngine::default();
        let result = engine.assign(&peaks, sequence).unwrap();
        
        // Ubiquitin is well-resolved, expect >95% assignment
        let assigned = result.assignments.iter().filter(|a| a.is_some()).count();
        let total = 76;  // 76 residues
        
        assert!(assigned as f64 / total as f64 > 0.95);
    }
}

// Benchmarks
use criterion::{criterion_group, criterion_main, Criterion};

fn benchmark_bp_iteration(c: &mut Criterion) {
    let graph = setup_test_graph(1000, 500);  // 1000 peaks, 500 atoms
    let bp = BeliefPropagation::default();
    
    c.bench_function("bp_single_iteration", |b| {
        b.iter(|| bp.single_iteration(&graph))
    });
}

fn benchmark_kde_evaluation(c: &mut Criterion) {
    let kde = KernelDensityEstimate::new(vec![0.0; 10000]);
    
    c.bench_function("kde_single_eval", |b| {
        b.iter(|| kde.density(50.0))
    });
    
    c.bench_function("kde_grid_eval", |b| {
        let mut kde = kde.clone();
        kde.precompute_grid(0.0, 100.0, 1000);
        b.iter(|| kde.density(50.0))
    });
}
```

### Milestone 5.2: Target-Decoy Validation (Week 19)

**Deliverables:**
- Decoy sequence generator
- FDR estimation framework
- Confidence calibration

**Target-Decoy Implementation:**

```rust
/// Target-decoy validation for assignment confidence
pub struct TargetDecoyValidator {
    /// Number of decoy runs
    n_decoys: usize,
}

impl TargetDecoyValidator {
    /// Generate decoy sequence by shuffling amino acids
    pub fn generate_decoy(&self, sequence: &str) -> String {
        let mut chars: Vec<char> = sequence.chars().collect();
        
        // Fisher-Yates shuffle
        let mut rng = rand::thread_rng();
        for i in (1..chars.len()).rev() {
            let j = rng.gen_range(0..=i);
            chars.swap(i, j);
        }
        
        chars.into_iter().collect()
    }
    
    /// Estimate FDR at various score thresholds
    pub fn estimate_fdr(
        &self,
        engine: &AssignmentEngine,
        peaks: &[Peak],
        target_sequence: &str,
    ) -> FDRCurve {
        // Run assignment on target
        let target_result = engine.assign(peaks, target_sequence).unwrap();
        let target_scores: Vec<f64> = target_result.assignment_scores();
        
        // Run assignment on decoys
        let mut decoy_scores = Vec::new();
        for _ in 0..self.n_decoys {
            let decoy_seq = self.generate_decoy(target_sequence);
            let decoy_result = engine.assign(peaks, &decoy_seq).unwrap();
            decoy_scores.extend(decoy_result.assignment_scores());
        }
        
        // Estimate FDR at each score threshold
        let mut fdr_curve = FDRCurve::new();
        
        for threshold in (0..100).map(|i| i as f64 * 0.01) {
            let n_target = target_scores.iter().filter(|&&s| s >= threshold).count();
            let n_decoy = decoy_scores.iter().filter(|&&s| s >= threshold).count();
            
            // FDR = (decoy hits / n_decoys) / target hits
            let fdr = if n_target > 0 {
                (n_decoy as f64 / self.n_decoys as f64) / n_target as f64
            } else {
                1.0
            };
            
            fdr_curve.add_point(threshold, fdr.min(1.0));
        }
        
        fdr_curve
    }
}
```

### Milestone 5.3: Performance Optimization (Week 20)

**Deliverables:**
- SIMD optimization for KDE evaluation
- Parallel BP message passing
- Memory-mapped statistics files

**Optimization Targets:**

```rust
// SIMD-accelerated KDE evaluation
#[cfg(target_arch = "x86_64")]
use std::arch::x86_64::*;

impl KernelDensityEstimate {
    #[cfg(target_arch = "x86_64")]
    pub fn density_simd(&self, x: f64) -> f64 {
        unsafe {
            let x_vec = _mm256_set1_pd(x);
            let h_vec = _mm256_set1_pd(self.bandwidth);
            let h_inv = _mm256_set1_pd(1.0 / self.bandwidth);
            
            let mut sum = _mm256_setzero_pd();
            
            for chunk in self.data.chunks_exact(4) {
                let data_vec = _mm256_loadu_pd(chunk.as_ptr());
                let diff = _mm256_sub_pd(x_vec, data_vec);
                let scaled = _mm256_mul_pd(diff, h_inv);
                let squared = _mm256_mul_pd(scaled, scaled);
                let neg_half = _mm256_mul_pd(squared, _mm256_set1_pd(-0.5));
                
                // exp approximation or call to libm
                let kernel = self.exp_approx_avx(neg_half);
                sum = _mm256_add_pd(sum, kernel);
            }
            
            // Horizontal sum
            let sum_arr: [f64; 4] = std::mem::transmute(sum);
            let total: f64 = sum_arr.iter().sum();
            
            // Handle remainder
            let remainder_sum: f64 = self.data[self.data.len() - self.data.len() % 4..]
                .iter()
                .map(|&xi| gaussian_kernel((x - xi) / self.bandwidth))
                .sum();
            
            (total + remainder_sum) / (self.data.len() as f64 * self.bandwidth)
        }
    }
}

// Parallel BP using rayon
impl BeliefPropagation {
    pub fn parallel_update(&self, graph: &mut AssignmentFactorGraph) -> f64 {
        use rayon::prelude::*;
        
        // Compute all new messages in parallel
        let new_messages: Vec<_> = graph.messages.par_iter()
            .map(|((from, to), old_msg)| {
                let new_msg = match (from, to) {
                    (NodeId::Var(v), NodeId::Factor(f)) => 
                        self.var_to_factor_message(graph, *v, *f),
                    (NodeId::Factor(f), NodeId::Var(v)) =>
                        self.factor_to_var_message(graph, *f, *v),
                    _ => unreachable!(),
                };
                let damped = self.damp_message(old_msg, &new_msg);
                ((*from, *to), damped)
            })
            .collect();
        
        // Update messages and compute max residual
        let max_residual = new_messages.iter()
            .map(|((from, to), new_msg)| {
                let old_msg = &graph.messages[&(*from, *to)];
                message_residual(old_msg, new_msg)
            })
            .fold(0.0_f64, f64::max);
        
        for ((from, to), msg) in new_messages {
            graph.messages.insert((from, to), msg);
        }
        
        max_residual
    }
}
```

---

## Phase 6: Documentation & Release (Week 21)

### Milestone 6.1: Documentation

**Deliverables:**
- API documentation (rustdoc)
- User guide with tutorials
- Algorithm whitepaper

### Milestone 6.2: Release Preparation

**Deliverables:**
- Cross-platform builds (macOS ARM/x86, Linux, Windows)
- Release packages
- CI/CD pipeline

---

## Dependencies

### Rust Crates

**Workspace Cargo.toml:**

```toml
[workspace]
resolver = "2"
members = ["crates/*"]

[workspace.package]
version = "0.1.0"
edition = "2021"
license = "MIT"
authors = ["Your Name <your@email.com>"]
repository = "https://github.com/yourname/nmraster"

[workspace.dependencies]
# Error handling
thiserror = "2.0"      # Typed errors for libraries
anyhow = "1.0"         # Flexible errors for binaries

# Serialization
serde = { version = "1.0", features = ["derive"] }
serde_json = "1.0"
toml = "0.8"
bincode = "1.3"        # Binary serialization for KDE cache

# Math & Statistics
ndarray = "0.16"
nalgebra = "0.33"
nalgebra-sparse = "0.10"  # Sparse matrices for BP messages
statrs = "0.17"          # Statistical distributions

# Parallelism & Async
rayon = "1.10"
tokio = { version = "1.40", features = ["full"] }
crossbeam = "0.8"

# Parsing
nom = "7.1"            # Parser combinators for STAR format

# I/O
memmap2 = "0.9"        # Memory-mapped files for large KDE cache

# HTTP client
reqwest = { version = "0.12", features = ["json", "rustls-tls"] }

# CLI
clap = { version = "4.5", features = ["derive"] }
indicatif = "0.17"     # Progress bars
console = "0.15"       # Terminal styling
tracing = "0.1"
tracing-subscriber = { version = "0.3", features = ["env-filter"] }

# Date/time
chrono = { version = "0.4", features = ["serde"] }

# Random number generation
rand = "0.8"
rand_distr = "0.4"

# Testing
criterion = { version = "0.5", features = ["html_reports"] }
proptest = "1.5"
approx = "0.5"         # Float comparison in tests

# SIMD (for Apple Silicon optimization)
wide = "0.7"           # Portable SIMD

[workspace.lints.rust]
unsafe_code = "warn"

[workspace.lints.clippy]
all = "warn"
pedantic = "warn"
```

**Individual Crate Configurations:**

```toml
# crates/nmraster-core/Cargo.toml
[package]
name = "nmraster-core"
version.workspace = true
edition.workspace = true

[dependencies]
thiserror.workspace = true
serde.workspace = true

[dev-dependencies]
proptest.workspace = true
approx.workspace = true
```

```toml
# crates/nmraster-statistics/Cargo.toml
[package]
name = "nmraster-statistics"
version.workspace = true
edition.workspace = true

[dependencies]
nmraster-core = { path = "../nmraster-core" }
thiserror.workspace = true
serde.workspace = true
bincode.workspace = true
ndarray.workspace = true
statrs.workspace = true
memmap2.workspace = true
wide.workspace = true
rayon.workspace = true

[dev-dependencies]
criterion.workspace = true
approx.workspace = true

[[bench]]
name = "kde_benchmark"
harness = false
```

```toml
# crates/nmraster-inference/Cargo.toml
[package]
name = "nmraster-inference"
version.workspace = true
edition.workspace = true

[dependencies]
nmraster-core = { path = "../nmraster-core" }
nmraster-statistics = { path = "../nmraster-statistics" }
thiserror.workspace = true
nalgebra-sparse.workspace = true
rayon.workspace = true
tracing.workspace = true

[dev-dependencies]
criterion.workspace = true
```

```toml
# crates/nmraster-cli/Cargo.toml
[package]
name = "nmraster-cli"
version.workspace = true
edition.workspace = true

[[bin]]
name = "nmraster"
path = "src/main.rs"

[dependencies]
nmraster-core = { path = "../nmraster-core" }
nmraster-topology = { path = "../nmraster-topology" }
nmraster-experiments = { path = "../nmraster-experiments" }
nmraster-statistics = { path = "../nmraster-statistics" }
nmraster-inference = { path = "../nmraster-inference" }
nmraster-io = { path = "../nmraster-io" }

anyhow.workspace = true
clap.workspace = true
indicatif.workspace = true
console.workspace = true
tracing.workspace = true
tracing-subscriber.workspace = true
tokio.workspace = true
reqwest.workspace = true
```

**Cargo Configuration for Apple Silicon:**

```toml
# .cargo/config.toml
[target.aarch64-apple-darwin]
rustflags = ["-C", "target-cpu=apple-m1"]

[target.x86_64-apple-darwin]
rustflags = ["-C", "target-cpu=native"]

[profile.release]
opt-level = 3
lto = "fat"
codegen-units = 1
panic = "abort"
strip = true

[profile.dev]
opt-level = 1  # Faster dev builds with some optimization

[profile.test]
opt-level = 2  # Faster tests
```

---

## Timeline Summary

| Phase | Weeks | Milestones |
|-------|-------|------------|
| 1. Foundation | 1-4 | Core types, Topology, Experiments |
| 2. Statistics | 5-8 | BMRB pipeline, KDE engine, Spin system typing |
| 3. Inference | 9-14 | Factor graph, BP engine, Annealing, Sequential matching |
| 4. I/O | 15-17 | NEF support, Peak list formats, CLI |
| 5. Validation | 18-20 | Tests, Target-decoy, Optimization |
| 6. Release | 21 | Documentation, Packaging |

**Total estimated time: 21 weeks (~5 months)**

---

## Success Metrics

1. **Accuracy**: >95% correct backbone assignment on well-resolved spectra (BMRB test set)
2. **Performance**: <10 seconds for 200-residue protein on M3 MacBook
3. **Reliability**: Calibrated confidence scores (ECE < 0.05 on target-decoy validation)
4. **Usability**: Full NEF 1.1 compliance, seamless integration with existing tools
5. **Extensibility**: Adding new experiment type requires only TOML configuration file

---

## Risk Mitigation

| Risk | Probability | Impact | Mitigation |
|------|-------------|--------|------------|
| BP non-convergence on complex graphs | Medium | High | CCBP fallback, multiple initializations |
| Insufficient BMRB data for rare amino acids | Low | Medium | Pseudocounts, informative priors |
| Performance bottleneck in KDE evaluation | Medium | Medium | Grid pre-computation, SIMD |
| NEF format edge cases | Medium | Low | Comprehensive test suite, validator tool |

---

## Future Extensions (Post-v1.0)

1. **NOE integration**: Distance restraints as additional factors
2. **AlphaFold priors**: Structure-based chemical shift prediction
3. **GUI interface**: Interactive assignment viewer/editor
4. **Solid-state NMR**: Adapt for MAS NMR experiments
5. **Machine learning**: GNN-based cost function learning

---

## Appendix A: NEF Format Complete Reference

### STAR File Syntax Rules

```
data_block_name           # Start of data block (required)

save_saveframe_name       # Start of saveframe
   _tag.name  value       # Single-value tag
   
   loop_                  # Start of loop
      _loop_tag.column1   # Column headers
      _loop_tag.column2
      value1  value2      # Data rows
      value3  value4
   stop_                  # End of loop
   
save_                     # End of saveframe
```

**Value Quoting Rules:**
- Unquoted: `value` (no whitespace, doesn't start with special chars)
- Single quoted: `'value with spaces'`
- Double quoted: `"value with 'quotes'"`
- Semicolon delimited (multi-line):
  ```
  ;first line
  second line
  ;
  ```
- Missing value: `.` (period, NOT `?`)

### Minimal Valid NEF File

```
data_my_project

save_nef_nmr_meta_data
   _nef_nmr_meta_data.sf_category          nef_nmr_meta_data
   _nef_nmr_meta_data.sf_framecode         nef_nmr_meta_data
   _nef_nmr_meta_data.format_name          nmr_exchange_format
   _nef_nmr_meta_data.format_version       1.1
   _nef_nmr_meta_data.program_name         NMrASTER
   _nef_nmr_meta_data.program_version      0.1.0
   _nef_nmr_meta_data.creation_date        2026-01-15T12:00:00
   _nef_nmr_meta_data.uuid                 NMrASTER-2026-01-15-123456
save_

save_nef_molecular_system
   _nef_molecular_system.sf_category       nef_molecular_system
   _nef_molecular_system.sf_framecode      nef_molecular_system

   loop_
      _nef_sequence.index
      _nef_sequence.chain_code
      _nef_sequence.sequence_code
      _nef_sequence.residue_name
      _nef_sequence.linking
      _nef_sequence.residue_variant
      _nef_sequence.cis_peptide

      1   A   1   MET   start    .   .
      2   A   2   GLN   middle   .   .
      3   A   3   ILE   middle   .   .
      4   A   4   PHE   end      .   .

   stop_
save_

save_nef_chemical_shift_list_default
   _nef_chemical_shift_list.sf_category    nef_chemical_shift_list
   _nef_chemical_shift_list.sf_framecode   nef_chemical_shift_list_default

   loop_
      _nef_chemical_shift.index
      _nef_chemical_shift.chain_code
      _nef_chemical_shift.sequence_code
      _nef_chemical_shift.residue_name
      _nef_chemical_shift.atom_name
      _nef_chemical_shift.value
      _nef_chemical_shift.value_uncertainty
      _nef_chemical_shift.element
      _nef_chemical_shift.isotope_number

      1    A   1   MET   CA    55.234   0.1   C   13
      2    A   1   MET   CB    32.567   0.1   C   13
      3    A   1   MET   N     120.45   0.2   N   15
      4    A   1   MET   H     8.234    0.02  H   1
      5    A   2   GLN   CA    56.789   0.1   C   13

   stop_
save_
```

### NEF Atom Name Wildcards

| Pattern | Meaning | Example | Matches |
|---------|---------|---------|---------|
| `X%` | Degenerate protons | `HB%` | HB1, HB2, HB3 (same shift) |
| `Xx`, `Xy` | Non-stereospecific | `HBx`, `HBy` | HB2 or HB3 (unknown which) |
| `Xn%` | Methyl group | `HG1%` | HG11, HG12, HG13 |
| `QX` | Pseudoatom | `QB` | Average of HB protons |

---

## Appendix B: KDE Library Interface

### Complete KDE Implementation

```rust
use std::collections::HashMap;
use std::path::Path;
use serde::{Serialize, Deserialize};

/// Complete KDE library for all amino acid/atom combinations
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct KDELibrary {
    /// Version of BMRB data used to generate
    pub bmrb_version: String,
    /// Generation timestamp
    pub generated_at: chrono::DateTime<chrono::Utc>,
    /// Number of entries used
    pub n_entries: usize,
    /// KDE for each (amino_acid, atom_name) pair
    distributions: HashMap<(AminoAcid, AtomName), KernelDensityEstimate>,
}

impl KDELibrary {
    /// Load from binary cache file
    pub fn load(path: &Path) -> Result<Self, KDEError> {
        let file = std::fs::File::open(path)?;
        let mmap = unsafe { memmap2::Mmap::map(&file)? };
        let library: Self = bincode::deserialize(&mmap)?;
        Ok(library)
    }
    
    /// Save to binary cache file
    pub fn save(&self, path: &Path) -> Result<(), KDEError> {
        let encoded = bincode::serialize(self)?;
        std::fs::write(path, encoded)?;
        Ok(())
    }
    
    /// Get KDE for specific amino acid and atom
    pub fn get(&self, aa: AminoAcid, atom: &AtomName) -> Option<&KernelDensityEstimate> {
        self.distributions.get(&(aa, atom.clone()))
    }
    
    /// Evaluate log-likelihood of a shift for given amino acid and atom
    /// Returns log(P(shift | amino_acid, atom))
    pub fn log_likelihood(&self, aa: AminoAcid, atom: &AtomName, shift: f64) -> f64 {
        match self.get(aa, atom) {
            Some(kde) => kde.log_density(shift),
            None => 0.0,  // Uniform prior for missing data (log(1) = 0)
        }
    }
    
    /// Build library from BMRB data
    pub fn build_from_bmrb(entries: &[BMRBEntry]) -> Self {
        let mut distributions = HashMap::new();
        
        // Group shifts by (aa, atom)
        let mut grouped: HashMap<(AminoAcid, AtomName), Vec<f64>> = HashMap::new();
        for entry in entries {
            for shift in &entry.shifts {
                // Only use unambiguous shifts
                if shift.ambiguity_code.unwrap_or(1) != 1 {
                    continue;
                }
                grouped
                    .entry((shift.residue_type, shift.atom_name.clone()))
                    .or_default()
                    .push(shift.chemical_shift);
            }
        }
        
        // Build KDE for each group
        for ((aa, atom), shifts) in grouped {
            if shifts.len() < 10 {
                tracing::warn!(
                    "Skipping {:?}/{:?}: only {} data points",
                    aa, atom, shifts.len()
                );
                continue;
            }
            
            // Filter outliers
            let filtered = filter_outliers_iqr(&shifts, 3.0);
            
            // Build KDE
            let mut kde = KernelDensityEstimate::new(filtered);
            
            // Pre-compute grid for fast evaluation
            let (min, max) = kde.data_range();
            let padding = (max - min) * 0.2;
            kde.precompute_grid(min - padding, max + padding, 1000);
            
            distributions.insert((aa, atom), kde);
        }
        
        Self {
            bmrb_version: "latest".into(),
            generated_at: chrono::Utc::now(),
            n_entries: entries.len(),
            distributions,
        }
    }
    
    /// Get all amino acids that have data for a given atom
    pub fn amino_acids_for_atom(&self, atom: &AtomName) -> Vec<AminoAcid> {
        self.distributions
            .keys()
            .filter(|(_, a)| a == atom)
            .map(|(aa, _)| *aa)
            .collect()
    }
    
    /// Get all atoms that have data for a given amino acid
    pub fn atoms_for_amino_acid(&self, aa: AminoAcid) -> Vec<AtomName> {
        self.distributions
            .keys()
            .filter(|(a, _)| *a == aa)
            .map(|(_, atom)| atom.clone())
            .collect()
    }
}

/// IQR-based outlier filtering
fn filter_outliers_iqr(data: &[f64], iqr_factor: f64) -> Vec<f64> {
    let mut sorted = data.to_vec();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
    
    let n = sorted.len();
    let q1 = sorted[n / 4];
    let q3 = sorted[3 * n / 4];
    let iqr = q3 - q1;
    
    let lower = q1 - iqr_factor * iqr;
    let upper = q3 + iqr_factor * iqr;
    
    data.iter()
        .filter(|&&x| x >= lower && x <= upper)
        .copied()
        .collect()
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct KernelDensityEstimate {
    /// Original data points (sorted)
    data: Vec<f64>,
    /// Bandwidth (Gaussian kernel std dev)
    bandwidth: f64,
    /// Pre-computed density grid for fast evaluation
    grid: Option<KDEGrid>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct KDEGrid {
    min: f64,
    max: f64,
    step: f64,
    /// Pre-computed density values
    density: Vec<f32>,  // f32 for storage efficiency
}

impl KernelDensityEstimate {
    /// Create new KDE with Silverman bandwidth
    pub fn new(mut data: Vec<f64>) -> Self {
        data.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let bandwidth = Self::silverman_bandwidth(&data);
        Self { data, bandwidth, grid: None }
    }
    
    /// Silverman's rule of thumb
    fn silverman_bandwidth(data: &[f64]) -> f64 {
        let n = data.len() as f64;
        let mean = data.iter().sum::<f64>() / n;
        let variance = data.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / n;
        let std_dev = variance.sqrt();
        
        // IQR calculation
        let q1 = data[data.len() / 4];
        let q3 = data[3 * data.len() / 4];
        let iqr = q3 - q1;
        
        let scale = std_dev.min(iqr / 1.34);
        0.9 * scale * n.powf(-0.2)
    }
    
    /// Evaluate density at point x
    pub fn density(&self, x: f64) -> f64 {
        if let Some(ref grid) = self.grid {
            return self.interpolate_grid(grid, x);
        }
        self.density_direct(x)
    }
    
    /// Direct density calculation (slower but exact)
    fn density_direct(&self, x: f64) -> f64 {
        let n = self.data.len() as f64;
        let h = self.bandwidth;
        let norm = 1.0 / (n * h * (2.0 * std::f64::consts::PI).sqrt());
        
        self.data.iter()
            .map(|&xi| (-0.5 * ((x - xi) / h).powi(2)).exp())
            .sum::<f64>() * norm
    }
    
    /// Log density (numerically stable)
    pub fn log_density(&self, x: f64) -> f64 {
        let d = self.density(x);
        if d > 0.0 {
            d.ln()
        } else {
            f64::NEG_INFINITY
        }
    }
    
    /// Pre-compute density grid
    pub fn precompute_grid(&mut self, min: f64, max: f64, n_points: usize) {
        let step = (max - min) / (n_points - 1) as f64;
        let density: Vec<f32> = (0..n_points)
            .map(|i| self.density_direct(min + i as f64 * step) as f32)
            .collect();
        
        self.grid = Some(KDEGrid { min, max, step, density });
    }
    
    /// Interpolate from pre-computed grid
    fn interpolate_grid(&self, grid: &KDEGrid, x: f64) -> f64 {
        if x < grid.min || x > grid.max {
            return self.density_direct(x);  // Fallback for out-of-range
        }
        
        let idx = ((x - grid.min) / grid.step) as usize;
        let idx = idx.min(grid.density.len() - 2);
        
        let t = (x - (grid.min + idx as f64 * grid.step)) / grid.step;
        let d0 = grid.density[idx] as f64;
        let d1 = grid.density[idx + 1] as f64;
        
        d0 + t * (d1 - d0)  // Linear interpolation
    }
    
    /// Get data range
    pub fn data_range(&self) -> (f64, f64) {
        (*self.data.first().unwrap(), *self.data.last().unwrap())
    }
    
    /// Get bandwidth
    pub fn bandwidth(&self) -> f64 {
        self.bandwidth
    }
    
    /// Number of data points
    pub fn n_points(&self) -> usize {
        self.data.len()
    }
}

#[derive(Debug, thiserror::Error)]
pub enum KDEError {
    #[error("IO error: {0}")]
    Io(#[from] std::io::Error),
    #[error("Serialization error: {0}")]
    Bincode(#[from] bincode::Error),
    #[error("Insufficient data for KDE: {n_points} points (need >= 10)")]
    InsufficientData { n_points: usize },
}
```

---

## Appendix C: STAR Format Parser (nom)

```rust
use nom::{
    IResult,
    branch::alt,
    bytes::complete::{tag, tag_no_case, take_until, take_while, take_while1},
    character::complete::{char, line_ending, multispace0, multispace1, space0, space1},
    combinator::{map, opt, recognize, value},
    multi::{many0, many1, separated_list0},
    sequence::{delimited, pair, preceded, terminated, tuple},
};

#[derive(Debug, Clone)]
pub enum StarValue {
    String(String),
    Float(f64),
    Integer(i64),
    Missing,  // .
}

#[derive(Debug, Clone)]
pub struct Loop {
    pub tags: Vec<String>,
    pub data: Vec<Vec<StarValue>>,
}

#[derive(Debug, Clone)]
pub struct Saveframe {
    pub name: String,
    pub category: String,
    pub tags: HashMap<String, StarValue>,
    pub loops: Vec<Loop>,
}

#[derive(Debug, Clone)]
pub struct DataBlock {
    pub name: String,
    pub saveframes: Vec<Saveframe>,
}

/// Parse STAR file
pub fn parse_star(input: &str) -> IResult<&str, DataBlock> {
    let (input, _) = multispace0(input)?;
    let (input, name) = parse_data_block_name(input)?;
    let (input, saveframes) = many0(preceded(multispace0, parse_saveframe))(input)?;
    
    Ok((input, DataBlock { name: name.to_string(), saveframes }))
}

fn parse_data_block_name(input: &str) -> IResult<&str, &str> {
    preceded(
        tag_no_case("data_"),
        take_while1(|c: char| !c.is_whitespace())
    )(input)
}

fn parse_saveframe(input: &str) -> IResult<&str, Saveframe> {
    let (input, _) = tag_no_case("save_")(input)?;
    let (input, name) = take_while1(|c: char| !c.is_whitespace())(input)?;
    let (input, _) = multispace0(input)?;
    
    // Parse tags and loops until save_
    let (input, (tags, loops)) = parse_saveframe_content(input)?;
    
    let (input, _) = multispace0(input)?;
    let (input, _) = tag_no_case("save_")(input)?;
    
    // Extract category from tags
    let category = tags
        .get(&format!("_{}.sf_category", name))
        .or_else(|| tags.values().next())
        .map(|v| match v {
            StarValue::String(s) => s.clone(),
            _ => String::new(),
        })
        .unwrap_or_default();
    
    Ok((input, Saveframe {
        name: name.to_string(),
        category,
        tags,
        loops,
    }))
}

fn parse_saveframe_content(input: &str) -> IResult<&str, (HashMap<String, StarValue>, Vec<Loop>)> {
    let mut tags = HashMap::new();
    let mut loops = Vec::new();
    let mut remaining = input;
    
    loop {
        let (input, _) = multispace0(remaining)?;
        
        // Check for end of saveframe
        if input.starts_with("save_") && !input[5..].starts_with(|c: char| c.is_alphanumeric() || c == '_') {
            return Ok((input, (tags, loops)));
        }
        
        // Try to parse a loop
        if let Ok((input, lp)) = parse_loop(input) {
            loops.push(lp);
            remaining = input;
            continue;
        }
        
        // Try to parse a tag
        if let Ok((input, (name, value))) = parse_tag(input) {
            tags.insert(name, value);
            remaining = input;
            continue;
        }
        
        // Nothing matched, we're done
        return Ok((remaining, (tags, loops)));
    }
}

fn parse_tag(input: &str) -> IResult<&str, (String, StarValue)> {
    let (input, name) = preceded(char('_'), take_while1(|c: char| c != ' ' && c != '\t' && c != '\n'))(input)?;
    let (input, _) = space1(input)?;
    let (input, value) = parse_value(input)?;
    
    Ok((input, (format!("_{}", name), value)))
}

fn parse_loop(input: &str) -> IResult<&str, Loop> {
    let (input, _) = tag_no_case("loop_")(input)?;
    let (input, _) = multispace0(input)?;
    
    // Parse column headers
    let (input, tags) = many1(terminated(
        preceded(char('_'), take_while1(|c: char| !c.is_whitespace())),
        multispace1
    ))(input)?;
    
    let tags: Vec<String> = tags.into_iter().map(|s| format!("_{}", s)).collect();
    let n_cols = tags.len();
    
    // Parse data rows
    let (input, values) = many0(preceded(
        multispace0,
        parse_value
    ))(input)?;
    
    // Check for stop_
    let (input, _) = multispace0(input)?;
    let (input, _) = tag_no_case("stop_")(input)?;
    
    // Reshape values into rows
    let data: Vec<Vec<StarValue>> = values
        .chunks(n_cols)
        .map(|chunk| chunk.to_vec())
        .collect();
    
    Ok((input, Loop { tags, data }))
}

fn parse_value(input: &str) -> IResult<&str, StarValue> {
    alt((
        // Missing value
        value(StarValue::Missing, char('.')),
        // Semicolon-delimited string
        map(parse_semicolon_string, |s| StarValue::String(s.to_string())),
        // Single-quoted string
        map(
            delimited(char('\''), take_until("'"), char('\'')),
            |s: &str| StarValue::String(s.to_string())
        ),
        // Double-quoted string
        map(
            delimited(char('"'), take_until("\""), char('"')),
            |s: &str| StarValue::String(s.to_string())
        ),
        // Try float
        map(parse_float, StarValue::Float),
        // Try integer
        map(parse_integer, StarValue::Integer),
        // Unquoted string
        map(
            take_while1(|c: char| !c.is_whitespace()),
            |s: &str| StarValue::String(s.to_string())
        ),
    ))(input)
}

fn parse_semicolon_string(input: &str) -> IResult<&str, &str> {
    delimited(
        pair(char(';'), line_ending),
        take_until("\n;"),
        pair(line_ending, char(';'))
    )(input)
}

fn parse_float(input: &str) -> IResult<&str, f64> {
    let (input, s) = recognize(tuple((
        opt(char('-')),
        take_while1(|c: char| c.is_ascii_digit()),
        char('.'),
        take_while1(|c: char| c.is_ascii_digit()),
        opt(tuple((
            alt((char('e'), char('E'))),
            opt(alt((char('+'), char('-')))),
            take_while1(|c: char| c.is_ascii_digit()),
        ))),
    )))(input)?;
    
    let f: f64 = s.parse().map_err(|_| nom::Err::Error(nom::error::Error::new(input, nom::error::ErrorKind::Float)))?;
    Ok((input, f))
}

fn parse_integer(input: &str) -> IResult<&str, i64> {
    let (input, s) = recognize(pair(
        opt(char('-')),
        take_while1(|c: char| c.is_ascii_digit()),
    ))(input)?;
    
    let i: i64 = s.parse().map_err(|_| nom::Err::Error(nom::error::Error::new(input, nom::error::ErrorKind::Digit)))?;
    Ok((input, i))
}
```

---

## Appendix D: Quick Start Commands for Claude Code

When implementing NMrASTER, use these commands to bootstrap the project:

```bash
# Create workspace
mkdir nmraster && cd nmraster
cargo init --name nmraster-workspace

# Create all crates
mkdir -p crates
for crate in core topology experiments statistics inference io cli; do
    cargo new --lib "crates/nmraster-$crate"
done
cargo new --bin "crates/nmraster-cli"

# Create data directories
mkdir -p data/{topology,experiments,statistics}
mkdir -p tests/fixtures

# Initialize git
git init
echo "target/\ndata/statistics/*.bin" > .gitignore

# Run first build to verify structure
cargo build
```

**Implementation Order:**
1. `nmraster-core`: Basic types (AminoAcid, AtomName, Peak, SpinSystem)
2. `nmraster-topology`: Load amino acid TOML files, NEF atom naming
3. `nmraster-io`: STAR parser, NEF reader/writer
4. `nmraster-statistics`: KDE implementation, BMRB download
5. `nmraster-experiments`: Experiment definitions, magnetization pathways
6. `nmraster-inference`: Factor graph, belief propagation
7. `nmraster-cli`: Command-line interface, benchmark framework

**Test with:**
```bash
# Run unit tests
cargo test

# Run benchmarks
cargo bench

# Build release
cargo build --release

# Test BMRB benchmark
./target/release/nmraster benchmark --bmrb 4493 --experiments hnca,hncacb
```
