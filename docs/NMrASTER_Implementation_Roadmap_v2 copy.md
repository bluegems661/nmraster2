# NMrASTER: Unified NMR Assignment Platform

## Implementation Roadmap & Technical Specification

**Version 2.0 | January 2026**

> **Note**: This is version 2.0 of the roadmap featuring the refined Peak Graph architecture. The original documents have been preserved as `*_LEGACY.md` files for reference.

---

## Executive Summary

NMrASTER is a novel, unified NMR protein assignment platform built in Rust that treats assignment as a single probabilistic inference problem rather than a fragmented pipeline.

### Key Innovations

1. **Peak Graph Architecture**: Unified data structure representing peaks, spin systems, and sequential connectivity as a single graph
2. **Observation-based unified assignment**: Every peak is a factor graph observation processed simultaneously
3. **Coarse-to-fine tolerance annealing**: Progressive tightening from broad chemical shift windows to optimal linewidth
4. **Joint KDE spin system typing**: Multi-atom probability distributions for amino acid classification
5. **Extensible experiment library**: Physical descriptors for each dimension enabling automatic inter/intra residue matching
6. **Hybrid inference**: Factor graphs + Convex Combination BP + Hungarian extraction for guaranteed convergence

### Target Performance

- Process 200-residue proteins with ~2000 peaks in <10 seconds on Apple M3
- Achieve >95% backbone assignment accuracy on well-resolved spectra
- Provide calibrated uncertainty estimates via target-decoy FDR

---

## Critical Design Principles

### PRINCIPLE 1: KDE-Only Chemical Shift Knowledge (NO HARDCODED RANGES)

**This is the most important design principle of the entire system.**

All chemical shift knowledge MUST come from BMRB-derived Kernel Density Estimate (KDE) distributions.

### PRINCIPLE 2: Tolerances Derived from KDE Bandwidth

Chemical shift matching tolerances should be derived from KDE properties, not hardcoded.

### PRINCIPLE 3: All Probabilities Flow Through Factor Graph

Every decision in the assignment process should be represented as a factor in the factor graph.

---

## Phase 1: Foundation (Weeks 1-4)

### Milestone 1.1: Core Types with Peak Graph Architecture (Week 1)

The fundamental data model is the **Peak Graph** - a unified representation that captures peaks, spin systems, and their relationships in a single structure.

**Core Identifiers:**
```rust
pub struct PeakId(pub u32);
pub struct SpinSystemId(pub u32);
pub struct ResidueId(pub i32);
pub struct ExperimentId(pub u32);
```

**Core Data Structures:**

```rust
/// An observed peak in a spectrum
pub struct Peak {
    pub id: PeakId,
    pub experiment_id: ExperimentId,
    pub shifts: Vec<f64>,           // Chemical shifts per dimension
    pub intensity: f64,
    pub volume: Option<f64>,
    pub sign: i8,                   // +1 or -1 (for HNCACB)
}

/// A spin system represents all chemical shifts belonging to one residue
pub struct SpinSystem {
    pub id: SpinSystemId,
    pub h_shift: f64,               // Root H shift from HSQC
    pub n_shift: f64,               // Root N shift from HSQC
    pub intra_shifts: HashMap<AtomName, ShiftObservation>,  // Same residue
    pub inter_shifts: HashMap<AtomName, ShiftObservation>,  // Previous residue (i-1)
    pub type_probabilities: HashMap<AminoAcid, f64>,        // From KDE typing
    pub assigned_residue: Option<ResidueId>,
    pub assignment_confidence: f64,
    pub source_peaks: Vec<PeakId>,
}

/// A potential sequential link between two spin systems
pub struct SequentialLink {
    pub predecessor: SpinSystemId,  // Position i
    pub successor: SpinSystemId,    // Position i+1
    pub score: f64,
    pub atom_matches: Vec<AtomMatch>,
}

/// The Peak Graph: central data structure
pub struct PeakGraph {
    // Raw Data
    pub peaks: HashMap<PeakId, Peak>,
    pub experiments: HashMap<ExperimentId, ExperimentInfo>,
    
    // Derived Structure
    pub spin_systems: HashMap<SpinSystemId, SpinSystem>,
    pub sequential_links: Vec<SequentialLink>,
    
    // Sequence Information
    pub sequence: Vec<(ResidueId, AminoAcid)>,
    pub aa_counts: HashMap<AminoAcid, usize>,
    
    // Assignment State
    pub assignments: HashMap<SpinSystemId, ResidueId>,
    pub marginals: HashMap<SpinSystemId, HashMap<ResidueId, f64>>,
    
    // Indexing for fast lookup
    pub peaks_by_experiment: HashMap<ExperimentId, Vec<PeakId>>,
    pub hn_groups: HashMap<HNKey, Vec<PeakId>>,
}
```

### Milestone 1.2: Amino Acid Topology (Weeks 1-2)

*(Unchanged from v1 - see legacy document)*

### Milestone 1.3: Experiment Library Foundation (Weeks 2-4)

*(Unchanged from v1 - see legacy document)*

---

## Phase 2: Statistical Engine (Weeks 5-8)

### Milestone 2.1: BMRB Data Pipeline (Weeks 5-6)

*(Unchanged from v1 - see legacy document)*

### Milestone 2.2: KDE Engine (Weeks 6-7)

*(Unchanged from v1 - see legacy document)*

### Milestone 2.3: Joint KDE for Spin System Typing (Weeks 7-8)

**Updated to work with SpinSystem struct:**

```rust
impl SpinSystemTyper {
    /// Type a spin system using its observed shifts
    pub fn type_spin_system(
        &self,
        spin_system: &SpinSystem,
        sequence_counts: &HashMap<AminoAcid, usize>,
    ) -> HashMap<AminoAcid, f64> {
        // Collect all intra-residue shifts
        let mut shifts = HashMap::new();
        shifts.insert(AtomName::h(), spin_system.h_shift);
        shifts.insert(AtomName::n(), spin_system.n_shift);
        
        for (atom, obs) in &spin_system.intra_shifts {
            shifts.insert(atom.clone(), obs.value);
        }
        
        self.type_probabilities(&shifts, sequence_counts)
    }
}
```

---

## Phase 3: Peak Graph Construction & Factor Graph Inference (Weeks 9-14)

### Milestone 3.1: Peak Graph Builder (Weeks 9-10) — **NEW**

**Deliverables:**
- Peak loading from multiple experiments
- H-N grouping to form spin systems
- Intra/inter shift extraction based on experiment definitions
- Sequential link discovery

```rust
/// Builder for constructing a PeakGraph from experimental data
pub struct PeakGraphBuilder {
    h_tolerance: f64,
    n_tolerance: f64,
    seq_tolerance: ToleranceSet,
    typer: SpinSystemTyper,
}

impl PeakGraphBuilder {
    /// Build the peak graph from peak lists
    pub fn build(
        &self,
        peak_lists: &HashMap<String, Vec<Peak>>,
        experiments: &HashMap<String, ExperimentDefinition>,
        sequence: &str,
    ) -> PeakGraph {
        let mut graph = PeakGraph::new();
        graph.set_sequence(sequence);
        
        // Step 1: Load all peaks
        // Step 2: Group peaks by H-N to form spin systems
        // Step 3: Build spin systems from groups
        // Step 4: Type spin systems using KDEs
        // Step 5: Find sequential links
        
        graph
    }
}
```

### Milestone 3.2: Factor Graph Structure (Weeks 10-11) — **UPDATED**

**Simplified factor graph focused on spin system → residue assignment:**

```rust
/// Variable node in factor graph
pub enum Variable {
    SpinSystemAssignment {
        spin_system_id: SpinSystemId,
        possible_positions: Vec<ResidueId>,
    },
}

/// Factor node in factor graph
pub enum Factor {
    /// P(amino_acid_type | shifts) from KDE typing
    TypeLikelihood {
        spin_system: SpinSystemId,
        position_log_probs: HashMap<ResidueId, f64>,
    },
    
    /// Sequential connectivity constraint
    SequentialConnectivity {
        predecessor: SpinSystemId,
        successor: SpinSystemId,
        link_score: f64,
    },
    
    /// Each position assigned at most once
    PositionUniqueness {
        position: ResidueId,
        competing_systems: Vec<SpinSystemId>,
    },
    
    /// Amino acid count constraint
    TypeCount {
        amino_acid: AminoAcid,
        expected_count: usize,
        candidate_systems: Vec<SpinSystemId>,
    },
}

/// Factor graph for NMR assignment
pub struct AssignmentFactorGraph {
    pub variables: HashMap<SpinSystemId, Variable>,
    pub factors: Vec<Factor>,
    pub var_to_factors: HashMap<SpinSystemId, Vec<usize>>,
    pub factor_to_vars: HashMap<usize, Vec<SpinSystemId>>,
    pub messages_to_factor: HashMap<(SpinSystemId, usize), Message>,
    pub messages_to_var: HashMap<(usize, SpinSystemId), Message>,
}

/// Message represents probability distribution over residue positions
pub struct Message {
    pub log_probs: HashMap<ResidueId, f64>,
}
```

### Milestone 3.3: Belief Propagation Engine (Weeks 11-13)

*(Largely unchanged - see legacy document for full implementation)*

### Milestone 3.4: Coarse-to-Fine Tolerance Annealing (Weeks 13-14) — **UPDATED**

**Integrated with Peak Graph:**

```rust
/// Annealed assignment engine - integrates everything
pub struct AnnealedAssignment {
    schedule: ToleranceSchedule,
    bp_config: BPConfig,
    typer: SpinSystemTyper,
}

impl AnnealedAssignment {
    pub fn run(
        &self,
        peak_lists: &HashMap<String, Vec<Peak>>,
        experiments: &HashMap<String, ExperimentDefinition>,
        sequence: &str,
    ) -> AssignmentResult {
        let mut builder = PeakGraphBuilder::new(self.typer.clone());
        let mut peak_graph = builder.build(peak_lists, experiments, sequence);
        
        for stage in 0..self.schedule.n_stages {
            // Interpolate tolerance for this stage
            let t = stage as f64 / (self.schedule.n_stages - 1) as f64;
            let current_tol = ToleranceSet::interpolate(
                &self.schedule.initial, &self.schedule.final_, t
            );
            
            // Rebuild sequential links with new tolerance
            builder.seq_tolerance = current_tol;
            builder.find_sequential_links(&mut peak_graph);
            
            // Build factor graph and run BP
            let mut factor_graph = AssignmentFactorGraph::from_peak_graph(&peak_graph);
            let bp = BeliefPropagation::new(self.bp_config.clone());
            bp.run(&mut factor_graph);
            
            // Update marginals in peak graph
            for (&ss_id, _) in &peak_graph.spin_systems {
                peak_graph.marginals.insert(ss_id, bp.marginal(&factor_graph, ss_id));
            }
        }
        
        // Extract final assignment using Hungarian algorithm
        self.extract_assignment(&peak_graph)
    }
}
```

---

## Phase 4: I/O & Integration (Weeks 15-17)

*(Unchanged from v1 - see legacy document)*

---

## Phase 5: Validation & Optimization (Weeks 18-20)

*(Unchanged from v1 - see legacy document)*

---

## Phase 6: Documentation & Release (Week 21)

*(Unchanged from v1 - see legacy document)*

---

## Timeline Summary

| Phase | Weeks | Milestones |
|-------|-------|------------|
| 1. Foundation | 1-4 | Core types with Peak Graph, Topology, Experiments |
| 2. Statistics | 5-8 | BMRB pipeline, KDE engine, Spin system typing |
| 3. Inference | 9-14 | Peak Graph builder, Factor graph, BP engine, Annealing |
| 4. I/O | 15-17 | NEF support, Peak list formats, CLI |
| 5. Validation | 18-20 | Tests, Target-decoy, Optimization |
| 6. Release | 21 | Documentation, Packaging |

---

## Implementation Order

1. `nmraster-core`: Basic types with Peak Graph architecture
2. `nmraster-topology`: Load amino acid TOML files, NEF atom naming
3. `nmraster-io`: STAR parser, NEF reader/writer
4. `nmraster-statistics`: KDE implementation, BMRB download
5. `nmraster-experiments`: Experiment definitions, magnetization pathways
6. `nmraster-inference`: Peak Graph builder, Factor graph, Belief propagation
7. `nmraster-cli`: Command-line interface, benchmark framework

---

## Key Changes from v1

1. **Introduced `PeakGraph` as central data structure** - Unifies peaks, spin systems, and sequential links
2. **Refined `SpinSystem` struct** - Clearer separation of intra/inter shifts with `ShiftObservation`
3. **Simplified factor graph** - Variables are now just spin system assignments
4. **Integrated `PeakGraphBuilder`** - New component for constructing the graph from raw peaks
5. **Updated `AnnealedAssignment`** - Now orchestrates the full pipeline using PeakGraph
