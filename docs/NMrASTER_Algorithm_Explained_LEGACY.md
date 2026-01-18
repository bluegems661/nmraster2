# NMrASTER Algorithm Explained in Simple Words

## The Goal

You have a protein with a known sequence (e.g., "MQIFVKTLTG..."). You've recorded several NMR spectra (HSQC, HNCA, HNCACB, etc.) and picked peaks from them. Each peak is just a set of coordinates (chemical shifts) - you don't know which residue it belongs to.

**The algorithm's job: Figure out which peak belongs to which residue in the sequence.**

---

## Step-by-Step Walkthrough

### STEP 1: Load Everything

**What happens:**
- Load the protein sequence (e.g., 76 amino acids for ubiquitin)
- Load all peak lists from your experiments
- Load the pre-computed chemical shift statistics (KDEs) from BMRB

**Example:**
```
Sequence: M-Q-I-F-V-K-T-L-T-G-K-T-I-T-L-E-V-E-P-S-D-T-I-E-N-V-K...
Peaks from HSQC: 74 peaks (each is an H,N coordinate pair)
Peaks from HNCA: 148 peaks (each is an H,N,CA coordinate triple)
Peaks from HNCACB: 280 peaks (each is an H,N,C coordinate triple, could be CA or CB)
```

---

### STEP 2: Group Peaks into Spin Systems

**What is a spin system?**
A spin system is a collection of chemical shifts that all belong to the same residue. Think of it as a "fingerprint" for one amino acid in the protein.

**How we group them:**
1. Start with the HSQC - each peak represents one H-N pair (one residue's backbone amide)
2. For each HSQC peak, find peaks in 3D spectra (HNCA, HNCACB, etc.) that have matching H and N coordinates
3. Group all matching peaks together into one spin system

**Example of one spin system:**
```
Spin System #23:
  - H = 8.45 ppm (from HSQC)
  - N = 120.3 ppm (from HSQC)
  - CA = 55.2 ppm (from HNCA, intra-residue peak)
  - CA(i-1) = 62.1 ppm (from HNCA, inter-residue peak)
  - CB = 38.7 ppm (from HNCACB, intra-residue peak)
  - CB(i-1) = 32.4 ppm (from HNCACB, inter-residue peak)
```

**Important distinction:**
- **Intra peaks** = chemical shifts from the SAME residue (i)
- **Inter peaks** = chemical shifts from the PREVIOUS residue (i-1)

In HNCA, you see TWO CA peaks for each H-N: one from residue i (stronger), one from residue i-1 (weaker). This is KEY for sequential assignment.

---

### STEP 3: Type Each Spin System (What Amino Acid Could It Be?)

**The question:** Given the chemical shifts in a spin system, what amino acid type is it most likely to be?

**How we answer it - using KDE (NOT hardcoded rules):**

For each amino acid type (Ala, Val, Gly, etc.), we have a probability distribution of where its atoms typically appear. These distributions were learned from thousands of proteins in the BMRB database.

**Example calculation for Spin System #23:**
```
Observed: CA = 55.2 ppm, CB = 38.7 ppm

Ask each KDE: "How likely is this shift for this amino acid?"

P(CA=55.2 | Alanine) = 0.02   (Ala CA is usually ~53 ppm, this is a bit high)
P(CA=55.2 | Valine)  = 0.15   (Val CA is usually ~62 ppm, this is low)
P(CA=55.2 | Glutamine) = 0.35 (Gln CA is usually ~56 ppm, close!)
P(CA=55.2 | Phenylalanine) = 0.28 (Phe CA is usually ~58 ppm, possible)

P(CB=38.7 | Alanine) = 0.00   (Ala CB is ~19 ppm, way off!)
P(CB=38.7 | Valine)  = 0.01   (Val CB is ~32 ppm, not great)
P(CB=38.7 | Glutamine) = 0.05 (Gln CB is ~29 ppm, not great)
P(CB=38.7 | Phenylalanine) = 0.42 (Phe CB is ~39 ppm, excellent match!)

Combined (multiply):
P(Ala) = 0.02 Ã— 0.00 = 0.00  â†’ Definitely not Alanine
P(Val) = 0.15 Ã— 0.01 = 0.0015
P(Gln) = 0.35 Ã— 0.05 = 0.0175
P(Phe) = 0.28 Ã— 0.42 = 0.1176 â†’ Most likely Phenylalanine!
```

**Output:** Each spin system gets a probability distribution over all 20 amino acid types.

---

### STEP 4: Find Sequential Connections

**The key insight:** Inter-residue peaks connect neighboring spin systems.

If Spin System A has an inter-residue CA(i-1) at 55.2 ppm, and Spin System B has an intra-residue CA at 55.2 ppm, then **A might follow B in the sequence**.

**How we find connections:**

```
Spin System #23 (intra CA = 55.2, intra CB = 38.7)
Spin System #47 (inter CA = 55.1, inter CB = 38.8)  â† These match!

Conclusion: Spin System #47 might be the residue AFTER Spin System #23
            (i.e., #47 is at position i, #23 is at position i-1)
```

**We score each potential connection:**
- How close are the inter peaks of one system to the intra peaks of another?
- Closer = higher probability of being sequential neighbors

**Output:** A list of possible sequential links with confidence scores.

---

### STEP 5: Build the Factor Graph

**What is a factor graph?**
It's a way to represent all the constraints and probabilities in one unified structure. Think of it as a big web connecting:

1. **Variables** (things we want to figure out):
   - Which sequence position does each spin system belong to?
   - What amino acid type is each spin system?

2. **Factors** (constraints and evidence):
   - Chemical shift likelihood: "Given these shifts, how likely is this amino acid type?"
   - Sequential connectivity: "These two spin systems have matching inter/intra peaks"
   - Uniqueness: "Each sequence position can only be assigned once"
   - Count constraint: "The sequence has 5 Valines, so exactly 5 spin systems should be Val"

**Visual representation:**
```
[Spin System 1] ----[Chemical Shift Factor]---- [Type: Ala? Val? Gly?...]
       |
       |----[Sequential Factor]---- [Spin System 2]
       |
       |----[Position Factor]---- [Sequence Position 1? 2? 3?...]
       |
[Uniqueness Factor: Position 5 can only be used once]
```

---

### STEP 6: Run Belief Propagation (The Core Algorithm)

**What is Belief Propagation?**
It's a message-passing algorithm. Each node in the factor graph sends "messages" to its neighbors saying "based on what I know, here's what I think you should be."

**How it works:**

1. **Initialize:** Every spin system starts with equal probability for all possible assignments

2. **Iterate:** Repeat until stable:
   
   a. Each **variable** collects messages from all connected factors and updates its belief
   
   b. Each **factor** collects messages from all connected variables and sends updated messages back
   
   c. Messages are "damped" (mixed with previous messages) to prevent oscillation

3. **Converge:** After many iterations, beliefs stabilize

**Example of one iteration:**

```
Spin System #23 receives messages:
  - From Chemical Shift Factor: "You look like Phe (0.45) or Tyr (0.30)"
  - From Sequential Factor: "Your neighbor thinks you're before a Gly, so probably not Pro"
  - From Count Factor: "We still need 2 more Phe assignments"

Spin System #23 updates its belief:
  Before: P(Phe)=0.30, P(Tyr)=0.25, P(Val)=0.20, ...
  After:  P(Phe)=0.52, P(Tyr)=0.28, P(Val)=0.08, ...

Spin System #23 sends messages to neighbors:
  - To Sequential Factor: "I'm probably Phe at position 4"
```

---

### STEP 7: Coarse-to-Fine Tolerance Annealing

**The problem:** If we're too strict about matching peaks, we might miss correct matches due to small errors. If we're too loose, we get too many false matches.

**The solution:** Start loose, then tighten gradually.

**How it works:**

```
Stage 1: Tolerance = Â±0.1 ppm for H, Â±1.0 ppm for N and C
  - Many possible connections (some wrong)
  - BP converges to rough solution
  
Stage 2: Tolerance = Â±0.07 ppm for H, Â±0.7 ppm for N and C
  - Fewer connections (wrong ones start dropping out)
  - BP refines the solution
  
Stage 3: Tolerance = Â±0.05 ppm for H, Â±0.5 ppm for N and C
  - Even fewer connections
  - Solution getting cleaner
  
Stage 4: Tolerance = Â±0.03 ppm for H, Â±0.3 ppm for N and C
  - Close to optimal linewidth
  - Only confident matches remain
  
Stage 5: Final tolerance (optimal linewidth)
  - Final solution
```

At each stage, we run BP to convergence before tightening.

---

### STEP 8: Enforce Amino Acid Counts

**The constraint:** The sequence tells us exactly how many of each amino acid type we have.

Example for ubiquitin:
```
Sequence: MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG

Count: A=2, C=0, D=5, E=6, F=2, G=6, H=1, I=7, K=7, L=9, M=1, N=2, P=3, Q=6, R=4, S=2, T=7, V=4, W=0, Y=1
```

**How we enforce it:**

- **Early stages:** Relaxed - allow more spin systems of each type than the sequence has (exploration)
- **Later stages:** Strict - must match exactly (exploitation)

```
Stage 1: Allow up to 2Ã— the sequence count (exploring possibilities)
Stage 3: Allow up to 1.5Ã— the sequence count
Stage 5: Allow exactly the sequence count (final answer must be consistent)
```

---

### STEP 9: Extract Final Assignment

**After BP converges:**

Each spin system has a probability distribution over sequence positions. We need to pick the best assignment.

**Method:** Hungarian algorithm (optimal bipartite matching)

1. Create a cost matrix: rows = spin systems, columns = sequence positions
2. Cost = negative log probability (lower = better match)
3. Hungarian algorithm finds the assignment that minimizes total cost
4. Each spin system gets assigned to exactly one position (or left unassigned)

**Example output:**
```
Spin System #1  â†’ Position 2 (Gln) with confidence 0.98
Spin System #2  â†’ Position 3 (Ile) with confidence 0.95
Spin System #3  â†’ Position 4 (Phe) with confidence 0.99
Spin System #4  â†’ Position 5 (Val) with confidence 0.92
...
Spin System #23 â†’ Position 27 (Lys) with confidence 0.87
...
Spin System #74 â†’ UNASSIGNED (confidence too low)
```

---

### STEP 10: Output Results

**Generate NEF file with assignments:**

```
save_nef_chemical_shift_list_assigned
   loop_
      _nef_chemical_shift.chain_code
      _nef_chemical_shift.sequence_code
      _nef_chemical_shift.residue_name
      _nef_chemical_shift.atom_name
      _nef_chemical_shift.value

      A   2   GLN   H     8.92
      A   2   GLN   N     121.3
      A   2   GLN   CA    55.8
      A   2   GLN   CB    28.9
      A   3   ILE   H     8.21
      A   3   ILE   N     119.7
      ...
   stop_
save_
```

---

## Visual Summary of the Algorithm

```
â”Œâ”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”
â”‚                           INPUT                                          â”‚
â”‚  â€¢ Protein sequence (FASTA)                                             â”‚
â”‚  â€¢ Peak lists from multiple experiments (HSQC, HNCA, HNCACB, etc.)     â”‚
â”‚  â€¢ Pre-computed BMRB statistics (KDE distributions)                     â”‚
â””â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”˜
                                    â”‚
                                    â–¼
â”Œâ”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”
â”‚  STEP 1-2: GROUP PEAKS INTO SPIN SYSTEMS                                â”‚
â”‚  â€¢ Match peaks across experiments by H,N coordinates                    â”‚
â”‚  â€¢ Separate intra (same residue) from inter (previous residue) peaks   â”‚
â”‚  â€¢ Result: ~N spin systems (one per observable residue)                â”‚
â””â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”˜
                                    â”‚
                                    â–¼
â”Œâ”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”
â”‚  STEP 3: TYPE SPIN SYSTEMS                                              â”‚
â”‚  â€¢ For each spin system, query KDEs: P(shifts | amino acid type)       â”‚
â”‚  â€¢ Result: probability distribution over 20 amino acid types           â”‚
â”‚  â€¢ Example: SS#23 â†’ P(Phe)=0.45, P(Tyr)=0.30, P(Trp)=0.15, ...        â”‚
â””â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”˜
                                    â”‚
                                    â–¼
â”Œâ”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”
â”‚  STEP 4: FIND SEQUENTIAL CONNECTIONS                                    â”‚
â”‚  â€¢ Match inter peaks of SS(i) with intra peaks of SS(i-1)              â”‚
â”‚  â€¢ Score each potential link by chemical shift agreement                â”‚
â”‚  â€¢ Result: graph of possible sequential neighbors                       â”‚
â””â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”˜
                                    â”‚
                                    â–¼
â”Œâ”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”
â”‚  STEP 5: BUILD FACTOR GRAPH                                             â”‚
â”‚  â€¢ Variables: spin system â†’ sequence position assignments               â”‚
â”‚  â€¢ Factors: chemical shift likelihood, sequential links, uniqueness    â”‚
â”‚  â€¢ All constraints encoded in one unified probabilistic model          â”‚
â””â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”˜
                                    â”‚
                                    â–¼
â”Œâ”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”
â”‚  STEP 6-8: BELIEF PROPAGATION WITH ANNEALING                           â”‚
â”‚                                                                         â”‚
â”‚  â”Œâ”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”   â”‚
â”‚  â”‚  FOR each tolerance stage (loose â†’ tight):                      â”‚   â”‚
â”‚  â”‚    1. Update factor potentials with current tolerance           â”‚   â”‚
â”‚  â”‚    2. Run BP until convergence:                                 â”‚   â”‚
â”‚  â”‚       â€¢ Variables send messages to factors                      â”‚   â”‚
â”‚  â”‚       â€¢ Factors send messages to variables                      â”‚   â”‚
â”‚  â”‚       â€¢ Repeat until messages stop changing                     â”‚   â”‚
â”‚  â”‚    3. Tighten amino acid count constraints                      â”‚   â”‚
â”‚  â”‚    4. Prune low-probability assignments                         â”‚   â”‚
â”‚  â””â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”˜   â”‚
â”‚                                                                         â”‚
â”‚  Result: converged beliefs for each spin system                        â”‚
â””â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”˜
                                    â”‚
                                    â–¼
â”Œâ”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”
â”‚  STEP 9: EXTRACT FINAL ASSIGNMENT                                       â”‚
â”‚  â€¢ Convert beliefs to cost matrix                                       â”‚
â”‚  â€¢ Run Hungarian algorithm for optimal matching                         â”‚
â”‚  â€¢ Assign confidence scores based on marginal probabilities            â”‚
â””â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”˜
                                    â”‚
                                    â–¼
â”Œâ”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”
â”‚                           OUTPUT                                         â”‚
â”‚  â€¢ NEF file with sequence-specific assignments                          â”‚
â”‚  â€¢ Confidence score for each assignment                                 â”‚
â”‚  â€¢ List of unassigned spin systems                                      â”‚
â””â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”˜
```

---

## Why This Approach Works

### Traditional approach (step-by-step):
1. Pick peaks
2. Group into spin systems
3. Type spin systems
4. Make sequential connections
5. Map to sequence

**Problem:** Errors at each step propagate forward. A wrong spin system grouping ruins everything downstream.

### NMrASTER approach (unified):
All decisions happen simultaneously in the factor graph. Information flows in all directions:

- If a spin system doesn't fit well at position X, it affects the typing
- If the typing suggests Glycine, it affects which peaks should be grouped
- If sequential connections are weak, it affects position confidence
- Everything is interconnected and self-correcting

**Result:** More robust assignments, proper uncertainty quantification, and no hard decisions until the very end.

---

## Key Concepts Recap

| Concept | Simple Explanation |
|---------|-------------------|
| **Spin System** | All the chemical shifts belonging to one residue |
| **Intra peak** | Chemical shift from the same residue (i) |
| **Inter peak** | Chemical shift from the previous residue (i-1) |
| **KDE** | Probability distribution learned from BMRB data |
| **Factor Graph** | Web connecting all variables and constraints |
| **Belief Propagation** | Message-passing algorithm to solve the factor graph |
| **Tolerance Annealing** | Start loose, gradually tighten matching criteria |
| **Hungarian Algorithm** | Finds optimal one-to-one assignment |

---

## Example: Walking Through One Assignment

Let's trace how Spin System #23 gets assigned:

**Initial state:**
- Observed shifts: H=8.45, N=120.3, CA=55.2, CB=38.7
- Could be any of the 76 positions

**After Step 3 (typing):**
- KDEs say: probably Phe (45%), Tyr (30%), or Trp (15%)
- Sequence has: 2 Phe (positions 4, 45), 1 Tyr (position 59), 0 Trp
- Narrows down to positions 4, 45, or 59

**After Step 4 (sequential):**
- Inter peaks (CA=62.1, CB=32.4) match Spin System #12's intra peaks
- Spin System #12 looks like Val
- In sequence: Val at positions 5, 17, 26, 70
- Position 5 follows position 4 (Phe) âœ“
- This supports SS#23 being at position 4

**After BP (Steps 6-8):**
- Messages from chemical shift factor: "Looks like Phe"
- Messages from sequential factor: "Neighbor is Val, consistent with position 4"
- Messages from count factor: "One Phe still available at position 4"
- Converged belief: P(position 4) = 0.89, P(position 45) = 0.08, P(position 59) = 0.02

**Final assignment:**
- Spin System #23 â†’ Position 4 (Phe) with confidence 89%
- All its chemical shifts get labeled as F4-H, F4-N, F4-CA, F4-CB

Done!
