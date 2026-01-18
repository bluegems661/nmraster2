# NMR Exchange Format (NEF) Specification Reference

> **Version**: 1.1 (November 2020)
> **Purpose**: Standard format for NMR data exchange between programs

---

## Quick Reference: Core Concepts

### Identifiers Structure

| Entity | Components | Example |
|--------|------------|---------|
| Residue | `chain_code` + `sequence_code` + `residue_name` | `A`, `127`, `ALA` |
| Atom | Residue ID + `atom_name` | `A`, `127`, `ALA`, `HA` |

### Required Saveframes

Every valid NEF file **must** contain:
1. `nef_nmr_meta_data`
2. `nef_molecular_system`
3. At least one `nef_chemical_shift_list` (with data for deposition)

---

## Naming Conventions

### Case Sensitivity Rules

- **ALL identifiers are case-sensitive**
- Standard residue names: **ALL-UPPER-CASE** (e.g., `ALA`, `CYS`)
- Standard atom names: **ALL-UPPER-CASE** (e.g., `HA`, `CA`)
- Chain codes: **Upper case strongly recommended** (lower case allowed if matching mmCIF)

### Non-Stereospecific Assignment

Use `x`/`y` suffixes (lowercase) for prochiral atoms not stereospecifically assigned:

```
HBx, HBy  → One of HB2/HB3 (unknown which)
HGx%, HGy% → One of HG1%/HG2% for Val methyls
HDx, CDx, CEx, HEx → One branch of Tyr aromatic ring
```

**Key rule**: `x`/`y` names map consistently within a file but mapping to stereospecific names can vary between structure models.

### Wildcard Expressions

| Wildcard | Meaning | Regex Equivalent | Usage |
|----------|---------|------------------|-------|
| `%` | Any sequence of digits | `[0-9]+` | NMR-equivalent atoms (e.g., `HB%`, `HD1%`) |
| `*` | Any whitespace-free string | `\S*` | Broader selections (e.g., `H*` for all protons) |

**Precedence**: Always use `%` when applicable; use `*` only when necessary.

**Common patterns**:
- `HB%` → All beta protons (HB1, HB2, HB3)
- `HD1%` → Ile delta protons (HD11, HD12, HD13)
- `H*` → All hydrogen atoms
- `H5'*` → DNA/RNA H5' and H5'' (where digits don't distinguish)

### Pseudoatoms

IUPAC pseudoatoms (e.g., `ALA MB`, `SER QB`) are **NOT** wildcard expansions. They represent geometric centroids with zero van der Waals radius. A restraint to `HB%` uses r⁻⁶ averaging; a restraint to `MB` does not.

---

## Complete Amino Acid Atom Reference

### Backbone Atoms (All Residues)

| Atom | Description |
|------|-------------|
| `N` | Amide nitrogen |
| `H` | Amide hydrogen (HN in some conventions) |
| `CA` | Alpha carbon |
| `HA` | Alpha hydrogen (HA2, HA3 for GLY) |
| `C` | Carbonyl carbon |
| `O` | Carbonyl oxygen |

### N-Terminal Atoms

| Atom | Description |
|------|-------------|
| `H1`, `H2`, `H3` | N-terminal NH₃⁺ protons |
| `H%` | Wildcard for all N-terminal protons |

### C-Terminal Atoms

| Atom | Description |
|------|-------------|
| `O` | Carbonyl oxygen |
| `OXT` | Carboxylate oxygen |

---

### GLY (Glycine)

```
Backbone: N, H, CA, C, O
HA2, HA3        - stereospecific alpha protons
HAx, HAy        - non-stereospecific alpha protons
HA%             - degenerate alpha protons
```

| Stereospecific | Non-stereospecific | Degenerate |
|----------------|-------------------|------------|
| HA2, HA3 | HAx, HAy | HA% |

---

### ALA (Alanine)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB1, HB2, HB3   - methyl protons
HB%             - equivalent methyl protons (typical)
```

| Heavy Atoms | Protons |
|-------------|---------|
| CB | HB1, HB2, HB3 (or HB%) |

---

### SER (Serine)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB2, HB3        - stereospecific beta protons
HBx, HBy        - non-stereospecific beta protons
HB%             - degenerate beta protons
OG              - hydroxyl oxygen
HG              - hydroxyl proton
```

| Heavy Atoms | Stereospecific | Non-stereospecific | Degenerate |
|-------------|----------------|-------------------|------------|
| CB, OG | HB2, HB3, HG | HBx, HBy | HB% |

---

### THR (Threonine)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB              - beta proton
OG1             - hydroxyl oxygen
HG1             - hydroxyl proton
CG2             - gamma methyl carbon
HG21, HG22, HG23 - gamma methyl protons
HG2%            - equivalent gamma methyl protons
```

| Heavy Atoms | Protons |
|-------------|---------|
| CB | HB |
| OG1 | HG1 |
| CG2 | HG21, HG22, HG23 (or HG2%) |

---

### CYS (Cysteine)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB2, HB3        - stereospecific beta protons
HBx, HBy        - non-stereospecific beta protons
HB%             - degenerate beta protons
SG              - thiol sulfur
HG              - thiol proton (reduced form)
```

| Heavy Atoms | Stereospecific | Non-stereospecific | Degenerate |
|-------------|----------------|-------------------|------------|
| CB, SG | HB2, HB3, HG | HBx, HBy | HB% |

---

### VAL (Valine)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB              - beta proton
CG1, CG2        - gamma methyl carbons (stereospecific)
CGx, CGy        - gamma methyl carbons (non-stereospecific)
HG11, HG12, HG13 - gamma1 methyl protons
HG21, HG22, HG23 - gamma2 methyl protons
HG1%, HG2%      - equivalent protons within each methyl
HGx%, HGy%      - non-stereospecific methyl groups
HG%             - all gamma protons degenerate
```

| Heavy Atoms | Stereospecific | Non-stereospecific | All Degenerate |
|-------------|----------------|-------------------|----------------|
| CB | HB | - | - |
| CG1, CG2 | HG1%, HG2% | CGx/HGx%, CGy/HGy% | HG% |

**Note**: CGx is bound to HGx%, CGy is bound to HGy% (consistent branching).

---

### LEU (Leucine)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB2, HB3        - stereospecific beta protons
HBx, HBy        - non-stereospecific beta protons
HB%             - degenerate beta protons
CG              - gamma carbon
HG              - gamma proton
CD1, CD2        - delta methyl carbons (stereospecific)
CDx, CDy        - delta methyl carbons (non-stereospecific)
HD11, HD12, HD13 - delta1 methyl protons
HD21, HD22, HD23 - delta2 methyl protons
HD1%, HD2%      - equivalent protons within each methyl
HDx%, HDy%      - non-stereospecific methyl groups
HD%             - all delta protons degenerate
```

| Position | Stereospecific | Non-stereospecific | Degenerate |
|----------|----------------|-------------------|------------|
| Beta | HB2, HB3 | HBx, HBy | HB% |
| Gamma | HG | - | - |
| Delta | CD1/HD1%, CD2/HD2% | CDx/HDx%, CDy/HDy% | HD% |

---

### ILE (Isoleucine)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB              - beta proton
CG1             - gamma1 carbon (methylene)
HG12, HG13      - stereospecific gamma1 protons
HG1x, HG1y      - non-stereospecific gamma1 protons
HG1%            - degenerate gamma1 protons
CG2             - gamma2 methyl carbon
HG21, HG22, HG23 - gamma2 methyl protons
HG2%            - equivalent gamma2 methyl protons
CD1             - delta methyl carbon
HD11, HD12, HD13 - delta methyl protons
HD1%            - equivalent delta methyl protons
```

| Position | Atoms | Stereospecific | Non-stereospecific |
|----------|-------|----------------|-------------------|
| Beta | CB | HB | - |
| Gamma1 (CH₂) | CG1 | HG12, HG13 | HG1x, HG1y, HG1% |
| Gamma2 (CH₃) | CG2 | HG2% | - |
| Delta (CH₃) | CD1 | HD1% | - |

---

### PRO (Proline)

```
Backbone: N, CA, HA, C, O (no H - imino acid)
CB              - beta carbon
HB2, HB3        - stereospecific beta protons
HBx, HBy        - non-stereospecific beta protons
HB%             - degenerate beta protons
CG              - gamma carbon
HG2, HG3        - stereospecific gamma protons
HGx, HGy        - non-stereospecific gamma protons
HG%             - degenerate gamma protons
CD              - delta carbon
HD2, HD3        - stereospecific delta protons
HDx, HDy        - non-stereospecific delta protons
HD%             - degenerate delta protons
```

| Position | Stereospecific | Non-stereospecific | Degenerate |
|----------|----------------|-------------------|------------|
| Beta | HB2, HB3 | HBx, HBy | HB% |
| Gamma | HG2, HG3 | HGx, HGy | HG% |
| Delta | HD2, HD3 | HDx, HDy | HD% |

---

### MET (Methionine)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB2, HB3        - stereospecific beta protons
HBx, HBy        - non-stereospecific beta protons
HB%             - degenerate beta protons
CG              - gamma carbon
HG2, HG3        - stereospecific gamma protons
HGx, HGy        - non-stereospecific gamma protons
HG%             - degenerate gamma protons
SD              - sulfur
CE              - epsilon methyl carbon
HE1, HE2, HE3   - epsilon methyl protons
HE%             - equivalent epsilon methyl protons
```

| Position | Stereospecific | Non-stereospecific | Degenerate |
|----------|----------------|-------------------|------------|
| Beta | HB2, HB3 | HBx, HBy | HB% |
| Gamma | HG2, HG3 | HGx, HGy | HG% |
| Epsilon | HE% | - | - |

---

### ASP (Aspartic Acid)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB2, HB3        - stereospecific beta protons
HBx, HBy        - non-stereospecific beta protons
HB%             - degenerate beta protons
CG              - gamma carboxyl carbon
OD1, OD2        - carboxyl oxygens
```

| Position | Stereospecific | Non-stereospecific | Degenerate |
|----------|----------------|-------------------|------------|
| Beta | HB2, HB3 | HBx, HBy | HB% |
| Gamma | CG, OD1, OD2 | - | - |

---

### ASN (Asparagine)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB2, HB3        - stereospecific beta protons
HBx, HBy        - non-stereospecific beta protons
HB%             - degenerate beta protons
CG              - gamma carbonyl carbon
OD1             - carbonyl oxygen
ND2             - amide nitrogen
HD21, HD22      - stereospecific amide protons
HD2x, HD2y      - non-stereospecific amide protons
HD2%            - degenerate amide protons
```

| Position | Stereospecific | Non-stereospecific | Degenerate |
|----------|----------------|-------------------|------------|
| Beta | HB2, HB3 | HBx, HBy | HB% |
| Delta amide | HD21, HD22 | HD2x, HD2y | HD2% |

---

### GLU (Glutamic Acid)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB2, HB3        - stereospecific beta protons
HBx, HBy        - non-stereospecific beta protons
HB%             - degenerate beta protons
CG              - gamma carbon
HG2, HG3        - stereospecific gamma protons
HGx, HGy        - non-stereospecific gamma protons
HG%             - degenerate gamma protons
CD              - delta carboxyl carbon
OE1, OE2        - carboxyl oxygens
```

| Position | Stereospecific | Non-stereospecific | Degenerate |
|----------|----------------|-------------------|------------|
| Beta | HB2, HB3 | HBx, HBy | HB% |
| Gamma | HG2, HG3 | HGx, HGy | HG% |

---

### GLN (Glutamine)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB2, HB3        - stereospecific beta protons
HBx, HBy        - non-stereospecific beta protons
HB%             - degenerate beta protons
CG              - gamma carbon
HG2, HG3        - stereospecific gamma protons
HGx, HGy        - non-stereospecific gamma protons
HG%             - degenerate gamma protons
CD              - delta carbonyl carbon
OE1             - carbonyl oxygen
NE2             - amide nitrogen
HE21, HE22      - stereospecific amide protons
HE2x, HE2y      - non-stereospecific amide protons
HE2%            - degenerate amide protons
```

| Position | Stereospecific | Non-stereospecific | Degenerate |
|----------|----------------|-------------------|------------|
| Beta | HB2, HB3 | HBx, HBy | HB% |
| Gamma | HG2, HG3 | HGx, HGy | HG% |
| Epsilon amide | HE21, HE22 | HE2x, HE2y | HE2% |

---

### LYS (Lysine)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB2, HB3        - stereospecific beta protons
HBx, HBy        - non-stereospecific beta protons
HB%             - degenerate beta protons
CG              - gamma carbon
HG2, HG3        - stereospecific gamma protons
HGx, HGy        - non-stereospecific gamma protons
HG%             - degenerate gamma protons
CD              - delta carbon
HD2, HD3        - stereospecific delta protons
HDx, HDy        - non-stereospecific delta protons
HD%             - degenerate delta protons
CE              - epsilon carbon
HE2, HE3        - stereospecific epsilon protons
HEx, HEy        - non-stereospecific epsilon protons
HE%             - degenerate epsilon protons
NZ              - zeta amino nitrogen
HZ1, HZ2, HZ3   - amino protons
HZ%             - equivalent amino protons
```

| Position | Stereospecific | Non-stereospecific | Degenerate |
|----------|----------------|-------------------|------------|
| Beta | HB2, HB3 | HBx, HBy | HB% |
| Gamma | HG2, HG3 | HGx, HGy | HG% |
| Delta | HD2, HD3 | HDx, HDy | HD% |
| Epsilon | HE2, HE3 | HEx, HEy | HE% |
| Zeta | HZ% | - | - |

---

### ARG (Arginine)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB2, HB3        - stereospecific beta protons
HBx, HBy        - non-stereospecific beta protons
HB%             - degenerate beta protons
CG              - gamma carbon
HG2, HG3        - stereospecific gamma protons
HGx, HGy        - non-stereospecific gamma protons
HG%             - degenerate gamma protons
CD              - delta carbon
HD2, HD3        - stereospecific delta protons
HDx, HDy        - non-stereospecific delta protons
HD%             - degenerate delta protons
NE              - epsilon nitrogen
HE              - epsilon proton
CZ              - zeta carbon (guanidinium)
NH1, NH2        - eta nitrogens
HH11, HH12      - eta1 protons
HH21, HH22      - eta2 protons
HH1%, HH2%      - equivalent protons on each NH2
```

| Position | Stereospecific | Non-stereospecific | Degenerate |
|----------|----------------|-------------------|------------|
| Beta | HB2, HB3 | HBx, HBy | HB% |
| Gamma | HG2, HG3 | HGx, HGy | HG% |
| Delta | HD2, HD3 | HDx, HDy | HD% |
| Epsilon | HE | - | - |
| Eta | HH11, HH12, HH21, HH22 | - | HH1%, HH2% |

---

### HIS (Histidine)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB2, HB3        - stereospecific beta protons
HBx, HBy        - non-stereospecific beta protons
HB%             - degenerate beta protons
CG              - gamma carbon (ring C)
ND1             - delta1 nitrogen (π nitrogen, pros)
HD1             - delta1 proton (present in HID, HIP)
CD2             - delta2 carbon
HD2             - delta2 proton
CE1             - epsilon1 carbon
HE1             - epsilon1 proton
NE2             - epsilon2 nitrogen (τ nitrogen, tele)
HE2             - epsilon2 proton (present in HIE, HIP)
```

| Position | Heavy Atoms | Protons |
|----------|-------------|---------|
| Beta | CB | HB2, HB3 / HBx, HBy / HB% |
| Ring | CG, ND1, CD2, CE1, NE2 | HD1, HD2, HE1, HE2 |

**Protonation states**: HID (ND1 protonated), HIE (NE2 protonated), HIP (both protonated)

---

### PHE (Phenylalanine)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB2, HB3        - stereospecific beta protons
HBx, HBy        - non-stereospecific beta protons
HB%             - degenerate beta protons
CG              - gamma carbon (ring ipso)
CD1, CD2        - delta carbons (ortho, symmetric)
CDx, CDy        - non-stereospecific delta carbons
HD1, HD2        - delta protons
HDx, HDy        - non-stereospecific delta protons
HD%             - degenerate delta protons
CE1, CE2        - epsilon carbons (meta, symmetric)
CEx, CEy        - non-stereospecific epsilon carbons
HE1, HE2        - epsilon protons
HEx, HEy        - non-stereospecific epsilon protons
HE%             - degenerate epsilon protons
CZ              - zeta carbon (para)
HZ              - zeta proton
```

| Position | Stereospecific | Non-stereospecific | Degenerate |
|----------|----------------|-------------------|------------|
| Beta | HB2, HB3 | HBx, HBy | HB% |
| Delta | CD1/HD1, CD2/HD2 | CDx/HDx, CDy/HDy | HD% |
| Epsilon | CE1/HE1, CE2/HE2 | CEx/HEx, CEy/HEy | HE% |
| Zeta | HZ | - | - |

**Note**: Ring symmetry means CDx-HDx-CEx-HEx and CDy-HDy-CEy-HEy form consistent branches.

---

### TYR (Tyrosine)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB2, HB3        - stereospecific beta protons
HBx, HBy        - non-stereospecific beta protons
HB%             - degenerate beta protons
CG              - gamma carbon (ring ipso)
CD1, CD2        - delta carbons (ortho, symmetric)
CDx, CDy        - non-stereospecific delta carbons
HD1, HD2        - delta protons
HDx, HDy        - non-stereospecific delta protons
HD%             - degenerate delta protons
CE1, CE2        - epsilon carbons (meta, symmetric)
CEx, CEy        - non-stereospecific epsilon carbons
HE1, HE2        - epsilon protons
HEx, HEy        - non-stereospecific epsilon protons
HE%             - degenerate epsilon protons
CZ              - zeta carbon (para, hydroxyl-bearing)
OH              - hydroxyl oxygen
HH              - hydroxyl proton
```

| Position | Stereospecific | Non-stereospecific | Degenerate |
|----------|----------------|-------------------|------------|
| Beta | HB2, HB3 | HBx, HBy | HB% |
| Delta | CD1/HD1, CD2/HD2 | CDx/HDx, CDy/HDy | HD% |
| Epsilon | CE1/HE1, CE2/HE2 | CEx/HEx, CEy/HEy | HE% |
| Hydroxyl | OH, HH | - | - |

---

### TRP (Tryptophan)

```
Backbone: N, H, CA, HA, C, O
CB              - beta carbon
HB2, HB3        - stereospecific beta protons
HBx, HBy        - non-stereospecific beta protons
HB%             - degenerate beta protons
CG              - gamma carbon (indole C3)
CD1             - delta1 carbon
HD1             - delta1 proton
CD2             - delta2 carbon (fused ring junction)
NE1             - epsilon1 nitrogen (indole NH)
HE1             - epsilon1 proton (indole NH)
CE2             - epsilon2 carbon (fused ring junction)
CE3             - epsilon3 carbon
HE3             - epsilon3 proton
CZ2             - zeta2 carbon
HZ2             - zeta2 proton
CZ3             - zeta3 carbon
HZ3             - zeta3 proton
CH2             - eta2 carbon
HH2             - eta2 proton
```

| Position | Heavy Atoms | Protons |
|----------|-------------|---------|
| Beta | CB | HB2, HB3 / HBx, HBy / HB% |
| 5-ring | CG, CD1, CD2, NE1, CE2 | HD1, HE1 |
| 6-ring | CE3, CZ2, CZ3, CH2 | HE3, HZ2, HZ3, HH2 |

**Note**: No x/y naming for TRP aromatics - ring is not symmetric.

---

## Nucleic Acid Atoms (DNA/RNA)

### DNA Nucleotides (DA, DT, DG, DC)

**Sugar (deoxyribose)**:
```
C1', C2', C3', C4', C5' - ring carbons
H1', H2', H2'', H3', H4', H5', H5'' - sugar protons
O3', O4', O5' - ring oxygens
```

**Phosphate**:
```
P, OP1, OP2 - phosphate group
```

### RNA Nucleotides (A, U, G, C)

**Sugar (ribose)**:
```
C1', C2', C3', C4', C5' - ring carbons
H1', H2', H3', H4', H5', H5'' - sugar protons
O2', O3', O4', O5' - ring oxygens (O2' = 2'-OH)
HO2' - 2'-hydroxyl proton
```

### Non-stereospecific Sugar Naming

```
H5'x, H5'y  - non-stereospecific H5'/H5''
H5'*        - degenerate H5'/H5'' (use * because not digit-differentiated)
H2'x, H2'y  - non-stereospecific H2'/H2'' (DNA only)
```

---

## xy-Mapping Examples

| Residue | xy Names | Mapping 1 | Mapping 2 | Mapping 3 | Mapping 4 |
|---------|----------|-----------|-----------|-----------|-----------|
| **SER** |  |  |  |  |  |
|  | HBx | HB2 | HB3 | - | - |
|  | HBy | HB3 | HB2 | - | - |
| **GLU** |  |  |  |  |  |
|  | HBx | HB2 | HB3 | HB2 | HB3 |
|  | HBy | HB3 | HB2 | HB3 | HB2 |
|  | HGx | HG2 | HG2 | HG3 | HG3 |
|  | HGy | HG3 | HG3 | HG2 | HG2 |
| **VAL** |  |  |  |  |  |
|  | HGx% | HG1% | HG2% | - | - |
|  | CGx | CG1 | CG2 | - | - |
|  | HGy% | HG2% | HG1% | - | - |
|  | CGy | CG2 | CG1 | - | - |
| **TYR** |  |  |  |  |  |
|  | HDx | HD1 | HD2 | - | - |
|  | CDx | CD1 | CD2 | - | - |
|  | CEx | CE1 | CE2 | - | - |
|  | HEx | HE1 | HE2 | - | - |
|  | HDy | HD2 | HD1 | - | - |
|  | CDy | CD2 | CD1 | - | - |
|  | CEy | CE2 | CE1 | - | - |
|  | HEy | HE2 | HE1 | - | - |

**Key points**:
- SER: HBx/HBy can map to either, but if both present must map to different atoms
- GLU: HB and HG are independent branchings - no correlation between mappings
- VAL: Methyl carbons and protons are correlated (HGx% bound to CGx)
- TYR: x/y designate ring branches - bond patterns preserved (HDx-CDx-CEx-HEx)

---

## Wildcard Atom Sets Example (N-terminal THR)

| Expression | Atoms Matched |
|------------|---------------|
| `H%` | H1, H2, H3 |
| `HG2%` | HG21, HG22, HG23 |
| `HG%` | HG1, HG21, HG22, HG23 |
| `H*` | H1, H2, H3, HA, HB, HG1, HG21, HG22, HG23 |
| `HG*` | HG1, HG21, HG22, HG23 |
| `HG*1` | HG1, HG21 |
| `H*1` | H1, HG1, HG21 |
| `H*2*` | H2, HG21, HG22, HG23 |

---

## Sequence Specification

### Linking Types

| Value | Meaning |
|-------|---------|
| `start` | N-terminal or 5' end of linear polymer |
| `end` | C-terminal or 3' end of linear polymer |
| `middle` | Non-terminal residue in linear polymer |
| `single` | Free molecule, not in polymer chain |
| `cyclic` | First/last residue of cyclic polymer (must appear in pairs) |
| `break` | Middle-form residue with no link to next residue |
| `dummy` | Placeholder residue (no atoms); use `TNSR` for tensor residues |

### Sequence Definition Patterns

```
Normal chain:    start → middle → middle → ... → end
Cyclic chain:    cyclic → middle → middle → ... → cyclic
Gap in sequence: middle → break → middle (no link between break and next)
Free residue:    single
```

### Covalent Links

Non-polymer bonds (e.g., disulfides) are specified in the `covalent_links` loop with explicit atom-atom bonding information.

### Cis Peptide Bonds

Use `nef_sequence.cis_peptide` column (Boolean, default `false`).

---

## Data Categories (Saveframes)

### Molecular System (`nef_molecular_system`)

**Required**: Yes

Contents:
- `_nef_sequence` loop: Chain/residue definitions
- `_nef_covalent_links` loop: Non-polymer bonds

### Chemical Shift List (`nef_chemical_shift_list`)

**Required**: At least one

Key columns:
- `atom_name`: Atom identifier
- `value`: Chemical shift value
- `value_uncertainty`: Error estimate
- `element`: Required for 2-letter elements (Ca, Cd, etc.)
- `isotope_number`: Required for non-default isotopes (²H, ¹¹¹Cd)

**Note**: Cannot specify separate shifts for different isotopes of same atom in one shiftlist.

### Distance Restraints (`nef_distance_restraint_list`)

Key columns:
- `restraint_id`: Groups related sub-restraints (persistent identifier)
- `restraint_combination_id`: For AND logic between sub-restraints
- `weight`: 0.0 means not used for restraining
- `target_value`, `target_value_uncertainty`
- `lower_limit`, `upper_limit`
- `lower_linear_limit`, `upper_linear_limit`

**Potential types**: `undefined`, `log-harmonic`, `parabolic`, `square-well-parabolic`, `square-well-parabolic-linear`, `upper-bound-parabolic`, `lower-bound-parabolic`, `upper-bound-parabolic-linear`, `lower-bound-parabolic-linear`

**Restraint origins**: `noe`, `hbond`, `mutation`, `shift_perturbation`

**Logic**:
- Same `restraint_id` = OR (ambiguous)
- Same `restraint_combination_id` = AND
- Complex: `[(a AND b) OR (c AND d) OR e]`

### Dihedral Restraints (`nef_dihedral_restraint_list`)

Similar structure to distance restraints with:
- `name` column for standard dihedral names (`PHI`, `PSI`, `OMEGA`, `CHI1`, `CHI2`, ...)
- Four atoms defining the dihedral angle

**Restraint origins**: `chemical_shift`, `jcoupling`

### RDC Restraints (`nef_rdc_restraint_list`)

Special columns:
- Tensor residue: `chain_code`, `sequence_code`, `residue_name` (use `TNSR`)
- `magnitude`, `rhombicity`: Tensor parameters
- `scale`: Scaling factor for measured → comparable values
- `distance_dependent`: Boolean for variable interatom distances

**Values**: Give unscaled measurements with proper signs (NH positive for decreasing splitting, CH positive for increasing splitting).

### Peak Lists (`nef_nmr_spectrum`)

Each spectrum contains exactly one peak list.

Spectrum metadata:
- `chemical_shift_list`: Reference to associated shiftlist
- `experiment_classification`: CCPN nomenclature (systematic)
- `experiment_type`: Common name (free-form)

Dimension properties:
- `axis_code`: `1H`, `13C`, `15N`, `J(HH)`, `DQ(CC)`, `delay`, etc.
- `axis_unit`: `hz`, `ppm`, `point`, `K`, `s`, `M`
- `folding`: `circular`, `mirror`, `none`

Transfer types:
- `onebond`: Direct bond
- `jcoupling`: J coupling (one or more bonds)
- `jmultibond`: J coupling over multiple bonds
- `relayed`: TOCSY-type multistep transfer
- `relayed-alternate`: Solid-state TOCSY with alternating sign
- `through-space`: NOESY/ROESY or H-bond J coupling

Peak data:
- Dimensions 1-15 supported
- `height` and/or `volume` for intensity
- `index` column: Line identifier (not preserved on re-export)

### Peak-Restraint Links (`nef_peak_restraint_links`)

Single table per project linking peaks to restraints (many-to-many relationship).

---

## File Format Rules

### Data Block IDs

Must start with `data_nef_`

### Saveframe Names

- `sf_category`: Starts with `nef_` or program namespace
- `sf_framecode`: Starts with category name, then `_` and unique identifier

### Missing Values

Use `.` (dot) for all missing data. Do **not** use `?`.

### String Restrictions

- All values: Printable 7-bit ASCII (codes 32-126) plus line breaks
- `sf_framecode`: No whitespace, quotes, `#`, or STAR keywords

### Numbering

- Spectrum dimensions, peaks, restraints: Start at **1** (not 0)
- `index` columns: Consecutive integers, not preserved on re-export
- Peak/restraint IDs: Preserved as persistent identifiers

---

## Program-Specific Extensions

### Namespace Prefixes

Use registered prefixes: `ccpn`, `cyana`, `amber`, `xplor`, `aria`, etc.

Structure:
- Saveframe category: `{prefix}_special_frame`
- Tags: `_{category}.{prefix}_specific_tag`
- Loop tags: `_{prefix}_special_loop.tag1`

### Raw Data Saveframe

Each program can define `_{prefix}_raw_data` for unstructured input files.

---

## Coordinate File Integration

Structures must be in **mmCIF format**:
- NEF names → `_atom_site.auth_*` tags
- RCSB names → `_atom_site.label_*` tags

This allows:
1. Renumbering/renaming during regularization
2. Different `x`/`y` mappings per model in ensemble

**Note**: Wildcards (except `x`/`y`) should not appear in coordinate files—use explicit atom names.

---

## Validation Checklist

- [ ] Data block ID starts with `data_nef_`
- [ ] Contains `nef_nmr_meta_data` saveframe
- [ ] Contains `nef_molecular_system` saveframe
- [ ] Contains at least one `nef_chemical_shift_list`
- [ ] Identifiers are case-consistent throughout file
- [ ] Residue/atom names match RCSB nomenclature (ALL-UPPER-CASE)
- [ ] `x`/`y` suffixes used consistently for non-stereospecific assignments
- [ ] Wildcards follow precedence rules (`%` before `*`)
- [ ] Missing values use `.` not `?`
- [ ] Persistent IDs (peak_id, restraint_id) are preserved
