   # Protein-Sol Solubility Analysis — 6E6I Enzyme Design Validation
                                                         
**Date:** 2026-07-17
**Tool:** Protein-Sol (local package, v2017; Hebditch et al., *Bioinformatics* 2017)
**Sequences tested:** 32 (16 T100, 16 crossprotomer)

---

## 1. What Is Protein-Sol?

Protein-Sol is a sequence-based solubility prediction tool developed at the University of Manchester (Hebditch et al. 2017, doi: 10.1093/bioinformatics/btx345). It predicts the likelihood that a protein will be soluble when expressed in *Escherichia coli*, using a linear regression model trained on 67,000 experimentally measured solubility outcomes from the Niwa et al. (2009) cell-free expression dataset.

The model calculates 35 physicochemical features from the amino-acid sequence — including amino-acid compositions, charge properties, hydropathy, FoldIndex, and disorder propensity — and combines 10 of them (those with non-zero regression weights) into a final solubility score.

### Key output fields

| Field | Range | Meaning |
|---|---|---|
| `percent_sol` | 0 – 100 | Raw percentage solubility prediction |
| `scaled_sol` | 0 – 1 | Solubility scaled to training-set range; **≥ 0.45 = predicted soluble** |
| `pI` | — | Isoelectric point at pH 7 |
| `mem_z` | z-score | Kyte-Doolittle hydropathy deviation from training set mean |
| `chr_z` | z-score | Absolute charge at pH 7 deviation from training set mean |
| `fld_z` | z-score | FoldIndex deviation from training set mean |

The threshold of 0.45 corresponds to the mean `scaled_sol` of the training set — sequences below it are predicted less soluble than an average *E. coli* protein.

### The 10 model features and their weights

| Feature | Weight | Description |
|---|---|---|
| `fld` (FoldIndex) | **0.150** | Fold propensity (Uversky scale) — highest model weight |
| `len` | 0.166 | Sequence length |
| `mem` (Kyte-Doolittle) | 0.120 | Overall hydropathy |
| `KmR` (K−R) | 0.119 | Lysine-minus-Arginine balance |
| `PpN` (K+R+D+E) | 0.101 | Total charged residues |
| `KpR` (K+R) | 0.095 | Total positive charge |
| `chr` (abs-charge) | 0.077 | Net absolute charge at pH 7 |
| `V` content | 0.057 | Valine fraction |
| `L` content | 0.061 | Leucine fraction |
| `H` content | 0.053 | Histidine fraction |

`fld`, `mem`, and `chr` together account for ~35% of the prediction and are the most interpretable biological signals.

---

## 2. Why Is This Step Important?

De novo protein design methods such as RFdiffusion2 and LigandMPNN optimise for structural geometry and active-site placement, but have no explicit solubility objective. A designed sequence may fold correctly in silico yet be insoluble or aggregation-prone when expressed in a cell — making it experimentally intractable.

Solubility prediction serves as a **pre-experimental filter** that ranks candidates by their likelihood of behaving as soluble, purifiable enzymes. Poor solubility can arise from:

- **Hydrophobic surface patches** — residues that should be buried but become solvent-exposed in the designed fold.
- **Insufficient surface charge** — low absolute charge reduces electrostatic repulsion between protein molecules, promoting aggregation.
- **Over-compact folding** — sequences with very high FoldIndex tend to bury hydrophobic cores tightly, which can expose aggregation-prone regions during folding.

Running solubility prediction before synthesis or expression experiments avoids investing time and cost in sequences that are unlikely to yield soluble protein.

---

## 3. How It Was Done

### Software

The Protein-Sol standalone package (download from protein-sol.manchester.ac.uk/software) was run locally on the Queen's CAC HPC cluster. The web server at protein-sol.manchester.ac.uk currently accepts only single sequences; the local package supports batch FASTA input.

### Command

```bash
cd /global/home/hpc4763/RFdiffusion2/protein-sol-sequence-prediction-software
cp ../pipeline_outputs/all32_proteinsol.fasta all32_designs_input.fasta
bash multiple_prediction_wrapper_export.sh all32_designs_input.fasta
```

The wrapper runs a pipeline of five Perl scripts:

1. `fasta_seq_reformat_export.pl` — standardises FASTA format
2. `seq_compositions_perc_pipeline_export.pl` — computes amino-acid compositions
3. `server_prediction_seq_export.pl` — applies regression model, writes `seq_prediction.txt`
4. `seq_props_ALL_export.pl` — computes all 35 feature z-scores
5. `profiles_gather_export.pl` — adds per-residue sliding-window profiles

### Input

A clean FASTA file (`all32_proteinsol.fasta`) with 32 sequences, one per design (Chain A only; lengths 242–250 residues depending on scaffold). Headers contain only the sequence ID (extra Chai-1 metadata stripped to avoid parser issues).

### Output parsing

`SEQUENCE PREDICTIONS` lines were extracted from `seq_prediction.txt` for `scaled_sol` and `pI`. The three highest-weight continuous features (`mem_z`, `chr_z`, `fld_z`) were extracted from the `SEQUENCE DEVIATIONS` lines, which report z-scores relative to the training-set mean for all 35 features.

---

## 4. Results

### Summary table (sorted by scaled_sol, descending)

| Rank | seq_id | Run | scaled_sol | percent_sol | pI | mem_z | chr_z | fld_z | Pass? |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 6E6I_cp_d1_s5 | crossprotomer | **0.717** | 82.64 | 5.00 | 1.88 | 0.704 | 1.388 | ✓ |
| 2 | 6E6I_T100_d1_s1 | t100 | 0.702 | 81.06 | 4.81 | 2.12 | 0.704 | 1.613 | ✓ |
| 3 | 6E6I_T100_d1_s2 | t100 | 0.702 | 81.06 | 4.60 | 1.68 | 1.741 | 0.875 | ✓ |
| 4 | 6E6I_T100_d1_s3 | t100 | 0.702 | 81.06 | 4.84 | 1.36 | 1.000 | 0.863 | ✓ |
| 5 | 6E6I_cp_d1_s4 | crossprotomer | 0.697 | 80.47 | 5.27 | 1.32 | 0.407 | 1.013 | ✓ |
| 6 | 6E6I_T100_d1_s5 | t100 | 0.690 | 79.77 | 4.97 | 1.88 | 0.704 | 1.413 | ✓ |
| 7 | 6E6I_cp_d0_s6 | crossprotomer | 0.683 | 79.01 | 5.27 | 0.52 | 0.444 | 0.313 | ✓ |
| 8 | 6E6I_cp_d0_s4 | crossprotomer | 0.677 | 78.30 | 4.98 | 0.00 | 1.074 | −0.375 | ✓ |
| 9 | 6E6I_cp_d1_s2 | crossprotomer | 0.675 | 78.12 | 5.33 | 0.76 | 0.556 | 0.463 | ✓ |
| 10 | 6E6I_cp_d1_s3 | crossprotomer | 0.674 | 78.01 | 5.38 | 1.40 | 0.111 | 1.188 | ✓ |
| 11 | 6E6I_cp_d0_s5 | crossprotomer | 0.665 | 77.02 | 5.30 | 0.12 | 0.593 | −0.100 | ✓ |
| 12 | 6E6I_cp_d1_s0 | crossprotomer | 0.665 | 77.10 | 6.55 | 0.84 | −0.778 | 1.000 | ✓ |
| 13 | 6E6I_cp_d0_s3 | crossprotomer | 0.653 | 75.80 | 5.23 | 0.72 | 0.741 | 0.375 | ✓ |
| 14 | 6E6I_T100_d1_s0 | t100 | 0.649 | 75.37 | 5.40 | 1.40 | 0.704 | 0.988 | ✓ |
| 15 | 6E6I_T100_d1_s4 | t100 | 0.647 | 75.08 | 5.14 | 1.44 | 0.556 | 1.063 | ✓ |
| 16 | 6E6I_cp_d0_s1 | crossprotomer | 0.639 | 74.24 | 5.42 | 0.20 | 0.444 | 0.000 | ✓ |
| 17 | 6E6I_T100_d0_s2 | t100 | 0.629 | 73.14 | 5.71 | 2.60 | −0.148 | 2.300 | ✓ |
| 18 | 6E6I_cp_d0_s0 | crossprotomer | 0.621 | 72.30 | 5.68 | 0.00 | 0.296 | −0.087 | ✓ |
| 19 | 6E6I_cp_d1_s7 | crossprotomer | 0.613 | 71.41 | 5.41 | 2.52 | 0.111 | 2.138 | ✓ |
| 20 | 6E6I_T100_d0_s4 | t100 | 0.609 | 71.02 | 5.82 | 2.36 | 0.000 | 2.062 | ✓ |
| 21 | 6E6I_cp_d0_s2 | crossprotomer | 0.603 | 70.34 | 5.35 | 1.04 | 0.444 | 0.750 | ✓ |
| 22 | 6E6I_cp_d0_s7 | crossprotomer | 0.603 | 70.34 | 5.37 | 1.08 | 0.444 | 0.775 | ✓ |
| 23 | 6E6I_cp_d1_s6 | crossprotomer | 0.587 | 68.66 | 6.37 | 2.08 | −0.630 | 2.013 | ✓ |
| 24 | 6E6I_cp_d1_s1 | crossprotomer | 0.578 | 67.70 | 5.86 | 1.72 | −0.185 | 1.550 | ✓ |
| 25 | 6E6I_T100_d0_s0 | t100 | 0.561 | 65.85 | 6.77 | 1.68 | −0.778 | 1.713 | ✓ |
| 26 | 6E6I_T100_d0_s7 | t100 | 0.554 | 65.02 | 5.88 | 3.28 | −0.296 | 2.975 | ✓ |
| 27 | 6E6I_T100_d1_s7 | t100 | 0.534 | 62.88 | 5.68 | 2.08 | −0.037 | 1.800 | ✓ |
| 28 | 6E6I_T100_d0_s1 | t100 | 0.506 | 59.84 | 5.62 | 3.08 | 0.000 | 2.675 | ✓ |
| 29 | 6E6I_T100_d1_s6 | t100 | 0.501 | 59.38 | 5.85 | 1.88 | −0.185 | 1.700 | ✓ |
| 30 | 6E6I_T100_d0_s6 | t100 | 0.489 | 58.08 | 6.47 | 2.60 | −0.630 | 2.488 | ✓ |
| 31 | 6E6I_T100_d0_s5 | t100 | 0.474 | 56.37 | 6.38 | 2.80 | −0.630 | 2.663 | ⚠ borderline |
| 32 | 6E6I_T100_d0_s3 | t100 | **0.458** | 54.71 | 7.20 | 3.04 | −0.926 | 2.938 | ⚠ borderline |

> z-scores: positive = above training-set mean; negative = below training-set mean.
> mem_z: higher = more hydrophobic. chr_z: lower = less charged. fld_z: higher = stronger folding tendency.

### Group statistics

| Group | n | Mean scaled_sol | Range |
|---|---|---|---|
| T100 | 16 | 0.588 | 0.458 – 0.702 |
| Crossprotomer | 16 | 0.647 | 0.578 – 0.717 |
| All designs | 32 | 0.618 | 0.458 – 0.717 |

**Pass rate (scaled_sol ≥ 0.45): 32/32 (100%)**

---

## 5. Interpretation

### All designs pass the threshold

Every design scores above 0.45, meaning all 32 are predicted more soluble than the least soluble proteins in the Niwa et al. training set. This is an encouraging baseline result — no design was flagged for outright predicted insolubility.

### Crossprotomer designs are systematically more soluble

The crossprotomer group has a mean `scaled_sol` of 0.647 compared to 0.588 for T100 (Δ = 0.059). This is likely because the crossprotomer scaffold was sampled from a different region of sequence space by RFdiffusion2, and LigandMPNN made different sequence choices around the larger crossprotomer active site. The crossprotomer designs also have lower `mem_z` values on average, indicating less hydrophobic character.

### Two borderline designs: T100_d0_s3 and T100_d0_s5

These two designs sit at the bottom of the solubility ranking (ranks 32 and 31) and share a distinctive fingerprint across all three key features:

**T100_d0_s3** (sol rank 32, scaled_sol = 0.458):
- `mem_z` = 3.04 — **highest hydropathy z-score** in the entire set; 3 standard deviations above the training mean
- `chr_z` = −0.926 — **most negative charge z-score** in the set; significantly less charged than average
- `fld_z` = 2.94 — very high folding propensity

This combination — highly hydrophobic, poorly charged, strong folder — is the canonical profile of an aggregation-prone sequence. Notably, T100_d0_s3 is the **AD4Zn rank #1 hit** (−8.743 kcal/mol) but has weak standard Vina performance (rank #22, −6.3 kcal/mol). The AD4Zn rank may be inflated by favourable metal coordination geometry that does not translate into overall binding affinity; the solubility concern should temper confidence in this design.

**T100_d0_s5** (sol rank 31, scaled_sol = 0.474):
- `mem_z` = 2.80 — second highest in the set
- `chr_z` = −0.630 — below average charge
- `fld_z` = 2.66 — elevated folding propensity
- **Additionally flagged by TMHMM** (PredHel = 1; segment 217–239 predicted as transmembrane helix)

This is the **standard Vina rank #1** design (−8.6 kcal/mol) and AD4Zn rank #3. The co-occurrence of three independent warning signals — TMHMM flag, borderline solubility, high mem_z — is significant. While none individually disqualifies the design, the combination warrants caution.

### High mem_z is concentrated in T100_d0 designs

The four highest `mem_z` values (3.28, 3.08, 3.04, 2.80) all belong to T100_d0 designs (s7, s1, s3, s5). This is not random: the d0 backbone from RFdiffusion2 produced a fold that LigandMPNN populated with more hydrophobic residues, possibly to satisfy buried active-site packing requirements. The d1 backbone appears to have found more charge-balanced solutions.

### FoldIndex (fld_z) and solubility

`fld_z` carries the highest model weight (0.150). Designs with very high fld_z (>2.5: T100_d0_s7=2.975, T100_d0_s3=2.938, T100_d0_s5=2.663, T100_d0_s1=2.675) all fall in the lower half of the solubility ranking. FoldIndex measures the thermodynamic tendency to fold; a very high value can indicate a compact hydrophobic core that buries aggregation-prone patches during expression, but which can also become exposed during unfolding or co-translational folding intermediates.

### Best candidates by solubility

The five designs with the highest `scaled_sol` and clean feature z-scores (no negative `chr_z`, moderate `mem_z`) are:

| seq_id | scaled_sol | mem_z | chr_z | fld_z |
|---|---|---|---|---|
| cp_d1_s5 | 0.717 | 1.88 | +0.704 | 1.388 |
| T100_d1_s1 | 0.702 | 2.12 | +0.704 | 1.613 |
| T100_d1_s2 | 0.702 | 1.68 | +1.741 | 0.875 |
| T100_d1_s3 | 0.702 | 1.36 | +1.000 | 0.863 |
| cp_d1_s4 | 0.697 | 1.32 | +0.407 | 1.013 |

All five have positive `chr_z` (more charged than average at pH 7), moderate hydropathy, and low `fld_z` — the signature of a well-behaved, surface-charged soluble protein.

---

## 6. Notes

- Protein-Sol is calibrated on *E. coli* cell-free expression data. Predictions may not transfer directly to other expression hosts (yeast, mammalian cells) or to proteins expressed in the presence of chaperones.
- The model does not use structural information. A hydrophobic stretch that is fully buried in the folded structure would be incorrectly penalised; solubility predictions for designs with known structures should ideally be complemented with structure-based tools (e.g. CamSol-methode using the Chai-1 predicted PDB).
- `scaled_sol` values between 0.45 and 0.50 (T100_d0_s5, T100_d0_s3, T100_d0_s6) should be treated as marginal passes, not clean passes.
