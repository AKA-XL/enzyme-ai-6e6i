# SAP (Spatial Aggregation Propensity) Analysis — 6E6I Enzyme Design Validation

**Date:** 2026-07-17
**Tool:** SAP score — implemented locally in Python using freesasa 2.2.1
**Reference:** Chennamsetty et al. (2010) *Mol. Pharm.* 7(4):1484–1490
**Structures used:** Chai-1 predicted PDBs for all 32 designs (Chain A protein only)

---

## 1. What Is SAP?

SAP (Spatial Aggregation Propensity) is a **structure-based** metric that identifies surface-exposed hydrophobic patches on a folded protein. Unlike sequence-only tools (e.g. Protein-Sol), SAP uses the three-dimensional coordinates of the predicted structure to determine which residues are actually solvent-exposed and which are buried — a critical distinction for aggregation risk.

The metric was developed by the Trout group at MIT (Chennamsetty et al. 2010) in the context of antibody and biotherapeutic developability assessment. It has since been widely adopted in protein engineering pipelines as a fast, interpretable predictor of aggregation propensity.

### Algorithm

For each residue **i** in the protein, the SAP score is defined as:

```
SAP(i)  =  sum of  [ H(j) × rSASA(j) ]
           for all j where  distance( Cβ(i), Cβ(j) ) ≤ 8 Å
```

**What this is calculating:**
The formula asks: *"How much exposed hydrophobicity is within 8 Å of residue i?"*

It works in three steps:

1. **Draw an 8 Å sphere** centred on the Cβ atom of residue *i* (the first side-chain carbon; Cα is used for Glycine, which has no Cβ). Every residue *j* whose Cβ falls inside this sphere is included in the sum.

2. **For each neighbour j**, multiply two quantities together:
   - `H(j)` — how hydrophobic residue *j* is (scale 0–1; Phe = 1.0, Arg = 0.0)
   - `rSASA(j)` — how exposed residue *j* is to solvent (0 = completely buried, 1 = fully exposed)
   The product `H(j) × rSASA(j)` is zero if *j* is either polar or buried, and highest when *j* is both hydrophobic **and** surface-exposed.

3. **Sum all contributions.** A high `SAP(i)` means residue *i* sits in a neighbourhood crowded with surface-exposed hydrophobic residues — this is the 3D signature of an aggregation-prone patch.

**Key insight:** SAP captures *local context*, not just individual residues. A single exposed Leu contributes modestly; five exposed Leu/Ile/Val residues clustered together produce a large SAP score for all of them, flagging the whole patch.

**Terms:**
- `H(j)` — Black & Mould (1991) hydrophobicity, normalised to Phe = 1.0
- `rSASA(j)` — relative solvent-accessible surface area, computed by freesasa (Shrake–Rupley algorithm, probe radius 1.4 Å)
- Distance threshold — 8 Å between Cβ atoms, as specified in Chennamsetty et al. 2010

### Black & Mould (1991) hydrophobicity scale

| Residue | H | Residue | H | Residue | H | Residue | H |
|---|---|---|---|---|---|---|---|
| PHE | 1.000 | ILE | 0.943 | LEU | 0.943 | TYR | 0.880 |
| TRP | 0.878 | VAL | 0.825 | MET | 0.738 | CYS | 0.680 |
| ALA | 0.616 | PRO | 0.711 | GLY | 0.501 | THR | 0.450 |
| SER | 0.359 | LYS | 0.283 | GLN | 0.251 | ASN | 0.236 |
| HIS | 0.165 | GLU | 0.043 | ASP | 0.028 | ARG | 0.000 |

### Reported metrics

| Metric | Definition |
|---|---|
| `mean_sap` | Mean SAP over all residues in Chain A |
| `surface_mean_sap` | Mean SAP over surface-exposed residues only (rSASA ≥ 0.20) |
| `max_window_sap` | Highest mean SAP in any 5-residue sliding window (identifies local hotspot patches) |
| `max_window_res` | Residue number at the start of the highest-scoring window |
| `n_hotspot` | Count of residues with SAP ≥ 5.0 **and** rSASA ≥ 0.20 |

`surface_mean_sap` is the primary ranking metric — it reflects the average hydrophobic character of the protein surface and is the most relevant predictor of aggregation tendency.

---

## 2. Why Is This Step Important?

Protein-Sol (the preceding analysis) predicted solubility from sequence alone. SAP adds a complementary, structure-dependent view: a hydrophobic residue that is **fully buried** in the folded protein does not contribute to aggregation, while the same residue on the **surface** is a direct aggregation risk. The two methods address different failure modes:

| Failure mode | Detected by |
|---|---|
| Overall hydrophobic sequence composition | Protein-Sol (mem_z) |
| Insufficient surface charge | Protein-Sol (chr_z) |
| Localised surface-exposed hydrophobic patch | SAP (surface_mean_sap, max_window_sap) |

A design might pass Protein-Sol (moderate global hydrophobicity) yet still present a large hydrophobic patch on its surface that drives aggregation in solution. SAP catches this scenario. Conversely, a sequence with globally elevated hydrophobicity (high Protein-Sol mem_z) may pack all hydrophobic residues into the core, yielding a clean SAP profile.

Together, Protein-Sol and SAP provide orthogonal coverage of solubility risk.

---

## 3. How It Was Done

### Software

SAP was implemented locally in Python ([compute_sap.py](../compute_sap.py)) using:
- **freesasa 2.2.1** (installed via pip on Queen's CAC HPC) for Shrake–Rupley SASA calculation
- **NumPy 1.26.4** for vectorised pairwise distance and windowed statistics
- **esm** conda environment

### Inputs

Chai-1 predicted PDB files for all 32 designs, taken from:
- `pipeline_outputs/chai1_predictions_t100/` (16 structures)
- `pipeline_outputs/chai1_predictions_crossprotomer/` (16 structures)

Only Chain A (protein) was analysed. Chain B (HVS/LIG ligand) was excluded.

### Parameters

| Parameter | Value | Rationale |
|---|---|---|
| Sphere radius | 8 Å | As per Chennamsetty et al. 2010 |
| Surface rSASA threshold | ≥ 0.20 | Residues with < 20% exposure treated as buried |
| Hotspot threshold | SAP ≥ 5.0 | Commonly used developability cut-off |
| Sliding window | 5 residues | Local patch detection |

### Command

```bash
cd /global/home/hpc4763/RFdiffusion2
conda run -p /global/home/hpc4763/anaconda3/envs/esm python compute_sap.py
```

---

## 4. Results

### Summary table (sorted by surface_mean_sap, ascending = better)

| Rank | seq_id | Run | mean_sap | surf_sap | maxW_sap | maxW_res | n_hotspot |
|---|---|---|---|---|---|---|---|
| 1  | 6E6I_cp_d0_s1 | crossprotomer | 0.785 | **0.845** | 2.161 | 238 | 0 |
| 2  | 6E6I_cp_d0_s0 | crossprotomer | 0.815 | 0.896 | 2.261 | 238 | 0 |
| 3  | 6E6I_cp_d0_s6 | crossprotomer | 0.899 | 0.959 | 2.021 | 238 | 0 |
| 4  | 6E6I_cp_d0_s5 | crossprotomer | 0.872 | 0.962 | 2.094 | 238 | 0 |
| 5  | 6E6I_cp_d0_s4 | crossprotomer | 0.854 | 0.976 | 1.940 | 238 | 0 |
| 6  | 6E6I_cp_d0_s2 | crossprotomer | 0.926 | 1.036 | 1.742 | 239 | 0 |
| 7  | 6E6I_cp_d0_s3 | crossprotomer | 0.943 | 1.045 | 2.044 | 238 | 0 |
| 8  | 6E6I_cp_d0_s7 | crossprotomer | 0.953 | 1.063 | 2.152 | 238 | 0 |
| 9  | 6E6I_cp_d1_s2 | crossprotomer | 1.036 | 1.149 | 1.959 | 118 | 0 |
| 10 | 6E6I_T100_d1_s2 | t100 | 1.042 | 1.161 | 2.033 | 6 | 0 |
| 11 | 6E6I_T100_d1_s0 | t100 | 1.046 | 1.166 | 2.192 | 138 | 0 |
| 12 | 6E6I_cp_d1_s0 | crossprotomer | 1.083 | 1.172 | 1.993 | 246 | 0 |
| 13 | 6E6I_T100_d0_s0 | t100 | 1.005 | 1.200 | 2.470 | 217 | 0 |
| 14 | 6E6I_T100_d1_s5 | t100 | 1.098 | 1.212 | 2.488 | 137 | 0 |
| 15 | 6E6I_T100_d0_s2 | t100 | 1.081 | 1.217 | 2.349 | 108 | 0 |
| 16 | 6E6I_T100_d1_s3 | t100 | 1.121 | 1.237 | 2.989 | 137 | 0 |
| 17 | 6E6I_T100_d0_s6 | t100 | 1.125 | 1.244 | 2.399 | 223 | 0 |
| 18 | 6E6I_T100_d1_s4 | t100 | 1.120 | 1.247 | 2.764 | 137 | 0 |
| 19 | 6E6I_cp_d1_s1 | crossprotomer | 1.129 | 1.248 | 2.383 | 96 | 0 |
| 20 | 6E6I_T100_d1_s6 | t100 | 1.169 | 1.283 | 2.980 | 137 | 0 |
| 21 | 6E6I_cp_d1_s4 | crossprotomer | 1.137 | 1.293 | 2.484 | 61 | 0 |
| 22 | 6E6I_T100_d0_s4 | t100 | 1.142 | 1.305 | 2.399 | 220 | 0 |
| 23 | 6E6I_T100_d1_s7 | t100 | 1.160 | 1.315 | 2.478 | 7 | 0 |
| 24 | 6E6I_cp_d1_s6 | crossprotomer | 1.197 | 1.318 | 2.502 | 58 | 0 |
| 25 | 6E6I_cp_d1_s3 | crossprotomer | 1.180 | 1.320 | 2.581 | 244 | 0 |
| 26 | 6E6I_T100_d1_s1 | t100 | 1.201 | 1.322 | 1.954 | 7 | 0 |
| 27 | 6E6I_cp_d1_s7 | crossprotomer | 1.201 | 1.348 | 2.526 | 176 | 0 |
| 28 | 6E6I_cp_d1_s5 | crossprotomer | 1.196 | 1.349 | 2.565 | 171 | 0 |
| 29 | 6E6I_T100_d0_s5 | t100 | 1.194 | 1.353 | 2.736 | 221 | 0 |
| 30 | 6E6I_T100_d0_s7 | t100 | 1.237 | 1.397 | 2.649 | 210 | 0 |
| 31 | 6E6I_T100_d0_s3 | t100 | 1.213 | 1.398 | 2.366 | 219 | 0 |
| 32 | 6E6I_T100_d0_s1 | t100 | 1.313 | **1.428** | 2.613 | 214 | 0 |

### Group statistics

| Group | n | Mean surf_SAP | Range |
|---|---|---|---|
| cp_d0 | 8 | **0.973** | 0.845 – 1.063 |
| T100_d1 | 8 | 1.243 | 1.161 – 1.322 |
| cp_d1 | 8 | 1.275 | 1.149 – 1.349 |
| T100_d0 | 8 | 1.318 | 1.200 – 1.428 |
| **CP overall** | 16 | **1.124** | 0.845 – 1.349 |
| **T100 overall** | 16 | **1.280** | 1.161 – 1.428 |
| All 32 | 32 | 1.202 | 0.845 – 1.428 |

---

## 5. Interpretation

### No absolute hotspots detected

Every design scores **n_hotspot = 0**: no individual residue simultaneously exceeds SAP ≥ 5.0 and rSASA ≥ 0.20. This is a genuinely positive result — none of the 32 designs present a discrete, dominant aggregation patch comparable to those seen in problem biotherapeutics.

However, `surface_mean_sap` differences are still meaningful for **relative ranking** and for identifying designs with cumulatively elevated surface hydrophobicity.

### cp_d0 designs are the cleanest by a large margin

The eight cp_d0 designs occupy all of ranks 1–8 and have a group mean surface_SAP of **0.973** — 31% lower than the T100_d0 group (1.318). This is the most striking finding from the SAP analysis and is orthogonal to Protein-Sol (which showed cp designs overall better than T100, but did not resolve this d0/d1 split as clearly).

The cp_d0 backbone produces a fold geometry in which hydrophobic residues are consistently more buried than in any other scaffold. This is likely a scaffold-level property of the cp_d0 RFdiffusion2 backbone rather than a sequence-level effect from LigandMPNN.

### cp_d1 vs T100_d1: reversed relative to Protein-Sol

Protein-Sol ranked cp_d1 designs better than T100_d1 on average. SAP shows the opposite (cp_d1 mean 1.275 vs T100_d1 mean 1.243). This highlights the value of a structure-based analysis: the cp_d1 sequences have good global composition (low hydrophobicity by sequence) but their Chai-1 predicted folds expose slightly more hydrophobic surface than the T100_d1 folds. Neither group has a concerning absolute SAP level.

### Recurrent hotspot residue positions reveal scaffold-level patterns

The `max_window_res` column reveals which region drives the peak SAP in each scaffold:

| Scaffold | Recurrent max_window_res | Implication |
|---|---|---|
| T100_d0 | **217–223** | C-terminal hydrophobic stretch — same region flagged by TMHMM (217–239) and by Protein-Sol high mem_z |
| T100_d1 | **137–138** | Mid-sequence loop — consistent across 5/8 T100_d1 designs; likely a shared structural feature of the d1 backbone |
| cp_d0 | **238–239** | C-terminal tail region; low absolute SAP (< 2.1) so not a meaningful concern |
| cp_d1 | Varied | No single recurrent hotspot; each sequence places its peak at a different position |

The T100_d0 pattern is the most notable: the highest SAP window consistently falls at residues 217–223, directly overlapping the segment flagged by TMHMM as a potential transmembrane helix (217–239) and the region driving T100_d0 high `mem_z` in Protein-Sol. This is now the **third independent structural/sequence signal** pointing to the same C-terminal region of T100_d0 designs.

### T100_d0_s5 — converging evidence

T100_d0_s5 is SAP rank 29 (surface_SAP = 1.353), with its max-window at residue 221 (within the flagged 217–239 segment). Combined with:
- TMHMM flag (PredHel = 1, topology o217–239i)
- Protein-Sol rank 31 (scaled_sol = 0.474; high mem_z = 2.80, negative chr_z = −0.630)
- SAP rank 29 (surface_mean_sap = 1.353, max window at res 221)

This design now carries **three converging signals** from three independent methods, all implicating the same C-terminal region. Despite being the #1 standard Vina hit (−8.6 kcal/mol) and AD4Zn rank #3, it should be deprioritised relative to the cleaner cp_d0 candidates unless the C-terminal region can be confirmed as buried in the actual fold.

### Best candidates by SAP (within the docking shortlist)

| Candidate | SAP rank | surf_SAP | maxW_SAP | Docking status |
|---|---|---|---|---|
| cp_d0_s3 | **7** | 1.045 | 2.044 | Std Vina #6, AD4Zn #5 |
| cp_d1_s2 | 9 | 1.149 | 1.959 | Std Vina #9, AD4Zn #28 |
| cp_d1_s6 | 24 | 1.318 | 2.502 | Std Vina #3, AD4Zn #2 |
| cp_d1_s3 | 25 | 1.320 | 2.581 | Std Vina #5, AD4Zn #4 |
| cp_d1_s5 | 28 | 1.349 | 2.565 | Std Vina #7, AD4Zn #6 |
| T100_d0_s5 | 29 | 1.353 | 2.736 | Std Vina #1, AD4Zn #3 ⚠ |

**cp_d0_s3 is the standout balanced candidate**: top-7 SAP, top-6/5 in both docking metrics, clean TMHMM, and acceptable Protein-Sol (0.653). No other candidate in the shortlist achieves this combination.

---

## 6. Notes

- SAP scores depend on the quality of the predicted structure. Chai-1 predictions have overall pLDDT > 70 for most designs, but loop regions with lower confidence may have inaccurate solvent exposure estimates.
- The Shrake–Rupley algorithm uses a probe radius of 1.4 Å (default in freesasa), matching the water molecule radius used in the original SAP benchmarks.
- The Black & Mould hydrophobicity scale assigns non-zero values to Gly (0.501) and Pro (0.711), which are sometimes set to zero in other implementations. This is intentional and matches the original publication.
- No absolute SAP threshold for "pass/fail" is universally established for enzyme design; the values here are most useful for **relative ranking** within this set of designs.
