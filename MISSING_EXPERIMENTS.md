# 6E6I pipeline — experiment coverage audit

Audited 2026-12-10 against the contents of `/global/home/hpc4763/RFdiffusion2`.
Counts come from the result tables themselves (`results_summary.csv`,
`ad4zn_summary.json`, `analysis_summary.csv`, …), not from job logs, so
"have" means the output file exists and carries a row for that design.

**Headline:** every *static* (single-structure) assay is complete for all 64
designs. Every gap is in the *molecular-dynamics* stage, where only 2 of 64
designs were ever simulated with the catalytic (NAC) protocol.

---

## 1. RFdiffusion2 designs — 32 designs

16 T100 (`T100_d0_s0…s7`, `T100_d1_s0…s7`) + 16 crossprotomer (`cp_d0_s0…s7`, `cp_d1_s0…s7`).

| Experiment | Have | Missing | Evidence |
|---|---|---|---|
| RFdiffusion2 backbone | 2/2 | — | `input_pdbs/`, `*.trb` |
| LigandMPNN sequences | 32/32 | — | `results_ligandmpnn.csv` |
| Chai-1 structure | 32/32 | — | `chai1_predictions_{t100,crossprotomer}/` |
| Active-site Cα + ligand RMSD | 32/32 | — | `results_summary.csv` |
| AutoDock Vina | 32/32 | — | `vina_docking/chai1_vina_summary.json` |
| AD4Zn (Zn-aware docking) | 32/32 | — | `vina_docking_ad4zn/ad4zn_summary.json` |
| DeepTMHMM | 32/32 | — | `tmhmm_results.csv` |
| Protein-Sol | 32/32 | — | `proteinsol_results.csv` |
| SAP (aggregation) | 32/32 | — | `sap_results.csv` |
| Composite score + ranking | 32/32 | — | `results_ranked.csv` |
| **CHARMM36m holo MD, 50 ns, 1 replicate** | **32/32** | — | `namd_md/analysis_summary.csv` |
| **CHARMM holo MD, 3 × 50 ns replicates** | **1/32** | **31** | only `T100_d0_s3` |
| **TSA (gem-diol) MD** | **1/32** | **31** | only `T100_d0_s3` |
| **GAFF2 keto NAC MD, 3 × 50 ns** | **2/32** | **30** | only `T100_d0_s3`, `cp_d1_s3` |
| **Zn-site viability survey (His-triplet feasibility)** | **3/32** | **29** | `d0_s2`, `d0_s3`, `cp_d1_s3` only; survey scripts were scratchpad-only and are gone |

### The 30 designs with no NAC number

```
T100_d0_s0  T100_d0_s1  T100_d0_s2  T100_d0_s4  T100_d0_s5  T100_d0_s6  T100_d0_s7
T100_d1_s0  T100_d1_s1  T100_d1_s2  T100_d1_s3  T100_d1_s4  T100_d1_s5  T100_d1_s6  T100_d1_s7
cp_d0_s0    cp_d0_s1    cp_d0_s2    cp_d0_s3    cp_d0_s4    cp_d0_s5    cp_d0_s6    cp_d0_s7
cp_d1_s0    cp_d1_s1    cp_d1_s2    cp_d1_s4    cp_d1_s5    cp_d1_s6    cp_d1_s7
```

### Selection bias worth flagging

The two designs that did get NAC MD were picked on **AD4Zn rank** (`T100_d0_s3`
= rank 1, `cp_d1_s3` = rank 4). On the **composite** score they sit at rank 13
and 16. The composite top three — `T100_d0_s0` (0.825), `T100_d0_s6` (0.810),
`cp_d0_s2` (0.745) — have never been simulated catalytically. So the project's
only two catalytic measurements are of mid-ranked designs, and the best designs
by the project's own ranking are untested. Both measured designs also turned out
to have a geometrically strained Zn site, which is exactly the confound a
higher-ranked design might not share.

---

## 2. RFdiffusion3 designs — 32 designs

16 T100 (`rfd3_T100_m0_s0…s7`, `rfd3_T100_m1_s0…s7`) + 16 cp (`rfd3_cp_m0/m1_s0…s7`).

| Experiment | Have | Missing |
|---|---|---|
| LigandMPNN, Chai-1, RMSD, Vina, AD4Zn, SAP, Protein-Sol, DeepTMHMM, composite | 32/32 | — |
| **CHARMM holo MD (any length)** | **0/32** | **32 — the whole family** |
| **GAFF2 keto NAC MD** | **0/32** | **32 — the whole family** |

The RFD3 family has the complete static pipeline and **zero** MD. It is the
single largest block of missing work. Note the RFD3 backbones are much shorter
(T100 189 aa, cp 153 aa vs 242–250 aa for RFD2), so they would be cheaper per
nanosecond than the RFD2 runs already done.

---

## 3. Native 6E6I controls

| Control | Status |
|---|---|
| Native keto, restrained (incl. `zn_tsa_aketo` k=50) 3 × 50 ns + NAC | done — f_NAC 2.8% |
| Native keto, no-aketo restraint 3 × 50 ns + NAC | done 2026-11-24 — f_NAC 3.5% |
| **Native gem-diol (TSA) MD** | **missing** — the gem-diol protocol was only ever run on `T100_d0_s3`, so the TSA arm has no positive control |
| **Native apo MD** | **missing** — no substrate-free reference for any system |

The no-aketo control (just finished) answers the question it was built for:
f_NAC went **up** (2.8% → 3.5%) and Zn–O2 relaxed from ~3.0 Å to ~4.4 Å, but
the system did *not* collapse onto the `cp_d1_s3` geometry (O2–C6 stayed ~5.4 Å
vs 3.2–3.7 Å, waters-in-cone 1.4–2.2 vs 0.1–0.8). So the 2.8% benchmark was
**not** an artefact of that restraint — it survives. Per the decision rule
recorded at the time, the follow-up is the substrate-rotamer rebuild below.

---

## 4. LigY validation set — 4 variants

`LigY_WT`, `LigY_S222A`, `LigY_H223Q`, `LigY_R234K` (phases 1–5 under `ligy_validation/`).

| Experiment | Have | Missing |
|---|---|---|
| Mutant generation, Chai-1, RMSD, Vina, LigandMPNN scoring | 4/4 | — |
| **AD4Zn docking** | **0/4** | **all 4** — the LigY arm used plain Vina only, so it cannot test the Zn-aware scorer that the design pipeline actually ranks on |
| SAP / Protein-Sol / DeepTMHMM | 0/4 | all 4 (low value for a validation set) |
| MD of any kind | 0/4 | all 4 |

The AD4Zn gap matters: AD4Zn is the scorer used to pick designs, and LigY is
the only mutant-series validation of it. Running it is cheap (the receptors
are already prepared in `phase4/vina_results/*_receptor.pdbqt`).

---

## 5. MBL docking validation — 11 variants

| Experiment | Have | Missing |
|---|---|---|
| Vina + AD4Zn apo docking | 11/11 | — |
| Spearman ρ vs log KM | 11/11 | — |
| **Chai-1 + pLDDT** | **6/11** | **NDM-4, SPM-1, GIM-1, VIM-1, VIM-4** |
| **RMSD validation (model vs crystal)** | **6/11** | same 5 |
| **Holo docking (substrate-bound)** | **6/11** | same 5 |
| kcat/KM (literature) | 6/11 | same 5 — a **literature** gap, not compute; kcat was never found for these 5 |

The five incomplete variants are exactly the ones whose kinetics confidence is
`MEDIUM`/`LOW`. Completing their structural arm is cheap; completing the
kinetics arm needs a literature or SKiD database pass, not HPC time.

---

## 6. Cross-cutting gaps (not per-candidate)

1. **No matched-restraint comparison set.** `native`, `T100_d0_s3` and
   `cp_d1_s3` were each run with a *different* colvars set (native has an
   aketo restraint, cp_d1_s3 has none and adds a `zn_c6` guard). The no-aketo
   control fixed this for native only. No two designs are yet directly
   comparable; this undermines every f_NAC difference claimed so far.
2. **Substrate rotamer rebuild never done.** The diagnosis was that
   `cp_d1_s3`'s substrate is frozen in the wrong O=C–C=O torsion (bite 3.55 Å
   vs 2.61 Å native), inherited from the Chai-1/mol2 build, and that 50 ns of
   restrained MD cannot cross that barrier. The planned fix — rebuild in the
   syn-planar rotamer and re-run — was never executed.
3. **`T100_d0_s3` His-triplet result never propagated.** The `h10` variant
   (His10/141/188, residual 2.30) gave f_NAC 0.7% vs 0.4% for the original
   His36/141/188 (residual 16.91) — i.e. the triplet choice moves the answer.
   No other design's triplet was ever optimised, so all other Zn sites may be
   built on suboptimal triplets.
4. **Statistics are underpowered.** 3 replicates give between-replicate
   variance so large that native 2.8% vs cp_d1_s3 1.3% is not significant
   (Welch p=0.48). NAC is carried by single replicates in both cases. Any
   future NAC campaign needs ≥5 replicates or longer sampling to resolve the
   differences this project is trying to measure.
5. **ESMfold arm** exists in the environment (`~/ESM`) but has no outputs in
   this tree — excluded from this audit by request.

---

## 7. Suggested priority if time is short

Ordered by information gained per GPU-hour:

1. **Zn-site viability survey across all 64 designs** — minutes of CPU, no MD.
   Rank every design by best-fit His-triplet residual. This tells you which
   designs are even *buildable* as a Zn enzyme and would have ruled out
   `T100_d0_s2` before anyone spent compute on it. The survey scripts were
   scratchpad-only and need rewriting from the method note.
2. **AD4Zn on the 4 LigY variants** — minutes, receptors already prepared,
   closes the only validation of the production scorer.
3. **Chai-1 + RMSD + holo docking for the 5 missing MBL variants** — hours,
   completes the ρ validation table.
4. **NAC MD for the composite top 3** (`T100_d0_s0`, `T100_d0_s6`,
   `cp_d0_s2`), all on one matched restraint set — this is the experiment that
   actually tests the pipeline's own prediction, and it has never been run.
5. **`cp_d1_s3` substrate-rotamer rebuild** — the outstanding item from the
   last diagnosis.

Items 1–3 are finishable in the remaining two weeks. Item 4 is ~9 × 50 ns
(≈3 GPU-days at the observed 40–90 ns/day) and is feasible only if started
immediately. Item 5 is a build problem before it is a compute problem.
