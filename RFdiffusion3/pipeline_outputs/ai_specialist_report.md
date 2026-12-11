# RFD3 AI Enzyme Specialist Report

_Generated: 2026-07-30 | Model: Claude Sonnet 4.6 (in-conversation)_

---

## Executive Summary

The 32 designs span two backbone strategies (crossprotomer m0/m1, T100 active-site m0/m1) with strong overall quality — all TM = 0, all soluble. The **crossprotomer m0 backbone** dominates on structural confidence and Vina energetics; the **T100 m1 backbone** dominates on ligand placement accuracy. The ideal shortlist draws from both to ensure orthogonal coverage.

---

## 1. Primary Candidates (prioritize if resources are limited)

### rfd3_cp_m0_s2 — Rank 1 | Score 0.7937

Best composite in the set. The combination of **pLDDT_cat = 90.8**, **RMSD_Cα = 3.02 Å**, and **Vina_dG = −8.8 kcal/mol** (best Vina in the entire set) makes this the most robustly supported design by three independent criteria. Solubility (0.734) and SAP_mn (0.910) are acceptable for a first expression attempt.

**Trade-off / Red flag:** RMSD_lig = 4.24 Å is the weakest metric here — the ligand pose deviates from the native reference more than the protein shell suggests. conf_L = 0.367 is also the lowest among top candidates, meaning LigandMPNN was least confident about the ligand-contacting residues specifically. Worth confirming via visual inspection of the Chai-1 structure.

---

### rfd3_T100_m1_s0 — Rank 3 | Score 0.7669

The best all-rounder from the T100 backbone, and the most important orthogonal choice relative to cp_m0_s2 (different backbone, different design strategy). **RMSD_lig = 3.19 Å** — the best ligand placement among the top 5 — paired with strong Vina (−7.9), and the **highest solubility of any top-5 design (Sol = 0.835)**. The lower pLDDT_cat (86.4) relative to the cp designs is a mild concern but still in a reliable range.

**Trade-off:** RMSD_Cα = 3.80 Å is slightly higher than the cp_m0 designs — the catalytic shell is geometrically further from the 6E6I reference, which may affect zinc coordination. Confirm Zn-coordinating residues are correctly positioned.

---

## 2. Additional Recommended Candidates

### rfd3_cp_m0_s3 — Rank 4 | Score 0.7635

Holds the **highest pLDDT_cat of any design in the set (93.1)** — the catalytic shell is modelled with exceptional confidence. RMSD_Cα = 3.07 Å confirms tight geometry. Strong Vina (−8.1). This design is the best argument that the cp_m0 backbone reliably recapitulates the active-site architecture. Redundant with cp_m0_s2 at the backbone level but comes from a different LigandMPNN sequence, giving useful coverage if s2 fails at the sequence level.

**Trade-off:** Same RMSD_lig weakness as s2 (4.13 Å). The cp_m0 backbone generally places the protein well but drifts on the ligand pose — factor this in when interpreting activity assay results.

---

### rfd3_T100_m1_s6 — Rank 5 | Score 0.7328

**Best ligand RMSD in the entire set (2.58 Å)** — the ligand is placed more natively than any other design, including higher-ranked ones. Also has the **lowest max-window SAP (1.526)** and very good solubility (0.905). These metrics suggest this design is the least likely to have aggregation issues in expression. For an activity assay where ligand positioning is the dominant concern, this is arguably the highest-priority design.

**Trade-off:** pLDDT_cat = 81.6 is noticeably lower than the cp designs — the catalytic residues are moderately confident but not exceptional. Vina_dG = −7.4 is good but not outstanding. The composite score slightly undersells this design because the ligand RMSD metric rewards it but the other scores pull it down.

---

### rfd3_T100_m1_s2 — Rank 2 | Score 0.7790

Well-balanced performer. pLDDT_cat = 90.7, Vina = −7.6, RMSD_lig = 3.49 Å — no exceptional individual metric but nothing problematic either. Covers a different LigandMPNN sequence on the T100/m1 backbone from s0 and s6, providing a third sequence diversity point within the most reliable T100 backbone.

**Trade-off:** SAP_mn = 1.077 is the highest among the primary recommendations — modest aggregation risk relative to the others. Solubility prediction (0.746) is adequate but not outstanding.

---

## 3. Orthogonal Backup Candidates

### rfd3_cp_m0_s1 — Rank 13 | Score 0.6356

A hidden gem deprioritized by weak Vina (−6.3). Its real strength is elsewhere: **AD4Zn_dG = −8.459** (second best in the set on the Zn-aware force field), **SAP_mn = 0.739** (best among crossprotomer designs), **pLDDT_cat = 88.5**, and **RMSD_Cα = 3.05 Å**. If the wet-lab assay is zinc-dependent and aggregation is a concern in the expression host, this design is undervalued by the composite score. Recommend as a backup if cp_m0_s2 and cp_m0_s3 fail to express or aggregate.

**Trade-off:** RMSD_lig = 4.86 Å is the weakest among recommended candidates. The Vina penalty is real — the standard docking energy is poor.

---

### rfd3_T100_m1_s4 — Rank 8 | Score 0.6904

Solid backup to cover the T100/m1 backbone with a third sequence point. pLDDT_cat = 84.3, RMSD_lig = 3.09 Å (near-equivalent to s0), good SAP (0.953). No outstanding weaknesses except that no metric is exceptional either.

---

## 4. Designs to Deprioritize

### rfd3_cp_m1_s7 — Rank 7 | Score 0.7053 ⚠️

Looks attractive: best AD4Zn in the set (−8.756) and strong Vina (−8.0). But **pLDDT_cat = 67.9** is a structural red flag — the catalytic residues are poorly ordered in the Chai-1 prediction, meaning the docking is being run against a poorly defined binding site. RMSD_Cα = 6.05 Å confirms the catalytic shell has substantially departed from 6E6I geometry. The docking scores here are likely an artefact of a flexible, permissive pocket rather than genuine complementarity.

### rfd3_T100_m0_s4 — Rank 14 | Score 0.6349 ⚠️

The highest conf_L in the mid-ranking group (0.5442) and a deceptively tight RMSD_Cα (3.24 Å) suggest sequence/scaffold quality. But **pLDDT_cat = 55.4 is the lowest of any design in ranks 1–20** — the catalytic residues are disordered in the predicted structure. This means zinc coordination is unreliable. Solubility (0.628) is also below average. The good conf_L reflects LigandMPNN confidence in its sequence, not structural quality of the active site.

### rfd3_T100_m0_s7 — Rank 17 | Score 0.6096 ⚠️

Reasonable protein metrics (pLDDT_cat = 81.6, RMSD_Cα = 3.53 Å) but **RMSD_lig = 9.70 Å — the worst ligand placement among any design ranked above 20**. The scaffold folds well but the substrate binding pose is completely misaligned with the native reference. For a substrate-binding enzyme assay this is a critical failure that the composite score does not fully penalize.

---

## Summary Table

| Priority | Design | Key strength | Key risk |
|----------|--------|-------------|---------|
| Primary 1 | rfd3_cp_m0_s2 | Best Vina (−8.8), tight Cα shell | RMSD_lig = 4.24 Å, low conf_L |
| Primary 2 | rfd3_T100_m1_s0 | Best ligand RMSD in top-5, high Sol | Slightly high RMSD_Cα (3.80 Å) |
| Additional | rfd3_cp_m0_s3 | Highest pLDDT_cat (93.1) | RMSD_lig = 4.13 Å |
| Additional | rfd3_T100_m1_s6 | Best ligand RMSD (2.58 Å), lowest SAP_mx | Lower pLDDT_cat (81.6) |
| Additional | rfd3_T100_m1_s2 | Balanced across all metrics | Highest SAP_mn of recommendations |
| Backup | rfd3_cp_m0_s1 | Best AD4Zn among CP, lowest SAP_mn | Weak Vina (−6.3), RMSD_lig = 4.86 Å |
| Backup | rfd3_T100_m1_s4 | Solid T100/m1 alternative | No standout strength |
| Deprioritize | rfd3_cp_m1_s7 | — | pLDDT_cat = 67.9, RMSD_Cα = 6.05 Å |
| Deprioritize | rfd3_T100_m0_s4 | — | pLDDT_cat = 55.4 (disordered active site) |
| Deprioritize | rfd3_T100_m0_s7 | — | RMSD_lig = 9.70 Å (misplaced ligand) |
