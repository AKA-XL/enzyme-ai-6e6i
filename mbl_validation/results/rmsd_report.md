# MBL RMSD Validation Report

## Option A — Chai-1 Predicted vs. Crystal Structure

| Variant | n aligned | RMSD_all (Å) | RMSD_cat (Å) | pLDDT_cat |
|---------|-----------|-------------|-------------|-----------|
| NDM-1 | 232 | 0.88 | 0.27 | 98.11 |
| CcrA | 228 | 0.58 | 0.26 | 96.24 |
| L1 | 266 | 2.62 | 0.91 | 96.89 |
| VIM-2 | 230 | 0.49 | 0.27 | 98.28 |
| IMP-1 | 220 | 0.58 | 0.35 | 98.4 |
| BcII | 213 | 0.58 | 0.33 | 98.61 |

Spearman ρ(pLDDT_cat, RMSD_cat) = **+0.371**, p = 0.468 (weak/no correlation)

Expected: negative — high pLDDT_cat should predict low RMSD_cat (accurate prediction).

## Option B — Pairwise RMSD Among 5 Binuclear Variants
(BcII excluded — mononuclear active site.)

| Pair | n common | RMSD_cat (Å) | RMSD_lig (Å) | |Δlog(kcat/KM)| |
|------|---------|-------------|-------------|----------------|
| NDM-1 / CcrA | 224 | 0.63 | 1.46 | 0.783 |
| NDM-1 / L1 | 232 | 6.54 | 10.47 | 0.259 |
| NDM-1 / VIM-2 | 225 | 0.80 | 2.02 | 0.959 |
| NDM-1 / IMP-1 | 220 | 0.53 | 1.50 | 1.114 |
| CcrA / L1 | 228 | 7.03 | 11.03 | 0.524 |
| CcrA / VIM-2 | 223 | 0.85 | 1.46 | 0.176 |
| CcrA / IMP-1 | 219 | 0.77 | 1.74 | 0.331 |
| L1 / VIM-2 | 227 | 7.01 | 10.66 | 0.700 |
| L1 / IMP-1 | 220 | 6.46 | 10.37 | 0.855 |
| VIM-2 / IMP-1 | 216 | 1.14 | 1.87 | 0.155 |

Spearman ρ(RMSD_cat, |Δlog kcat/KM|) = **-0.370**, p = 0.293 (negative (unexpected))
Spearman ρ(RMSD_lig, |Δlog kcat/KM|) = **+0.030**, p = 0.934 (weak/no correlation)

Expected: positive — structurally/positionally dissimilar active sites/ligands
should differ more in catalytic efficiency.

## Notes

- Alignment uses all chain A Cα (Kabsch; Zd/ZN excluded).
- Option A: Chai-1 residue i maps to the i-th unique resnum in crystal chain A.
- Option B: NW sequence alignment finds common positions; RMSD_cat uses the 6
  biologically corresponding zinc-coordinating Cα (Zn1-His1/His2/Asp,
  Zn2-His/Cys/His) — no sequence alignment needed for catalytic positions.
- RMSD_lig: same Kabsch rotation (from backbone alignment) is applied to ligand A;
  RMSD computed against ligand B heavy atoms. Nitrocefin atom ordering is identical
  across all Chai-1 predictions (same SMILES input, same seed).
- BcII (mononuclear, 3 catalytic residues) excluded from Option B.
