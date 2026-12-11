# Mock Filtering Pipeline — Results

Consensus: NDM-1, CcrA, VIM-2, IMP-1 (B1 binuclear crystal structures).
Thresholds: pLDDT_cat ≥ 90 | RMSD_cat ≤ 4.0 Å | RMSD_lig ≤ 6.0 Å

## Step-by-step filter table

| Variant | Class | pLDDT_cat | Step1 | RMSD_cat(Å) | RMSD_lig(Å) | Step2 | Vina(kcal/mol) | Step3 |
|---------|-------|-----------|-------|-------------|-------------|-------|---------------|-------|
| NDM-1 | B1 | 98.1 | PASS | 0.38 | 1.06 | PASS | -8.69 | 8 |
| CcrA | B1 | 96.2 | PASS | 0.47 | 0.79 | PASS | -8.75 | 7 |
| VIM-2 | B1 | 98.3 | PASS | 0.66 | 1.14 | PASS | -10.08 | 4 |
| IMP-1 | B1 | 98.4 | PASS | 0.47 | 0.95 | PASS | -9.61 | 5 |
| L1 | B3 | 96.9 | PASS | 6.38 | 10.47 | FAIL(cat) | — | — |
| NDM-4 | B1 | 98.1 | PASS | 0.33 | 1.16 | PASS | -8.84 | 6 |
| VIM-1 | B1 | 97.5 | PASS | 0.88 | 1.40 | PASS | -10.17 | 2 |
| SPM-1 | B1 | 95.1 | PASS | 2.92 | 11.36 | FAIL(lig) | — | — |
| GIM-1 | B1 | 98.2 | PASS | 0.46 | 2.33 | PASS | -10.09 | 3 |
| VIM-4 | B1 | 98.1 | PASS | 0.70 | 0.97 | PASS | -10.32 | 1 |

## Step 3: Vina ranking vs true kcat/KM

### All survivors

| Rank | By Vina score | Vina(kcal/mol) | kcat/KM(M⁻¹s⁻¹) | By kcat/KM | kcat/KM(M⁻¹s⁻¹) | kcat_conf |
|------|--------------|--------------|-----------------|-----------|-----------------|-----------|
| 1 ✗ | **VIM-4** | -10.32 | 2.33e+05 | **NDM-1** | 2.60e+06 | HIGH |
| 2 ✗ | **VIM-1** | -10.17 | 2.00e+05 | **NDM-4** | 1.60e+06 | LOW |
| 3 ✗ | **GIM-1** | -10.09 | 2.50e+05 | **CcrA** | 4.29e+05 | MEDIUM |
| 4 ✓ | **VIM-2** | -10.08 | 2.86e+05 | **VIM-2** | 2.86e+05 | HIGH |
| 5 ✗ | **IMP-1** | -9.61 | 2.00e+05 | **GIM-1** | 2.50e+05 | LOW |
| 6 ✗ | **NDM-4** | -8.84 | 1.60e+06 | **VIM-4** | 2.33e+05 | LOW |
| 7 ✗ | **CcrA** | -8.75 | 4.29e+05 | **IMP-1** | 2.00e+05 | MEDIUM |
| 8 ✗ | **NDM-1** | -8.69 | 2.60e+06 | **VIM-1** | 2.00e+05 | LOW |

Top-3 overlap: **0/3** variants match between Vina and kcat/KM rankings.

## Notes

- RMSD_cat and RMSD_lig computed vs consensus template in NDM-1/3SPU reference frame.
- SPM-1: mononuclear in 2FHX crystal; RMSD_cat over 3 positions (Zn1-His1, Zn1-His2,
  Zn2-His) vs consensus[0,1,3].
- L1 (B3): expected to fail Step 2 due to class-level structural divergence from B1 consensus.
- Variants with LOW kcat_confidence (NDM-4, VIM-1, SPM-1, GIM-1, VIM-4): Step 3
  true ranking is based on less reliable kcat estimates — interpret with caution.
- Vina docked to Chai-1 predicted structures (holo, protein-only receptor).
  Box: 25×25×25 Å centred on catalytic Cα centroid,
  exhaustiveness=16.
