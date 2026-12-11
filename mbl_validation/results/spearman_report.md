# MBL Docking Validation — Spearman ρ Report

## Confidence filters applied
- pdb_confidence  ≥ **MEDIUM**
- km_confidence   ≥ **MEDIUM**
- kcat_confidence ≥ **MEDIUM** (kcat/KM rows only)
- Variants passing pdb+km filter: **11**
- Variants also passing kcat filter: **6**

## Correlation Results

| Metric | n | Spearman ρ | p-value | Interpretation |
|--------|---|------------|---------|----------------|
| Vina_dG  vs log₁₀(KM) | 11 | +0.333 | 0.318 | positive (unexpected) |
| AD4Zn_dG vs log₁₀(KM) | 11 | +0.200 | 0.555 | weak/no correlation |
| Vina_dG  vs log₁₀(kcat/KM) | 6 | -0.829 | 0.042 | significant negative ✓ |
| AD4Zn_dG vs log₁₀(kcat/KM) | 6 | -0.600 | 0.208 | moderate (check data) |

## Per-Variant Results

| Variant | Class | KM (µM) | kcat (s⁻¹) | kcat/KM (M⁻¹s⁻¹) | Vina_dG | AD4Zn_dG | pdb_conf | km_conf | kcat_conf |
|---------|-------|---------|-----------|-----------------|---------|----------|----------|---------|-----------|
| NDM-1 | B1 | 4.0 | 10.4 | 2.60e+06 | -8.15 | -8.71 | HIGH | HIGH | HIGH |
| NDM-4 | B1 | 5.0 | 8.0 | — | -8.63 | -10.58 | HIGH | MEDIUM | LOW |
| CcrA | B1 | 7.0 | 3.0 | 4.29e+05 | -7.60 | -8.38 | HIGH | MEDIUM | MEDIUM |
| SPM-1 | B1 | 13.0 | 20.0 | — | -6.06 | -10.04 | HIGH | MEDIUM | LOW |
| L1 | B3 | 22.0 | 31.5 | 1.43e+06 | -7.63 | -10.32 | HIGH | HIGH | HIGH |
| GIM-1 | B1 | 40.0 | 10.0 | — | -7.27 | -12.82 | HIGH | MEDIUM | LOW |
| VIM-2 | B1 | 105.0 | 30.0 | 2.86e+05 | -7.91 | -9.10 | HIGH | HIGH | HIGH |
| VIM-1 | B1 | 120.0 | 24.0 | — | -10.50 | -11.32 | HIGH | MEDIUM | LOW |
| VIM-4 | B1 | 120.0 | 28.0 | — | -6.82 | -9.81 | HIGH | MEDIUM | LOW |
| IMP-1 | B1 | 130.0 | 26.0 | 2.00e+05 | -7.54 | -8.50 | HIGH | HIGH | MEDIUM |
| BcII | B1 | 200.0 | 20.0 | 1.00e+05 | -6.98 | -8.24 | HIGH | MEDIUM | MEDIUM |

## Notes

- **Expected sign**: negative ρ for both metrics.
- **KM limitation**: KM conflates binding affinity with turnover rate.
  kcat/KM is closer to a pure binding/TS-stabilisation measure.
- **Cross-protein caveat**: absolute docking scores reflect pocket geometry
  in addition to affinity; comparing scores across different receptors is noisy.
- Verify MEDIUM/LOW kcat values against SKiD (doi:10.1038/s41597-025-05829-5).
