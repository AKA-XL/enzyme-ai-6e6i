# MBL pLDDT Validation — Spearman ρ Report

Chai-1 holo predictions (protein + nitrocefin SMILES, apo of crystal structure).
Variants: 6 with pdb_confidence, km_confidence, kcat_confidence all ≥ MEDIUM.

## Correlation Results

| Metric | n | Spearman ρ | p-value | Interpretation |
|--------|---|------------|---------|----------------|
| pLDDT_cat     vs log₁₀(kcat/KM) | 6 | -0.771 | 0.072 | negative (unexpected) |
| pLDDT_overall vs log₁₀(kcat/KM) | 6 | -0.829 | 0.042 | negative (unexpected) |
| pLDDT_cat     vs log₁₀(KM) | 6 | +0.829 | 0.042 | significant positive ✓ |

## Per-Variant Results

| Variant | Seq len | pLDDT_overall | pLDDT_cat | kcat/KM (M⁻¹s⁻¹) | log₁₀(kcat/KM) |
|---------|---------|--------------|-----------|-----------------|----------------|
| NDM-1 | 232 | 97.5 | 98.1 | 2.60e+06 | 6.415 |
| L1 | 266 | 95.0 | 96.9 | 1.43e+06 | 6.156 |
| CcrA | 228 | 95.9 | 96.2 | 4.29e+05 | 5.632 |
| VIM-2 | 230 | 97.7 | 98.3 | 2.86e+05 | 5.456 |
| IMP-1 | 220 | 97.8 | 98.4 | 2.00e+05 | 5.301 |
| BcII | 213 | 98.1 | 98.6 | 1.00e+05 | 5.000 |

## Notes

- pLDDT_cat = mean pLDDT at Cα of zinc-coordinating residues
  (identified from crystal structures; positions hardcoded in step6).
- **Expected direction**: positive ρ — a more ordered/confident active site
  (high pLDDT_cat) should correlate with higher catalytic efficiency (high kcat/KM).
- Chai-1 settings: use_esm_embeddings=True, num_trunk_recycles=3,
  num_diffn_timesteps=50, seed=42 — identical to RFD3 step4 for comparability.
