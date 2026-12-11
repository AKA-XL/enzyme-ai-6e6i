# TSA-MD: Rationale, Protocol, and Assumptions
**System:** 6E6I LigY — T100_d0_s3 design

---

## Why TSA-MD?

RFdiffusion2 designs a protein backbone that places active-site residues in positions to stabilize the **transition state** of the LigY reaction. The design is purely geometric — it tells you the scaffold *looks right* in a static sense. TSA-MD asks: **does it stay right over time, with the actual ligand present?**

Three specific questions it answers that static structure analysis cannot:

1. Does the Zn coordination remain intact with the TSA bound?
2. Does the designed active-site pocket maintain its geometry, or does it relax away?
3. Is the TSA stable in the pocket, or does it drift?

---

## What is the TSA?

The transition state analogue is **HVS with C10 converted from sp² carbonyl to sp³ gem-diol** — two OH groups on the same carbon — mimicking the tetrahedral intermediate formed during the LigY reaction.

### Why gem-diol of HVS, not a different scaffold?

- HVS is the native substrate captured in the 6E6I crystal structure; the RFdiffusion2 active-site hotspots were defined around it
- Converting the sp² carbonyl to an sp³ gem-diol is the minimal chemical change that represents the transition state geometry
- Using a different scaffold (e.g. a cephalosporin) would model an entirely unrelated reaction and invalidate the active-site geometry assumptions

The TSA binds Zn **bidentately** through:
- **O05** — α-keto oxygen (derived from the HVS carbonyl)
- **O07** — carboxylate oxygen (COO⁻)

This places a more stringent geometric demand on the pocket than the ground-state substrate: the Zn must simultaneously satisfy two short bonds (~2.1 Å each) while the surrounding residues maintain H-bond contacts with the gem-diol OHs.

---

## Protocol

### Overview

```
Parameterize TSA → Build solvated system → Minimize → Heat → Equilibrate → Production (data collection)
```

### Steps

| Step | Purpose | Tool | Duration |
|---|---|---|---|
| 1. Parameterize TSA | Assign CGenFF partial charges and bonded terms for the non-standard gem-diol | CGenFF server | — |
| 2. Transplant Zn | Place Zn by centroid of His36/141/188 NE2 atoms from the design PDB | Custom script | — |
| 3. Build system | Solvate in TIP3P water box, add Na⁺/Cl⁻ to 150 mM, neutralize | VMD psfgen | — |
| 4. Minimize | Relieve steric clashes via energy minimization | NAMD | 5000 steps |
| 5. Heat | Gradually raise temperature 0 → 310 K under NVT | NAMD | 1 ns |
| 6. Equilibrate | Relax box volume and pressure under NPT | NAMD | 4 ns |
| 7. **Production** | **Collect trajectory for analysis** | NAMD | **50 ns NPT** |

Steps 4–6 are purely preparatory — they bring the system from a static, potentially strained starting structure to a physically reasonable thermodynamic state (correct temperature, pressure, density). **No data from these stages is used in analysis.**

Production (step 7) is where all data originates: the DCD trajectory (50 ps/frame → 1000 frames) and the colvar trajectory (0.002 ns/frame → 250,001 frames tracking 5 Zn distances).

---

## Key Assumptions

### Force field
| Component | Force field | Notes |
|---|---|---|
| Protein | CHARMM36 | Well-validated for folded proteins |
| TSA | CGenFF | Adequate for small organics; not QM-level accuracy |
| Water | TIP3P | Standard with CHARMM36 |
| Zn²⁺ | Point charge, no bonded terms | Held in place by electrostatics/VDW only — largest approximation |

Zn²⁺ as a point charge means the His–Zn–TSA geometry is not enforced by explicit bonds; it is maintained only if the electrostatics and the designed pocket geometry are good enough. Stable Zn–ligand distances in the MD trajectory are therefore a meaningful validation signal.

### What MD can and cannot tell you

| ✓ Can assess | ✗ Cannot assess |
|---|---|
| Pocket geometry stability over time | Whether the reaction actually proceeds |
| Zn–ligand distances | Binding affinity (needs FEP / MM-PBSA) |
| Residue flexibility (RMSF) | Reaction barrier or k_cat (needs QM/MM) |
| Whether the TSA stays bound | Entropic contributions to binding |

### Timescale
50 ns captures local conformational relaxation and pocket stability. The backbone RMSD plateau (~2.7 Å after ~5 ns) confirms the system equilibrated within the production run. However, 50 ns is not sufficient to sample large-scale conformational rearrangements or slow loop motions.

---

## Results Summary — T100_d0_s3

| Metric | Value | Interpretation |
|---|---|---|
| Backbone RMSD (plateau mean) | ~2.7 Å | Stable fold; equilibrates within first ~5 ns |
| TSA RMSD (mean) | ~1.1 Å | TSA remains firmly seated in the pocket |
| Zn–O05 (mean) | ~2.15 Å | Within ideal Zn coordination distance |
| Zn–O07 (mean) | ~2.01 Å | Within ideal Zn coordination distance |
| Active-site residues RMSF | < 1 Å | Pocket is rigid and geometrically preorganized |
| C-terminal loop RMSF | > 2 Å | Expected — not part of the design hotspot |
| Representative frame | Frame 759 (t = 38.00 ns) | RMSD to ensemble mean = 0.15 Å |

**Conclusion:** TSA-MD validates that the T100_d0_s3 design maintains stable Zn bidentate coordination and an ordered active-site pocket on the 50 ns timescale, making it a viable candidate for experimental characterization.
