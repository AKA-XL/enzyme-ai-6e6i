#!/usr/bin/env python3
"""
10_nac_analysis.py
Near-Attack Conformation (NAC) analysis for keto-TSA MBL simulation.

LigY/6E6I reaction: water (O_w) attacks the substrate C6 carbonyl carbon.
Zn is 5-coordinate (His×3 + bidentate substrate) — no Zn-coordinated water.
O_w is identified as the closest water oxygen to C6 within C6_WAT_CUTOFF.

NAC criteria (Bruice & Benkovic):
  1. Distance  O_w → C6        ≤ 3.2 Å
  2. Bürgi-Dunitz angle O_w-C6-O3  77°–137°  (ideal 107°)

Discards first 10% of each production trajectory (equilibration artefacts).
"""

import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import MDAnalysis as mda

# ── Paths ──────────────────────────────────────────────────────────────────
PRMTOP  = '/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_keto_h10/system.prmtop'
REPBASE = '/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3_keto_h10'
OUTDIR  = '/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3_keto_h10/analysis'

# ── NAC parameters ─────────────────────────────────────────────────────────
NAC_DIST_MAX   = 3.2   # Å  nucleophile-electrophile cutoff
BD_IDEAL       = 107.0 # °  ideal Bürgi-Dunitz angle
BD_WINDOW      = 30.0  # °  ± window
BD_MIN         = BD_IDEAL - BD_WINDOW   # 77°
BD_MAX         = BD_IDEAL + BD_WINDOW   # 137°
C6_WAT_CUTOFF  = 5.0   # Å  search sphere around C6 for catalytic water
DISCARD_FRAC   = 0.10  # discard first 10% of frames

SUFFIX = sys.argv[1] if len(sys.argv) > 1 else ''

os.makedirs(OUTDIR, exist_ok=True)

# ── Geometry helpers ────────────────────────────────────────────────────────
def angle_deg(a, b, c):
    """Angle at vertex b in the a–b–c triplet (degrees)."""
    v1 = a - b;  v2 = c - b
    cos_t = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12)
    return np.degrees(np.arccos(np.clip(cos_t, -1.0, 1.0)))

# ── Per-replicate analysis ──────────────────────────────────────────────────
records = []

for rep in [1, 2, 3]:
    dcd = [f'{REPBASE}/rep{rep}/prod.dcd']
    ext = f'{REPBASE}/rep{rep}/prod_ext.dcd'   # continuation run (rep3 restart)
    if os.path.exists(ext):
        dcd.append(ext)
    u   = mda.Universe(PRMTOP, *dcd)

    c6_sel  = u.select_atoms('resname TSA and name C6')
    o3_sel  = u.select_atoms('resname TSA and name O3')
    wat_sel = u.select_atoms('resname WAT and name O')

    n_frames   = len(u.trajectory)
    skip_until = int(np.ceil(n_frames * DISCARD_FRAC))
    print(f"rep{rep}: {n_frames} frames, discarding first {skip_until} "
          f"(C6={len(c6_sel)}, O3={len(o3_sel)}, WAT-O={len(wat_sel)})")

    n_no_water = 0

    for ts in u.trajectory[skip_until:]:
        c6_pos = c6_sel.positions[0]
        o3_pos = o3_sel.positions[0]

        # Catalytic water: closest WAT O to C6 within search sphere
        # Zn is 5-coordinate (bidentate substrate); no Zn-coordinated water exists.
        w_pos        = wat_sel.positions
        dists_to_c6  = np.linalg.norm(w_pos - c6_pos, axis=1)
        mask         = dists_to_c6 < C6_WAT_CUTOFF

        if not np.any(mask):
            n_no_water += 1
            records.append(dict(rep=rep, frame=ts.frame,
                                ow_c6=np.nan, bd_angle=np.nan, nac=False))
            continue

        ow_pos    = w_pos[np.argmin(dists_to_c6)]
        ow_c6     = np.linalg.norm(ow_pos - c6_pos)
        bd        = angle_deg(ow_pos, c6_pos, o3_pos)
        nac       = (ow_c6 <= NAC_DIST_MAX) and (BD_MIN <= bd <= BD_MAX)

        records.append(dict(rep=rep, frame=ts.frame,
                            ow_c6=ow_c6, bd_angle=bd, nac=nac))

    print(f"  → {n_no_water} frames had no water within {C6_WAT_CUTOFF} Å of C6")

df = pd.DataFrame(records)
df.to_csv(f'{OUTDIR}/nac_analysis{SUFFIX}.csv', index=False)

# ── Summary ─────────────────────────────────────────────────────────────────
print("\n=== NAC fractions (O_w–C6 ≤ 3.2 Å AND BD angle 77–137°) ===")
for rep in [1, 2, 3]:
    sub = df[(df.rep == rep) & df.ow_c6.notna()]
    frac = sub.nac.mean() * 100
    n_nac = sub.nac.sum()
    print(f"  rep{rep}: {frac:5.1f}%  ({n_nac}/{len(sub)} frames)")
overall = df.dropna(subset=['ow_c6']).nac.mean() * 100
print(f"  overall: {overall:.1f}%")

# ── Plots ────────────────────────────────────────────────────────────────────
COLORS = ['#2166ac', '#d6604d', '#4dac26']
fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))

# 1. Distance distribution
ax = axes[0]
for rep, col in zip([1, 2, 3], COLORS):
    sub = df[(df.rep == rep) & df.ow_c6.notna()]
    ax.hist(sub.ow_c6, bins=60, alpha=0.55, color=col, label=f'rep{rep}', density=True)
ax.axvline(NAC_DIST_MAX, color='k', ls='--', lw=1.5, label=f'{NAC_DIST_MAX} Å')
ax.set_xlabel('O$_w$–C6 distance (Å)', fontsize=11)
ax.set_ylabel('Density', fontsize=11)
ax.set_title('Nucleophile–Electrophile Distance')
ax.legend(fontsize=9)

# 2. Bürgi-Dunitz angle distribution
ax = axes[1]
for rep, col in zip([1, 2, 3], COLORS):
    sub = df[(df.rep == rep) & df.bd_angle.notna()]
    ax.hist(sub.bd_angle, bins=60, alpha=0.55, color=col, label=f'rep{rep}', density=True)
ax.axvspan(BD_MIN, BD_MAX, alpha=0.12, color='green', label=f'BD window ({BD_MIN:.0f}–{BD_MAX:.0f}°)')
ax.axvline(BD_IDEAL, color='green', ls='--', lw=1.5, label=f'ideal {BD_IDEAL:.0f}°')
ax.set_xlabel('Bürgi-Dunitz angle O$_w$–C6–O3 (°)', fontsize=11)
ax.set_ylabel('Density', fontsize=11)
ax.set_title('Attack Angle Distribution')
ax.legend(fontsize=9)

# 3. 2D scatter with NAC zone
ax = axes[2]
for rep, col in zip([1, 2, 3], COLORS):
    sub = df[(df.rep == rep) & df.ow_c6.notna()]
    ax.scatter(sub.ow_c6, sub.bd_angle, s=1.5, alpha=0.25, color=col,
               label=f'rep{rep}', rasterized=True)
ax.axvline(NAC_DIST_MAX, color='k', ls='--', lw=1, alpha=0.8)
ax.axhspan(BD_MIN, BD_MAX, alpha=0.08, color='green')
ax.axhline(BD_MIN, color='green', ls='--', lw=1)
ax.axhline(BD_MAX, color='green', ls='--', lw=1)
# Shade NAC zone
from matplotlib.patches import Rectangle
nac_box = Rectangle((0, BD_MIN), NAC_DIST_MAX, BD_MAX - BD_MIN,
                     linewidth=1.5, edgecolor='green', facecolor='none', ls='-')
ax.add_patch(nac_box)
ax.set_xlim(0, 8)
ax.set_ylim(0, 180)
ax.set_xlabel('O$_w$–C6 distance (Å)', fontsize=11)
ax.set_ylabel('BD angle (°)', fontsize=11)
ax.set_title('NAC 2D Distribution')
ax.legend(fontsize=9, markerscale=5)

plt.suptitle('Near-Attack Conformation Analysis — keto-TSA MBL (T100_d0_s3 His10/141/188)', fontsize=12, y=1.01)
plt.tight_layout()
plt.savefig(f'{OUTDIR}/nac_analysis{SUFFIX}.png', dpi=150, bbox_inches='tight')
print(f"\nPlot: {OUTDIR}/nac_analysis{SUFFIX}.png")
print(f"CSV:  {OUTDIR}/nac_analysis{SUFFIX}.csv")
