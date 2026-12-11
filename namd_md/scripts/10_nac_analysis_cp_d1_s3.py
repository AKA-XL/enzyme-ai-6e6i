#!/usr/bin/env python3
"""
10_nac_analysis_cp_d1_s3.py
Near-Attack Conformation (NAC) analysis for cp_d1_s3 keto-TSA simulation.

Same criteria as native 6E6I and T100_d0_s3:
  1. Distance  O_w → C6        ≤ 3.2 Å
  2. Bürgi-Dunitz angle O_w-C6-O3  77°–137°

cp_d1_s3 Zn coordination: His11/His36/His99 (NE2), monodentate carboxylate.
Catalytic water = closest water O to C6 within 5 Å (same as other systems).
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import MDAnalysis as mda

PRMTOP  = '/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_cp_d1_s3_keto/system.prmtop'
REPBASE = '/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/cp_d1_s3_keto'
OUTDIR  = '/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/cp_d1_s3_keto/analysis'

NAC_DIST_MAX   = 3.2
BD_IDEAL       = 107.0
BD_WINDOW      = 30.0
BD_MIN         = BD_IDEAL - BD_WINDOW
BD_MAX         = BD_IDEAL + BD_WINDOW
C6_WAT_CUTOFF  = 5.0
DISCARD_FRAC   = 0.10

os.makedirs(OUTDIR, exist_ok=True)

def angle_deg(a, b, c):
    v1 = a - b;  v2 = c - b
    cos_t = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12)
    return np.degrees(np.arccos(np.clip(cos_t, -1.0, 1.0)))

records = []

for rep in [1, 2, 3]:
    dcd = f'{REPBASE}/rep{rep}/prod.dcd'
    if not os.path.exists(dcd):
        print(f"rep{rep}: {dcd} not found — skipping"); continue
    u   = mda.Universe(PRMTOP, dcd)
    c6_sel  = u.select_atoms('resname TSA and name C6')
    o3_sel  = u.select_atoms('resname TSA and name O3')
    wat_sel = u.select_atoms('resname WAT and name O')

    n_frames   = len(u.trajectory)
    skip_until = int(np.ceil(n_frames * DISCARD_FRAC))
    print(f"rep{rep}: {n_frames} frames, discarding first {skip_until}")

    n_no_water = 0
    for ts in u.trajectory[skip_until:]:
        c6_pos = c6_sel.positions[0]
        o3_pos = o3_sel.positions[0]
        w_pos  = wat_sel.positions
        dists_to_c6 = np.linalg.norm(w_pos - c6_pos, axis=1)
        mask = dists_to_c6 < C6_WAT_CUTOFF
        if not np.any(mask):
            n_no_water += 1
            records.append(dict(rep=rep, frame=ts.frame,
                                ow_c6=np.nan, bd_angle=np.nan, nac=False))
            continue
        nearest = np.argmin(dists_to_c6[mask])
        ow_pos  = w_pos[mask][nearest]
        ow_c6   = dists_to_c6[mask][nearest]
        bd      = angle_deg(ow_pos, c6_pos, o3_pos)
        nac = (ow_c6 <= NAC_DIST_MAX) and (BD_MIN <= bd <= BD_MAX)
        records.append(dict(rep=rep, frame=ts.frame,
                            ow_c6=ow_c6, bd_angle=bd, nac=nac))
    print(f"  rep{rep}: {n_no_water} frames with no water within {C6_WAT_CUTOFF} Å of C6")

df = pd.DataFrame(records)
df.to_csv(f'{OUTDIR}/nac_analysis.csv', index=False)

print("\n=== NAC Results ===")
for rep in [1, 2, 3]:
    r = df[df.rep == rep]
    if len(r) == 0: continue
    n_nac = r.nac.sum()
    f_nac = n_nac / len(r) * 100
    print(f"  rep{rep}: {n_nac}/{len(r)} NAC frames = {f_nac:.1f}%")

all_nac = df.nac.sum() / len(df) * 100 if len(df) > 0 else 0
print(f"  Overall f_NAC = {all_nac:.2f}%")

# Plot
fig, axes = plt.subplots(1, 2, figsize=(12, 4))
axes[0].hist(df.ow_c6.dropna(), bins=50, color='steelblue', alpha=0.7)
axes[0].axvline(NAC_DIST_MAX, color='red', ls='--', label=f'{NAC_DIST_MAX} Å cutoff')
axes[0].set_xlabel('O_w–C6 distance (Å)'); axes[0].set_ylabel('Frames')
axes[0].set_title('cp_d1_s3: Ow-C6 distribution')
axes[0].legend()

axes[1].hist(df.bd_angle.dropna(), bins=50, color='darkorange', alpha=0.7)
axes[1].axvline(BD_MIN, color='red', ls='--', label=f'{BD_MIN:.0f}°')
axes[1].axvline(BD_MAX, color='red', ls='--', label=f'{BD_MAX:.0f}°')
axes[1].set_xlabel('Bürgi-Dunitz angle (°)'); axes[1].set_ylabel('Frames')
axes[1].set_title('cp_d1_s3: BD angle distribution')
axes[1].legend()

plt.tight_layout()
plt.savefig(f'{OUTDIR}/nac_analysis.png', dpi=150)
print(f"\nPlot: {OUTDIR}/nac_analysis.png")
print(f"CSV:  {OUTDIR}/nac_analysis.csv")
