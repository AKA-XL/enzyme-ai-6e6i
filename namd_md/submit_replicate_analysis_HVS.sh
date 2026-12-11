#!/bin/bash
#SBATCH --job-name=rep_analysis_HVS
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/rep_analysis_HVS_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/rep_analysis_HVS_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --account=def-hpcg1830
#SBATCH --time=02:00:00

PYTHON=/global/software/python/anaconda3-2024.06-1/bin/python3
echo "Job started: $(date)"

$PYTHON - << 'PYEOF'
import warnings; warnings.filterwarnings('ignore')
import numpy as np
import pandas as pd
from pathlib import Path
import MDAnalysis as mda
from MDAnalysis.analysis.align import rotation_matrix
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde

# ─── Paths ────────────────────────────────────────────────────────────────────
SYSDIR     = Path('/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3')
OUTDIR     = SYSDIR / 'analysis'
OUTDIR.mkdir(exist_ok=True)
PSF        = str(SYSDIR / 'ionized.psf')
REPS       = ['rep1', 'rep2', 'rep3']
DCDS       = [str(SYSDIR / r / 'prod.dcd') for r in REPS]
PLATEAU_NS = 25.0

ZN_HIS     = [10, 36, 141, 188]
ZN_SEL     = 'resname ZN2 and name ZN'
HVS_SEL    = 'resname HVS'
HVS_O_ATOMS = ['O05', 'O07', 'O08', 'O11']

COLORS = {'rep1': '#4C72B0', 'rep2': '#DD8452', 'rep3': '#55A868'}
LIGHT  = {'rep1': '#8FADD0', 'rep2': '#EBB08A', 'rep3': '#8DCCA0'}

print('=== Setting up universes ===', flush=True)
universes = [mda.Universe(PSF, d) for d in DCDS]
for rep, u in zip(REPS, universes):
    u.trajectory[-1]
    print(f'  {rep}: {u.trajectory.n_frames} frames, last t={u.trajectory.time/1000:.2f} ns', flush=True)

def plateau_frames(u):
    return [i for i, ts in enumerate(u.trajectory) if ts.time/1000.0 >= PLATEAU_NS]
plat_idx = [plateau_frames(u) for u in universes]
print(f'Plateau frames per rep: {[len(p) for p in plat_idx]}', flush=True)

# Reference backbone for alignment (rep1, frame 0)
u_ref = mda.Universe(PSF, DCDS[0])
u_ref.trajectory[0]
ref_bb0 = u_ref.select_atoms('backbone').positions.copy()
ref_cen = ref_bb0.mean(0)
ref_bb0 -= ref_cen

# ─── Metric 1: Per-residue Cα RMSF with error bars ───────────────────────────
print('\n=== Metric 1: RMSF ===', flush=True)
all_rmsf = []

for rep, u, pidx in zip(REPS, universes, plat_idx):
    print(f'  {rep}: {len(pidx)} plateau frames...', flush=True)
    bb  = u.select_atoms('backbone')
    ca  = u.select_atoms('protein and name CA')

    frames_ca = []
    for fi in pidx:
        u.trajectory[fi]
        cen = bb.positions.mean(0)
        R, _ = rotation_matrix(bb.positions - cen, ref_bb0)
        frames_ca.append((R @ (ca.positions - cen).T).T + ref_cen)

    frames_ca = np.array(frames_ca)          # (n_plat, n_ca, 3)
    mean_pos  = frames_ca.mean(0)
    rmsf      = np.sqrt(((frames_ca - mean_pos)**2).sum(2).mean(0))
    all_rmsf.append(rmsf)
    print(f'    max RMSF={rmsf.max():.2f} Å', flush=True)

all_rmsf   = np.array(all_rmsf)
rmsf_mean  = all_rmsf.mean(0)
rmsf_std   = all_rmsf.std(0)

universes[0].trajectory[0]
resids = universes[0].select_atoms('protein and name CA').resids
df_rmsf = pd.DataFrame({'resid': resids, 'rmsf_rep1': all_rmsf[0],
                         'rmsf_rep2': all_rmsf[1], 'rmsf_rep3': all_rmsf[2],
                         'rmsf_mean': rmsf_mean, 'rmsf_std': rmsf_std})
df_rmsf.to_csv(OUTDIR / 'replicate_rmsf.csv', index=False)
print('  Saved replicate_rmsf.csv', flush=True)

# ─── Metric 2: Zn–substrate distance distributions ───────────────────────────
print('\n=== Metric 2: Zn–O distances ===', flush=True)
dist_rows = []

for rep, u in zip(REPS, universes):
    zn  = u.select_atoms(ZN_SEL)
    o05 = u.select_atoms(f'{HVS_SEL} and name O05')
    o07 = u.select_atoms(f'{HVS_SEL} and name O07')
    o08 = u.select_atoms(f'{HVS_SEL} and name O08')
    o11 = u.select_atoms(f'{HVS_SEL} and name O11')

    for ts in u.trajectory:
        zp  = zn.positions[0]
        box = ts.dimensions[:3]
        def d(ag):
            v = ag.positions[0] - zp
            v -= np.round(v / box) * box
            return float(np.linalg.norm(v))
        dist_rows.append({'rep': rep, 'frame': ts.frame, 't_ns': ts.time/1000.0,
                          'Zn_O05': d(o05), 'Zn_O07': d(o07),
                          'Zn_O08': d(o08), 'Zn_O11': d(o11)})
    print(f'  {rep}: {u.trajectory.n_frames} frames done', flush=True)

df_dist = pd.DataFrame(dist_rows)
df_dist.to_csv(OUTDIR / 'replicate_zn_distances.csv', index=False)
print('  Saved replicate_zn_distances.csv', flush=True)

# ─── Metric 3: H-bond occupancies (vectorized via pre-computed donor pairs) ───
print('\n=== Metric 3: H-bond occupancies ===', flush=True)

HBOND_HA   = 2.5    # H–acceptor cutoff (Å)
HBOND_DA   = 3.5    # donor–acceptor cutoff (Å)
HBOND_ANG  = 120.0  # D–H···A angle minimum (°)

def precompute_donor_pairs(u):
    """Return (donor_idx, H_idx) arrays for protein N-H/O-H + water O-H bonds."""
    donor_idx = []
    h_idx     = []
    for bond in u.bonds:
        a0, a1 = bond.atoms
        # Identify which atom is H and which is the heavy donor
        if a0.name.startswith('H') and not a1.name.startswith('H'):
            h, donor = a0, a1
        elif a1.name.startswith('H') and not a0.name.startswith('H'):
            h, donor = a1, a0
        else:
            continue
        # Only protein (N-H, O-H, S-H) and water (O-H)
        if donor.resname in ('TIP3',) or \
           (donor.mass > 1.5 and donor.resname not in ('HVS','ZN2','CLA','SOD')):
            donor_idx.append(donor.index)
            h_idx.append(h.index)
    return np.array(donor_idx, dtype=int), np.array(h_idx, dtype=int)

hbond_rows = []

for rep, u in zip(REPS, universes):
    print(f'  {rep}: building donor pairs...', flush=True)
    don_idx, h_idx = precompute_donor_pairs(u)
    print(f'    {len(don_idx)} donor–H pairs', flush=True)

    # Acceptor indices
    acc_idx = {name: u.select_atoms(f'{HVS_SEL} and name {name}').indices[0]
               for name in HVS_O_ATOMS}

    occ = {name: 0 for name in HVS_O_ATOMS}
    n_frames = 0

    for ts in u.trajectory:
        n_frames += 1
        pos = u.atoms.positions
        box = ts.dimensions[:3]

        don_pos = pos[don_idx]   # (N, 3)
        h_pos   = pos[h_idx]     # (N, 3)

        for oname, aidx in acc_idx.items():
            acc_pos = pos[aidx]

            # H–acceptor vectors (PBC)
            ha = acc_pos - h_pos
            ha -= np.round(ha / box) * box
            ha_dist = np.linalg.norm(ha, axis=1)

            # Filter by H–A cutoff
            mask = ha_dist < HBOND_HA
            if not mask.any():
                continue

            dm = don_pos[mask]
            hm = h_pos[mask]
            ham = ha[mask]
            ha_distm = ha_dist[mask]

            # D–A distances (PBC)
            da = acc_pos - dm
            da -= np.round(da / box) * box
            da_dist = np.linalg.norm(da, axis=1)
            mask2 = da_dist < HBOND_DA

            if not mask2.any():
                continue

            # D–H–A angles
            dh = hm[mask2] - dm[mask2]
            dh_norm = np.linalg.norm(dh, axis=1, keepdims=True) + 1e-10
            ha_norm = ha_distm[mask2, np.newaxis]
            cos_ang = (-ham[mask2] * dh).sum(1) / (ha_norm.ravel() * dh_norm.ravel())
            angles  = np.degrees(np.arccos(np.clip(cos_ang, -1, 1)))

            if (angles >= HBOND_ANG).any():
                occ[oname] += 1

        if n_frames % 200 == 0:
            print(f'    {n_frames} frames processed', flush=True)

    for oname in HVS_O_ATOMS:
        hbond_rows.append({
            'rep': rep, 'acceptor': oname,
            'n_frames': n_frames, 'n_hbond': occ[oname],
            'occupancy': occ[oname] / n_frames * 100.0,
        })
    print(f'  {rep}: done — '
          + ', '.join(f'{o}={occ[o]/n_frames*100:.1f}%' for o in HVS_O_ATOMS), flush=True)

df_hbond = pd.DataFrame(hbond_rows)
df_hbond.to_csv(OUTDIR / 'replicate_hbond.csv', index=False)
print('  Saved replicate_hbond.csv', flush=True)

# ─── Metric 4: NAC population ─────────────────────────────────────────────────
print('\n=== Metric 4: NAC population ===', flush=True)

# NAC definition for MBL β-lactam hydrolysis:
#   1. A Zn-activated water (OH2 within 2.8 Å of Zn) is within 3.5 Å of C06 (scissile carbonyl C)
#   2. The attack angle water_O–C06–O05 (Bürgi–Dunitz) is 90–130°
# Bidentate bonus: O05 within 2.5 Å of Zn (native catalytic mode).

NAC_WAT_ZN  = 2.8   # Å — water classified as Zn-activated
NAC_WAT_C06 = 3.5   # Å — nucleophile proximity to electrophile
NAC_ANG_LO  = 90.0
NAC_ANG_HI  = 130.0
BIDENT_CUT  = 2.5

nac_rows = []

for rep, u in zip(REPS, universes):
    zn  = u.select_atoms(ZN_SEL)
    c06 = u.select_atoms(f'{HVS_SEL} and name C06')
    o05 = u.select_atoms(f'{HVS_SEL} and name O05')
    wat = u.select_atoms('resname TIP3 and name OH2')

    n_nac = 0; n_bident = 0; n_frames = 0

    for ts in u.trajectory:
        n_frames += 1
        box  = ts.dimensions[:3]
        zp   = zn.positions[0]
        c06p = c06.positions[0]
        o05p = o05.positions[0]

        # Bidentate check
        d_o05 = np.linalg.norm(o05p - zp)
        if d_o05 < BIDENT_CUT:
            n_bident += 1

        # Zn-activated waters
        dw = wat.positions - zp
        dw -= np.round(dw / box) * box
        zn_d = np.linalg.norm(dw, axis=1)
        zn_bound = wat.positions[zn_d < NAC_WAT_ZN]

        if len(zn_bound) == 0:
            continue

        # Water-O to C06 distance (PBC)
        wc06 = c06p - zn_bound
        wc06 -= np.round(wc06 / box) * box
        wc06_d = np.linalg.norm(wc06, axis=1)
        close  = zn_bound[wc06_d < NAC_WAT_C06]

        if len(close) == 0:
            continue

        # Bürgi–Dunitz angle: water_O – C06 – O05
        c06_w   = close - c06p                                 # (n,3) vectors C06→wat
        c06_o05 = o05p  - c06p                                 # (3,) vector C06→O05
        c06_o05_n = c06_o05 / (np.linalg.norm(c06_o05) + 1e-10)
        norms = np.linalg.norm(c06_w, axis=1, keepdims=True) + 1e-10
        cos   = (c06_w / norms) @ c06_o05_n
        angles = np.degrees(np.arccos(np.clip(cos, -1, 1)))

        if ((angles >= NAC_ANG_LO) & (angles <= NAC_ANG_HI)).any():
            n_nac += 1

    nac_rows.append({'rep': rep, 'n_frames': n_frames,
                     'n_nac': n_nac, 'nac_pct': n_nac / n_frames * 100.0,
                     'n_bidentate': n_bident, 'bidentate_pct': n_bident / n_frames * 100.0})
    print(f'  {rep}: NAC={n_nac/n_frames*100:.2f}%  bidentate={n_bident/n_frames*100:.2f}%', flush=True)

df_nac = pd.DataFrame(nac_rows)
df_nac.to_csv(OUTDIR / 'replicate_nac.csv', index=False)
print('  Saved replicate_nac.csv', flush=True)

# ─── Plots ────────────────────────────────────────────────────────────────────
print('\n=== Plotting ===', flush=True)

# ── Fig 1: RMSF ───────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(12, 4))
ax.fill_between(resids, rmsf_mean - rmsf_std, rmsf_mean + rmsf_std,
                alpha=0.25, color='#4C72B0', label='Mean ± 1 SD')
ax.plot(resids, rmsf_mean, color='#4C72B0', lw=1.8, label='Mean RMSF')
for i, (rep, col) in enumerate(COLORS.items()):
    ax.plot(resids, all_rmsf[i], lw=0.8, alpha=0.5, color=col, label=rep)
for rid in ZN_HIS:
    ax.axvline(rid, color='#C44E52', lw=0.8, ls='--', alpha=0.5)
ax.axvline(ZN_HIS[0], color='#C44E52', lw=0.8, ls='--', alpha=0.5,
           label=f'Zn-His ({ZN_HIS})')
ax.set_xlabel('Residue', fontsize=12)
ax.set_ylabel('RMSF (Å)', fontsize=12)
ax.set_title('Per-residue Cα RMSF — HVS T100_d0_s3 (3 replicates, t≥25 ns)', fontsize=12)
ax.legend(fontsize=9, ncol=3, framealpha=0.7)
ax.set_xlim(resids[0], resids[-1])
ax.set_ylim(bottom=0)
fig.tight_layout()
fig.savefig(OUTDIR / 'replicate_rmsf.png', dpi=150)
plt.close()
print('  Saved replicate_rmsf.png', flush=True)

# ── Fig 2: Zn–O distance distributions ───────────────────────────────────────
dist_meta = {
    'Zn_O05': 'Zn–O05  (α-keto carbonyl)',
    'Zn_O07': 'Zn–O07  (carboxylate)',
    'Zn_O08': 'Zn–O08  (carboxylate)',
    'Zn_O11': 'Zn–O11  (C10-OH)',
}
fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharey=False)
for ax, (col, label) in zip(axes.flat, dist_meta.items()):
    for rep, c in COLORS.items():
        vals = df_dist[df_dist['rep'] == rep][col].values
        xs   = np.linspace(1.5, min(vals.max(), 12), 400)
        kde  = gaussian_kde(vals, bw_method='silverman')
        ax.fill_between(xs, kde(xs), alpha=0.25, color=c)
        ax.plot(xs, kde(xs), lw=1.8, color=c, label=rep)
    ax.axvline(2.5, color='#555', ls='--', lw=0.9, label='2.5 Å')
    ax.set_xlabel('Distance (Å)', fontsize=11)
    ax.set_ylabel('Density', fontsize=11)
    ax.set_title(label, fontsize=11)
    ax.legend(fontsize=8)
    ax.set_xlim(1.5, 10)
fig.suptitle('Zn–substrate O distance distributions — HVS T100_d0_s3 (all frames, 3 reps)',
             fontsize=12, y=1.01)
fig.tight_layout()
fig.savefig(OUTDIR / 'replicate_zn_distances.png', dpi=150, bbox_inches='tight')
plt.close()
print('  Saved replicate_zn_distances.png', flush=True)

# ── Fig 3: H-bond occupancy ───────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(8, 5))
occ_by_atom = {name: df_hbond[df_hbond['acceptor']==name]['occupancy'].tolist()
               for name in HVS_O_ATOMS}
x = np.arange(len(HVS_O_ATOMS))
w = 0.22
for i, (rep, col) in enumerate(COLORS.items()):
    vals = [occ_by_atom[o][i] for o in HVS_O_ATOMS]
    ax.bar(x + i*w, vals, w, label=rep, color=col, alpha=0.85, edgecolor='white')
means = [np.mean(occ_by_atom[o]) for o in HVS_O_ATOMS]
stds  = [np.std(occ_by_atom[o])  for o in HVS_O_ATOMS]
ax.errorbar(x + w, means, yerr=stds, fmt='none', color='k', capsize=5, lw=1.5, zorder=5)
xlabels = ['O05\n(α-keto)', 'O07\n(COO⁻)', 'O08\n(COO⁻)', 'O11\n(C10-OH)']
ax.set_xticks(x + w); ax.set_xticklabels(xlabels, fontsize=10)
ax.set_ylabel('H-bond occupancy (%)', fontsize=12)
ax.set_title('H-bond occupancy to HVS oxygens — T100_d0_s3 (3 replicates)', fontsize=12)
ax.legend(fontsize=10); ax.set_ylim(0, 110)
ax.axhline(50, color='gray', ls=':', lw=0.8)
fig.tight_layout()
fig.savefig(OUTDIR / 'replicate_hbond.png', dpi=150)
plt.close()
print('  Saved replicate_hbond.png', flush=True)

# ── Fig 4: NAC + bidentate ────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(7, 5))
cats = ['NAC\n(Zn-H₂O→C06)', 'Bidentate\n(O05→Zn)']
rep_vals = {}
for rep in REPS:
    row = df_nac[df_nac['rep']==rep].iloc[0]
    rep_vals[rep] = [row['nac_pct'], row['bidentate_pct']]
x = np.arange(len(cats))
w = 0.25
for i, (rep, col) in enumerate(COLORS.items()):
    ax.bar(x + i*w, rep_vals[rep], w, label=rep, color=col, alpha=0.85, edgecolor='white')
for j in range(len(cats)):
    vs = [rep_vals[r][j] for r in REPS]
    ax.errorbar(j + w, np.mean(vs), yerr=np.std(vs),
                fmt='none', color='k', capsize=5, lw=1.5, zorder=5)
ax.set_xticks(x + w); ax.set_xticklabels(cats, fontsize=10)
ax.set_ylabel('% of frames', fontsize=12)
ax.set_title('NAC & bidentate coordination — HVS T100_d0_s3 (3 replicates)', fontsize=12)
ax.legend(fontsize=10)
ymax = max(v for rv in rep_vals.values() for v in rv)
ax.set_ylim(0, max(ymax * 1.35, 5))
fig.tight_layout()
fig.savefig(OUTDIR / 'replicate_nac.png', dpi=150)
plt.close()
print('  Saved replicate_nac.png', flush=True)

# ─── Summary ──────────────────────────────────────────────────────────────────
print('\n' + '='*60)
print('SUMMARY — HVS T100_d0_s3 (3 replicates)')
print('='*60)

print(f'\nRMSF (plateau, t≥25 ns):')
print(f'  Mean across residues: {rmsf_mean.mean():.3f} ± {rmsf_std.mean():.3f} Å')
print(f'  Max RMSF at resid {resids[rmsf_mean.argmax()]}: {rmsf_mean.max():.2f} Å')

print(f'\nZn–O distances (all frames, pooled):')
for col in dist_meta:
    v = df_dist[col].values
    print(f'  {col}: {v.mean():.2f} ± {v.std():.2f} Å  (min={v.min():.2f} max={v.max():.2f})')

print(f'\nH-bond occupancy (mean ± SD across reps):')
for o in HVS_O_ATOMS:
    m = np.mean(occ_by_atom[o]); s = np.std(occ_by_atom[o])
    print(f'  {o}: {m:.1f} ± {s:.1f} %')

print(f'\nNAC (mean ± SD): {df_nac["nac_pct"].mean():.2f} ± {df_nac["nac_pct"].std():.2f} %')
print(f'Bidentate (mean ± SD): {df_nac["bidentate_pct"].mean():.2f} ± {df_nac["bidentate_pct"].std():.2f} %')

print(f'\nOutputs in: {OUTDIR}')
print('Done.', flush=True)
PYEOF

echo ""
echo "Job finished: $(date)"
