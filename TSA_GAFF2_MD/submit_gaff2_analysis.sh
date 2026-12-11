#!/bin/bash
#SBATCH --job-name=gaff2_analysis_TSA
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/gaff2_analysis_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/gaff2_analysis_%j.err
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
SYSDIR     = Path('/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3')
OUTDIR     = SYSDIR / 'analysis'
OUTDIR.mkdir(exist_ok=True)
PRMTOP     = '/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_gaff2/system.prmtop'
REPS       = ['rep1', 'rep2', 'rep3']
DCDS       = [str(SYSDIR / r / 'prod.dcd') for r in REPS]
PLATEAU_NS = 25.0

ZN_HIS     = [36, 141, 188]   # three Zn-coordinating His (NE2 ~2.1 Å from Zn)

# AMBER residue/atom names (tleap renames TSA oxygens sequentially):
#   O2 = O05 (α-keto O)      O  = O07 (carboxylate O1)
#   O1 = O08 (carboxylate O2) O3 = O11 (gem-diol OH1)   O4 = O12 (gem-diol OH2)
ZN_SEL     = 'resname ZN and name ZN'
LIG_SEL    = 'resname TSA'
LIG_O_ATOMS = ['O2', 'O', 'O1', 'O3', 'O4']          # AMBER names
LIG_O_LABEL = {                                         # human-readable
    'O2': 'O05 (α-keto)',
    'O':  'O07 (COO⁻)',
    'O1': 'O08 (COO⁻)',
    'O3': 'O11 (gem-diol)',
    'O4': 'O12 (gem-diol)',
}

COLORS = {'rep1': '#4C72B0', 'rep2': '#DD8452', 'rep3': '#55A868'}

print('=== Setting up universes ===', flush=True)
universes = [mda.Universe(PRMTOP, d) for d in DCDS]
for rep, u in zip(REPS, universes):
    u.trajectory[-1]
    print(f'  {rep}: {u.trajectory.n_frames} frames, last t={u.trajectory.time/1000:.2f} ns', flush=True)

def plateau_frames(u):
    return [i for i, ts in enumerate(u.trajectory) if ts.time/1000.0 >= PLATEAU_NS]
plat_idx = [plateau_frames(u) for u in universes]
print(f'Plateau frames per rep: {[len(p) for p in plat_idx]}', flush=True)

# Reference backbone (rep1 frame 0)
u_ref = mda.Universe(PRMTOP, DCDS[0])
u_ref.trajectory[0]
ref_bb0 = u_ref.select_atoms('backbone').positions.copy()
ref_cen = ref_bb0.mean(0)
ref_bb0 -= ref_cen

# ─── Metric 1: Per-residue Cα RMSF with error bars ───────────────────────────
print('\n=== Metric 1: RMSF ===', flush=True)
all_rmsf = []

for rep, u, pidx in zip(REPS, universes, plat_idx):
    print(f'  {rep}: {len(pidx)} plateau frames...', flush=True)
    bb = u.select_atoms('backbone')
    ca = u.select_atoms('protein and name CA')

    frames_ca = []
    for fi in pidx:
        u.trajectory[fi]
        cen = bb.positions.mean(0)
        R, _ = rotation_matrix(bb.positions - cen, ref_bb0)
        frames_ca.append((R @ (ca.positions - cen).T).T + ref_cen)

    frames_ca = np.array(frames_ca)
    mean_pos  = frames_ca.mean(0)
    rmsf      = np.sqrt(((frames_ca - mean_pos)**2).sum(2).mean(0))
    all_rmsf.append(rmsf)
    print(f'    max RMSF={rmsf.max():.2f} Å', flush=True)

all_rmsf  = np.array(all_rmsf)
rmsf_mean = all_rmsf.mean(0)
rmsf_std  = all_rmsf.std(0)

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
    sels = {o: u.select_atoms(f'{LIG_SEL} and name {o}') for o in LIG_O_ATOMS}
    zn   = u.select_atoms(ZN_SEL)

    for ts in u.trajectory:
        zp  = zn.positions[0]
        box = ts.dimensions[:3]
        row = {'rep': rep, 'frame': ts.frame, 't_ns': ts.time/1000.0}
        for o, ag in sels.items():
            v = ag.positions[0] - zp
            v -= np.round(v / box) * box
            row[f'Zn_{o}'] = float(np.linalg.norm(v))
        dist_rows.append(row)
    print(f'  {rep}: {u.trajectory.n_frames} frames done', flush=True)

df_dist = pd.DataFrame(dist_rows)
df_dist.to_csv(OUTDIR / 'replicate_zn_distances.csv', index=False)
print('  Saved replicate_zn_distances.csv', flush=True)

# ─── Metric 3: H-bond occupancies ────────────────────────────────────────────
print('\n=== Metric 3: H-bond occupancies ===', flush=True)

HBOND_HA  = 2.5
HBOND_DA  = 3.5
HBOND_ANG = 120.0

def precompute_donor_pairs(u):
    donor_idx, h_idx = [], []
    # AMBER residue names: water=WAT, Zn=ZN, Cl-=Cl-, Na+=Na+
    EXCLUDE_RES = {'TSA', 'ZN', 'Cl-', 'Na+'}
    WATER_RES   = {'WAT', 'TIP3'}
    for bond in u.bonds:
        a0, a1 = bond.atoms
        if   a0.name.startswith('H') and not a1.name.startswith('H'):
            h, donor = a0, a1
        elif a1.name.startswith('H') and not a0.name.startswith('H'):
            h, donor = a1, a0
        else:
            continue
        if donor.resname in WATER_RES or \
           (donor.mass > 1.5 and donor.resname not in EXCLUDE_RES):
            donor_idx.append(donor.index)
            h_idx.append(h.index)
    return np.array(donor_idx, dtype=int), np.array(h_idx, dtype=int)

hbond_rows = []

for rep, u in zip(REPS, universes):
    print(f'  {rep}: building donor pairs...', flush=True)
    don_idx, h_idx = precompute_donor_pairs(u)
    print(f'    {len(don_idx)} donor–H pairs', flush=True)

    acc_idx = {o: u.select_atoms(f'{LIG_SEL} and name {o}').indices[0]
               for o in LIG_O_ATOMS}

    occ = {o: 0 for o in LIG_O_ATOMS}
    n_frames = 0

    for ts in u.trajectory:
        n_frames += 1
        pos = u.atoms.positions
        box = ts.dimensions[:3]
        don_pos = pos[don_idx]
        h_pos   = pos[h_idx]

        for oname, aidx in acc_idx.items():
            acc_pos = pos[aidx]
            ha = acc_pos - h_pos
            ha -= np.round(ha / box) * box
            ha_dist = np.linalg.norm(ha, axis=1)

            mask = ha_dist < HBOND_HA
            if not mask.any():
                continue

            da = acc_pos - don_pos[mask]
            da -= np.round(da / box) * box
            mask2 = np.linalg.norm(da, axis=1) < HBOND_DA
            if not mask2.any():
                continue

            dh = h_pos[mask][mask2] - don_pos[mask][mask2]
            ha_m = ha[mask][mask2]
            ha_d = ha_dist[mask][mask2]
            dh_n = np.linalg.norm(dh, axis=1, keepdims=True) + 1e-10
            cos  = (-ha_m * dh).sum(1) / (ha_d * dh_n.ravel())
            if (np.degrees(np.arccos(np.clip(cos, -1, 1))) >= HBOND_ANG).any():
                occ[oname] += 1

        if n_frames % 200 == 0:
            print(f'    {n_frames} frames processed', flush=True)

    for oname in LIG_O_ATOMS:
        hbond_rows.append({'rep': rep, 'acceptor': oname,
                           'acceptor_label': LIG_O_LABEL[oname],
                           'n_frames': n_frames, 'n_hbond': occ[oname],
                           'occupancy': occ[oname] / n_frames * 100.0})
    print(f'  {rep}: ' + ', '.join(f'{o}={occ[o]/n_frames*100:.1f}%' for o in LIG_O_ATOMS),
          flush=True)

df_hbond = pd.DataFrame(hbond_rows)
df_hbond.to_csv(OUTDIR / 'replicate_hbond.csv', index=False)
print('  Saved replicate_hbond.csv', flush=True)

# ─── Metric 4: Bidentate coordination population ─────────────────────────────
print('\n=== Metric 4: Bidentate coordination population ===', flush=True)

COORD_CUT   = 2.5   # Å — Zn coordination cutoff (O2/O/O1)
GEMDIOL_CUT = 2.8   # Å — gem-diol OH coordination (O3/O4)

nac_rows = []

for rep, u in zip(REPS, universes):
    zn  = u.select_atoms(ZN_SEL)
    o_keto = u.select_atoms(f'{LIG_SEL} and name O2')   # O05 equivalent
    o_coo1 = u.select_atoms(f'{LIG_SEL} and name O')    # O07 equivalent
    o_coo2 = u.select_atoms(f'{LIG_SEL} and name O1')   # O08 equivalent
    o_gd1  = u.select_atoms(f'{LIG_SEL} and name O3')   # O11 equivalent
    o_gd2  = u.select_atoms(f'{LIG_SEL} and name O4')   # O12 equivalent

    n_bident = 0
    n_oketo = 0; n_ocoo1 = 0; n_ocoo2 = 0
    n_ogd1 = 0; n_ogd2 = 0; n_gemdiol = 0
    n_frames = 0

    for ts in u.trajectory:
        n_frames += 1
        zp  = zn.positions[0]
        box = ts.dimensions[:3]

        def znd(ag):
            v = ag.positions[0] - zp
            v -= np.round(v / box) * box
            return float(np.linalg.norm(v))

        dk = znd(o_keto); d1 = znd(o_coo1); d2 = znd(o_coo2)
        dg1 = znd(o_gd1); dg2 = znd(o_gd2)

        if dk  < COORD_CUT:   n_oketo  += 1
        if d1  < COORD_CUT:   n_ocoo1  += 1
        if d2  < COORD_CUT:   n_ocoo2  += 1
        if dg1 < GEMDIOL_CUT: n_ogd1   += 1
        if dg2 < GEMDIOL_CUT: n_ogd2   += 1
        if dg1 < GEMDIOL_CUT or dg2 < GEMDIOL_CUT: n_gemdiol += 1

        if dk < COORD_CUT and (d1 < COORD_CUT or d2 < COORD_CUT):
            n_bident += 1

    nac_rows.append({
        'rep': rep, 'n_frames': n_frames,
        'n_bidentate': n_bident, 'bidentate_pct': n_bident / n_frames * 100.0,
        'n_O05': n_oketo, 'O05_pct': n_oketo / n_frames * 100.0,
        'n_O07': n_ocoo1, 'O07_pct': n_ocoo1 / n_frames * 100.0,
        'n_O08': n_ocoo2, 'O08_pct': n_ocoo2 / n_frames * 100.0,
        'n_gemdiol_coord': n_gemdiol, 'gemdiol_coord_pct': n_gemdiol / n_frames * 100.0,
    })
    print(f'  {rep}: bidentate={n_bident/n_frames*100:.1f}%  '
          f'O05(O2)={n_oketo/n_frames*100:.1f}%  O07(O)={n_ocoo1/n_frames*100:.1f}%  '
          f'O08(O1)={n_ocoo2/n_frames*100:.1f}%  gem-diol-coord={n_gemdiol/n_frames*100:.1f}%',
          flush=True)

df_nac = pd.DataFrame(nac_rows)
df_nac.to_csv(OUTDIR / 'replicate_bidentate.csv', index=False)
print('  Saved replicate_bidentate.csv', flush=True)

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
ax.set_title('Per-residue Cα RMSF — GAFF2 TSA T100_d0_s3 (3 replicates, t≥25 ns)', fontsize=12)
ax.legend(fontsize=9, ncol=3, framealpha=0.7)
ax.set_xlim(resids[0], resids[-1])
ax.set_ylim(bottom=0)
fig.tight_layout()
fig.savefig(OUTDIR / 'replicate_rmsf.png', dpi=150)
plt.close()
print('  Saved replicate_rmsf.png', flush=True)

# ── Fig 2: Zn–O distance distributions ───────────────────────────────────────
dist_meta = {
    'Zn_O2': 'Zn–O2/O05  (α-keto carbonyl)',
    'Zn_O':  'Zn–O/O07   (carboxylate)',
    'Zn_O1': 'Zn–O1/O08  (carboxylate)',
    'Zn_O3': 'Zn–O3/O11  (gem-diol OH)',
    'Zn_O4': 'Zn–O4/O12  (gem-diol OH)',
}
fig, axes = plt.subplots(2, 3, figsize=(15, 8), sharey=False)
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
axes.flat[-1].set_visible(False)
fig.suptitle('Zn–TSA distance distributions — GAFF2 T100_d0_s3 (all frames, 3 reps)',
             fontsize=12, y=1.01)
fig.tight_layout()
fig.savefig(OUTDIR / 'replicate_zn_distances.png', dpi=150, bbox_inches='tight')
plt.close()
print('  Saved replicate_zn_distances.png', flush=True)

# ── Fig 3: H-bond occupancy ───────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(10, 5))
occ_by_atom = {o: df_hbond[df_hbond['acceptor']==o]['occupancy'].tolist()
               for o in LIG_O_ATOMS}
x = np.arange(len(LIG_O_ATOMS))
w = 0.22
for i, (rep, col) in enumerate(COLORS.items()):
    vals = [occ_by_atom[o][i] for o in LIG_O_ATOMS]
    ax.bar(x + i*w, vals, w, label=rep, color=col, alpha=0.85, edgecolor='white')
means = [np.mean(occ_by_atom[o]) for o in LIG_O_ATOMS]
stds  = [np.std(occ_by_atom[o])  for o in LIG_O_ATOMS]
ax.errorbar(x + w, means, yerr=stds, fmt='none', color='k', capsize=5, lw=1.5, zorder=5)
xlabels = [LIG_O_LABEL[o].replace(' ', '\n', 1) for o in LIG_O_ATOMS]
ax.set_xticks(x + w); ax.set_xticklabels(xlabels, fontsize=9)
ax.set_ylabel('H-bond occupancy (%)', fontsize=12)
ax.set_title('H-bond occupancy to TSA oxygens — GAFF2 T100_d0_s3 (3 replicates)', fontsize=12)
ax.legend(fontsize=10); ax.set_ylim(0, 110)
ax.axhline(50, color='gray', ls=':', lw=0.8)
fig.tight_layout()
fig.savefig(OUTDIR / 'replicate_hbond.png', dpi=150)
plt.close()
print('  Saved replicate_hbond.png', flush=True)

# ── Fig 4: Bidentate coordination population ──────────────────────────────────
fig, ax = plt.subplots(figsize=(9, 5))
cats = ['Bidentate\n(O05+O07/O08)', 'O05\nonly', 'O07\nonly', 'O08\nonly', 'Gem-diol\nO11/O12 coord']
rep_vals = {}
for rep in REPS:
    row = df_nac[df_nac['rep']==rep].iloc[0]
    rep_vals[rep] = [row['bidentate_pct'], row['O05_pct'],
                     row['O07_pct'], row['O08_pct'], row['gemdiol_coord_pct']]
x = np.arange(len(cats))
w = 0.25
for i, (rep, col) in enumerate(COLORS.items()):
    ax.bar(x + i*w, rep_vals[rep], w, label=rep, color=col, alpha=0.85, edgecolor='white')
for j in range(len(cats)):
    vs = [rep_vals[r][j] for r in REPS]
    ax.errorbar(j + w, np.mean(vs), yerr=np.std(vs),
                fmt='none', color='k', capsize=5, lw=1.5, zorder=5)
ax.set_xticks(x + w); ax.set_xticklabels(cats, fontsize=9)
ax.set_ylabel('% of frames', fontsize=12)
ax.set_title('Zn coordination modes — GAFF2 TSA T100_d0_s3 (3 replicates)', fontsize=12)
ax.legend(fontsize=10)
ymax = max(v for rv in rep_vals.values() for v in rv)
ax.set_ylim(0, max(ymax * 1.35, 10))
fig.tight_layout()
fig.savefig(OUTDIR / 'replicate_bidentate.png', dpi=150)
plt.close()
print('  Saved replicate_bidentate.png', flush=True)

# ─── Summary ──────────────────────────────────────────────────────────────────
print('\n' + '='*60)
print('SUMMARY — GAFF2 TSA T100_d0_s3 (3 replicates)')
print('='*60)

print(f'\nRMSF (plateau, t≥25 ns):')
print(f'  Mean: {rmsf_mean.mean():.3f} ± {rmsf_std.mean():.3f} Å')
print(f'  Max RMSF at resid {resids[rmsf_mean.argmax()]}: {rmsf_mean.max():.2f} Å')

print(f'\nZn–O distances (all frames, pooled):')
for col, label in dist_meta.items():
    v = df_dist[col].values
    print(f'  {label}: {v.mean():.2f} ± {v.std():.2f} Å  (min={v.min():.2f} max={v.max():.2f})')

print(f'\nH-bond occupancy (mean ± SD):')
for o in LIG_O_ATOMS:
    m = np.mean(occ_by_atom[o]); s = np.std(occ_by_atom[o])
    print(f'  {LIG_O_LABEL[o]}: {m:.1f} ± {s:.1f} %')

print(f'\nCoordination modes (mean ± SD):')
for key, label in [('bidentate_pct','Bidentate (O05+O07/O08)'),
                   ('O05_pct','O05/O2 coord'),('O07_pct','O07/O coord'),
                   ('O08_pct','O08/O1 coord'),('gemdiol_coord_pct','Gem-diol O11/O12 coord')]:
    vs = df_nac[key].values
    print(f'  {label}: {vs.mean():.1f} ± {vs.std():.1f} %')

print(f'\nOutputs in: {OUTDIR}')
print('Done.', flush=True)
PYEOF

echo ""
echo "Job finished: $(date)"
