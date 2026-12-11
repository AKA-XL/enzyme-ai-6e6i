#!/usr/bin/env python3
"""
TSA MD Analysis — T100_d0_s3
Generates publication-ready RMSD, RMSF, and Zn-distance plots + CSVs.

Usage: python3 analyze_T100_d0_s3.py
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from matplotlib import cm
from matplotlib.colors import Normalize
from pathlib import Path
import csv

# ── Paths ──────────────────────────────────────────────────────────────────────
NAMD_SYS = Path('/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_tsa')
OUT      = Path('/global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/analysis')
OUT.mkdir(parents=True, exist_ok=True)

PSF = NAMD_SYS / 'ionized.psf'
DCD = NAMD_SYS / 'prod.dcd'
COLVAR = NAMD_SYS / 'prod.colvars.traj'

DESIGN = 'T100_d0_s3'
ZN_HIS_RESIDS = {36, 141, 188}
ACT_SITE_RESIDS = {62, 175, 11, 93, 69, 165, 142}
EQUIL_NS = 5.0          # first N ns treated as equilibration
PLATEAU_FRAC = 0.1      # plateau starts at this fraction of trajectory

# ── Plot style (matching cp_d0_s3 reference) ───────────────────────────────────
BG      = '#f5f8fc'
GRID    = '#dde5f0'
INK     = '#0d1b2a'
INK2    = '#475c74'
INK3    = '#8898aa'
BLUE    = '#1a56db'
BLUE_LT = '#93c5fd'
GREEN   = '#059669'
GRN_LT  = '#6ee7b7'
ORANGE  = '#d97706'
RED     = '#c0392b'
AMBER   = '#f59e0b'

plt.rcParams.update({
    'font.family':      'sans-serif',
    'font.size':        10,
    'axes.facecolor':   'white',
    'figure.facecolor': BG,
    'axes.spines.top':  False,
    'axes.spines.right':False,
    'axes.edgecolor':   GRID,
    'xtick.color':      INK3,
    'ytick.color':      INK3,
    'axes.labelcolor':  INK2,
    'axes.grid':        True,
    'axes.grid.axis':   'y',
    'grid.color':       GRID,
    'grid.linewidth':   0.7,
    'legend.frameon':   True,
    'legend.framealpha':0.92,
    'legend.edgecolor': GRID,
    'legend.fontsize':  9,
})

# ── Load trajectory ──────────────────────────────────────────────────────────
import MDAnalysis as mda
print('Loading trajectory...', flush=True)
u = mda.Universe(str(PSF), str(DCD))
N = u.trajectory.n_frames
print(f'  {N} frames', flush=True)

# ── 1. RMSD (backbone + TSA, Kabsch-aligned) ─────────────────────────────────
print('Computing RMSD...', flush=True)
u.trajectory[0]
ref_bb   = u.select_atoms('backbone').positions.copy()
ref_tsa  = u.select_atoms('resname TSA and not name H*').positions.copy()
zn0      = u.select_atoms('resname ZN2 and name ZN').positions[0].copy()
ref_tsa_c = ref_tsa - zn0

times=[]; bb_rmsd=[]; tsa_rmsd=[]
for ts in u.trajectory:
    bb  = u.select_atoms('backbone')
    tsa = u.select_atoms('resname TSA and not name H*')
    zn  = u.select_atoms('resname ZN2 and name ZN')
    # backbone Kabsch RMSD relative to frame 0
    H = (bb.positions - bb.positions.mean(0)).T @ (ref_bb - ref_bb.mean(0))
    U,_,Vt = np.linalg.svd(H)
    if np.linalg.det(Vt.T @ U.T) < 0: Vt[-1] *= -1
    R = Vt.T @ U.T
    d = (R @ (bb.positions - bb.positions.mean(0)).T).T - (ref_bb - ref_bb.mean(0))
    bb_rmsd.append(float(np.sqrt((d**2).sum(1).mean())))
    # TSA Zn-centered RMSD relative to frame 0
    box = ts.dimensions
    dt = tsa.positions - zn.positions[0]
    dt -= np.round(dt / box[:3]) * box[:3]
    H2 = dt.T @ ref_tsa_c; U2,_,Vt2 = np.linalg.svd(H2)
    if np.linalg.det(Vt2.T @ U2.T) < 0: Vt2[-1] *= -1
    R2 = Vt2.T @ U2.T
    d2 = (R2 @ dt.T).T - ref_tsa_c
    tsa_rmsd.append(float(np.sqrt((d2**2).sum(1).mean())))
    times.append(float(ts.time / 1000.0))

times    = np.array(times)
bb_rmsd  = np.array(bb_rmsd)
tsa_rmsd = np.array(tsa_rmsd)

# Save RMSD CSV
rmsd_df = pd.DataFrame({
    'frame': np.arange(N),
    'time_ns': times,
    'bb_rmsd_A': bb_rmsd,
    'tsa_rmsd_A': tsa_rmsd,
})
rmsd_df.to_csv(OUT / 'rmsd.csv', index=False)
print(f'  BB: {bb_rmsd.mean():.2f}±{bb_rmsd.std():.2f}  TSA: {tsa_rmsd.mean():.2f}±{tsa_rmsd.std():.2f}', flush=True)

# ── 2. RMSF (backbone-aligned) ───────────────────────────────────────────────
print('Computing RMSF...', flush=True)
u.trajectory[0]
ref_bb2  = u.select_atoms('backbone').positions.copy()
ca_sel   = u.select_atoms('name CA')
n_res    = ca_sel.n_atoms
ca_sum   = np.zeros((n_res, 3))
ca_sum2  = np.zeros(n_res)
for ts in u.trajectory:
    bb  = u.select_atoms('backbone')
    H   = (bb.positions - bb.positions.mean(0)).T @ (ref_bb2 - ref_bb2.mean(0))
    U,_,Vt = np.linalg.svd(H)
    if np.linalg.det(Vt.T @ U.T) < 0: Vt[-1] *= -1
    R   = Vt.T @ U.T
    ca  = u.select_atoms('name CA')
    pa  = (R @ (ca.positions - bb.positions.mean(0)).T).T + ref_bb2.mean(0)
    ca_sum  += pa
    ca_sum2 += (pa**2).sum(1)
ca_mean = ca_sum / N
rmsf    = np.sqrt(np.maximum(ca_sum2 / N - (ca_mean**2).sum(1), 0))
resids   = u.select_atoms('name CA').resids
resnames = [str(r.resname) for r in u.select_atoms('name CA').residues]

rmsf_df = pd.DataFrame({
    'resid':   resids,
    'resname': resnames,
    'segname': 'PROT',
    'rmsf_A':  rmsf,
})
rmsf_df.to_csv(OUT / 'rmsf.csv', index=False)
print(f'  RMSF: {rmsf.mean():.2f}±{rmsf.std():.2f}  max={rmsf.max():.2f} at res {resids[rmsf.argmax()]}', flush=True)

# ── 3. Colvar distances ──────────────────────────────────────────────────────
print('Loading colvar data...', flush=True)
col_names = ['Zn_His36_NE2', 'Zn_His141_NE2', 'Zn_His188_NE2', 'Zn_O05_keto', 'Zn_O07_coo']
c_step=[]; c_time=[]; c_data={k:[] for k in col_names}
with open(COLVAR) as f:
    for line in f:
        if line.startswith('#'): continue
        p = line.split()
        if len(p) == 6:
            c_step.append(int(p[0]))
            c_time.append(float(p[0]) * 0.002 / 1000)
            for i,k in enumerate(col_names): c_data[k].append(float(p[i+1]))
colv_df = pd.DataFrame({'step': c_step, 'time_ns': c_time, **{k: c_data[k] for k in col_names}})
colv_df.to_csv(OUT / 'colvar_distances.csv', index=False)
print(f'  {len(c_time)} colvar frames', flush=True)
for k in col_names:
    v = np.array(c_data[k])
    print(f'  {k}: {v.mean():.3f}±{v.std():.3f}  [{v.min():.2f},{v.max():.2f}]', flush=True)

# ── Utility: rolling mean ────────────────────────────────────────────────────
def rolling_mean(arr, window):
    kernel = np.ones(window) / window
    return np.convolve(arr, kernel, mode='same')

# ── 4. RMSD Plot (backbone) ──────────────────────────────────────────────────
print('Plotting RMSD (backbone)...', flush=True)

def make_rmsd_plot(t, raw, label_y, color_raw, color_mean, title, fname,
                   thresh1=(2.0,'#6b7280'), thresh2=(3.0,'#d97706')):
    win_ns = 1.0
    dt     = t[1] - t[0] if len(t) > 1 else 0.05
    win    = max(1, int(round(win_ns / dt)))
    smooth = pd.Series(raw).rolling(win, center=True, min_periods=1).mean().values

    plateau_start_idx = int(PLATEAU_FRAC * len(t))   # ~frame 100
    equil_end_ns  = EQUIL_NS
    mean_all   = raw.mean()
    max_val    = raw.max();  max_idx = raw.argmax()
    final_val  = raw[-1]
    plat_mean  = raw[plateau_start_idx:].mean()

    fig, (ax, tax) = plt.subplots(
        2, 1, figsize=(11, 8.5),
        gridspec_kw={'height_ratios': [4, 1], 'hspace': 0.18},
        facecolor=BG
    )

    # Equilibration shade
    ax.axvspan(0, equil_end_ns, color='#e2e8f0', alpha=0.5, zorder=0)

    # Threshold lines
    ax.axhline(thresh1[0], color=thresh1[1], lw=1.0, ls='--',
               label=f'{thresh1[0]:.1f} Å threshold', zorder=1)
    ax.axhline(thresh2[0], color=thresh2[1], lw=1.0, ls='--',
               label=f'{thresh2[0]:.1f} Å threshold', zorder=1)

    # Raw trace
    ax.plot(t, raw, color=color_raw, lw=0.5, alpha=0.30, zorder=2, label='Raw (50 ps)')
    # Rolling mean
    ax.plot(t, smooth, color=color_mean, lw=1.8, zorder=3, label='1 ns rolling mean')
    # Max point
    ax.scatter([t[max_idx]], [max_val], color=ORANGE, s=30, zorder=5, clip_on=False)

    # Equilibration annotation — placed once, after axes limits are set by data
    ax.set_ylim(bottom=0)
    ylo, yhi = ax.get_ylim()
    ax.text(0.25, yhi * 0.97, 'Equilibration', fontsize=8, color=INK3, va='top')

    ax.set_xlabel('Time (ns)', fontsize=11)
    ax.set_ylabel(label_y, fontsize=11)
    ax.set_xlim(0, t[-1])
    ax.legend(loc='lower right', fontsize=9)
    ax.set_title(title, fontsize=12, loc='left', pad=8, color=INK, fontweight='bold')

    # Summary table
    tax.axis('off')
    plateau_t0 = t[plateau_start_idx]
    tbl_data = [
        ['Mean RMSD',   f'{mean_all:.3f}',  f'0 – {N-1}',           f'{t[0]:.2f} – {t[-1]:.2f}'],
        ['Maximum',     f'{max_val:.3f}',    f'{max_idx}',            f'{t[max_idx]:.2f}'],
        ['Final',       f'{final_val:.3f}',  f'{N-1}',               f'{t[-1]:.2f}'],
        ['Plateau mean',f'{plat_mean:.3f}',  f'{plateau_start_idx} – {N-1}',
                                                                       f'{plateau_t0:.2f} – {t[-1]:.2f}'],
    ]
    col_labels = ['Metric', 'RMSD (Å)', 'Frame(s)', 'Time (ns)']
    tbl = tax.table(cellText=tbl_data, colLabels=col_labels,
                    loc='center', cellLoc='center')
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(9.5)
    tbl.scale(1, 1.5)
    for (r, c), cell in tbl.get_celld().items():
        cell.set_edgecolor(GRID)
        if r == 0:
            cell.set_facecolor('#dde8f5')
            cell.set_text_props(fontweight='bold', color=INK)
        else:
            cell.set_facecolor('white')
            if c == 1:
                cell.set_text_props(color=BLUE, fontweight='bold')

    fig.savefig(OUT / fname, dpi=150, bbox_inches='tight', facecolor=BG)
    plt.close(fig)
    print(f'  Saved {fname}', flush=True)

    return {
        'mean': mean_all, 'max': max_val, 'max_frame': max_idx,
        'final': final_val, 'plateau_mean': plat_mean,
    }

bb_stats = make_rmsd_plot(
    times, bb_rmsd,
    label_y='RMSD (Å)',
    color_raw=BLUE_LT, color_mean=BLUE,
    title=f'Backbone RMSD over 50 ns — 6E6I {DESIGN}',
    fname='rmsd_bb_plot.png',
    thresh1=(2.0, '#6b7280'), thresh2=(3.0, '#d97706'),
)

tsa_stats = make_rmsd_plot(
    times, tsa_rmsd,
    label_y='RMSD (Å)',
    color_raw=GRN_LT, color_mean=GREEN,
    title=f'TSA Ligand RMSD over 50 ns — 6E6I {DESIGN}',
    fname='rmsd_tsa_plot.png',
    thresh1=(1.5, '#6b7280'), thresh2=(2.0, '#d97706'),
)

# Combined 2-panel RMSD
fig, axes = plt.subplots(2, 1, figsize=(11, 10), facecolor=BG, sharex=True,
                          gridspec_kw={'hspace': 0.08})
for ax, (raw, col_r, col_m, lbl, t1, t2) in zip(axes, [
    (bb_rmsd,  BLUE_LT,  BLUE,  'Backbone RMSD (Å)', 2.0, 3.0),
    (tsa_rmsd, GRN_LT,   GREEN, 'TSA RMSD (Å)',       1.5, 2.0),
]):
    win = max(1, int(round(1.0 / (times[1]-times[0]))))
    smooth = pd.Series(raw).rolling(win, center=True, min_periods=1).mean().values
    ax.axvspan(0, EQUIL_NS, color='#e2e8f0', alpha=0.5)
    ax.axhline(t1, color='#6b7280', lw=1.0, ls='--', label=f'{t1:.1f} Å')
    ax.axhline(t2, color=ORANGE,    lw=1.0, ls='--', label=f'{t2:.1f} Å')
    ax.plot(times, raw, color=col_r, lw=0.5, alpha=0.28, label='Raw (50 ps)')
    ax.plot(times, smooth, color=col_m, lw=1.8, label='1 ns rolling mean')
    mi = raw.argmax()
    ax.scatter([times[mi]], [raw[mi]], color=ORANGE, s=28, zorder=5)
    ax.set_ylabel(lbl, fontsize=11)
    ax.set_ylim(bottom=0)
    ax.legend(loc='lower right', fontsize=8.5)
    ax.text(0.3, ax.get_ylim()[1]*0.96, 'Equilibration', fontsize=8, color=INK3)
axes[1].set_xlabel('Time (ns)', fontsize=11)
axes[0].set_title(f'RMSD over 50 ns — 6E6I {DESIGN}', fontsize=12, loc='left', pad=8,
                   color=INK, fontweight='bold')
fig.savefig(OUT / 'rmsd_combined_plot.png', dpi=150, bbox_inches='tight', facecolor=BG)
plt.close(fig)
print('  Saved rmsd_combined_plot.png', flush=True)

# ── 5. RMSF Plot ─────────────────────────────────────────────────────────────
print('Plotting RMSF...', flush=True)

fig, ax = plt.subplots(figsize=(14, 5), facecolor=BG)
ax.set_facecolor('white')

norm   = Normalize(vmin=0, vmax=rmsf.max())
cmap   = cm.Blues

# Draw bars: color by flexibility, special colors for key residues
bar_width = max(0.6, 230 / n_res)
for i, (rid, rn, rv) in enumerate(zip(resids, resnames, rmsf)):
    if rid in ZN_HIS_RESIDS:
        color = RED
    elif rid in ACT_SITE_RESIDS:
        color = AMBER
    else:
        color = cmap(norm(rv))
    ax.bar(rid, rv, width=bar_width, color=color, linewidth=0, zorder=2)

# Threshold lines
ax.axhline(1.0, color=INK3,   lw=0.9, ls='--', zorder=3)
ax.axhline(2.0, color=ORANGE, lw=0.9, ls='--', zorder=3)

# Label peaks: Zn-His always, high-RMSF peaks as local maxima only
# Find local maxima for high peaks (RMSF > 2.0) separated by ≥ 8 residues
MIN_SEP = 8  # minimum residue separation between labels
peak_candidates = [(i, rid, rn, rv) for i,(rid,rn,rv) in enumerate(zip(resids,resnames,rmsf)) if rv > 2.0]
labeled_positions = []   # x-positions of already-placed labels
labeled_ids = set()

def far_enough(rid):
    return all(abs(rid - p) >= MIN_SEP for p in labeled_positions)

# First pass: Zn-His (always label)
for i, (rid, rn, rv) in enumerate(zip(resids, resnames, rmsf)):
    if rid in ZN_HIS_RESIDS:
        ax.text(rid, rv + 0.08, f'HSD{rid}', fontsize=7.5, ha='center', va='bottom',
                color=RED, fontweight='bold')
        labeled_ids.add(rid); labeled_positions.append(rid)

# Second pass: high-RMSF peaks, only local maxima with sufficient separation
# Sort by RMSF descending so the tallest peaks claim their territory first
for i, rid, rn, rv in sorted(peak_candidates, key=lambda x: -x[3]):
    if rid in labeled_ids: continue
    if far_enough(rid):
        ax.text(rid, rv + 0.08, f'{rn}{rid}', fontsize=7.5, ha='center', va='bottom',
                color=INK2)
        labeled_ids.add(rid); labeled_positions.append(rid)

# Legend
from matplotlib.patches import Patch
legend_els = [
    Patch(facecolor=cmap(norm(0.5)),    label='Non-Zn residues (light=rigid, dark=flexible)'),
    Patch(facecolor=RED,                label='Zn-coordinating His'),
    Patch(facecolor=AMBER,              label='Active-site residues'),
]
ax.legend(handles=legend_els, loc='upper left', fontsize=9)

ax.set_xlabel('Residue', fontsize=11)
ax.set_ylabel('RMSF (Å)', fontsize=11)
ax.set_xlim(resids[0] - 1, resids[-1] + 1)
ax.set_ylim(bottom=0)
ax.set_title(f'Per-residue RMSF (aligned) — 6E6I_{DESIGN}', fontsize=12, loc='left',
             pad=8, color=INK, fontweight='bold')
ax.yaxis.grid(True, color=GRID, linewidth=0.7, zorder=0)
ax.set_axisbelow(True)

fig.savefig(OUT / 'rmsf_plot.png', dpi=150, bbox_inches='tight', facecolor=BG)
plt.close(fig)
print('  Saved rmsf_plot.png', flush=True)

# ── 6. Zn Coordination Distances Plot ────────────────────────────────────────
print('Plotting Zn distances...', flush=True)

ct = np.array(c_time)
win_colv = max(1, int(round(1.0 / (ct[1] - ct[0]))))  # 1 ns window

series = [
    ('Zn_His36_NE2',  '#38bdf8', 'Zn–His36 NE2'),
    ('Zn_His141_NE2', '#7c3aed', 'Zn–His141 NE2'),
    ('Zn_His188_NE2', '#db2777', 'Zn–His188 NE2'),
    ('Zn_O05_keto',   '#ea580c', 'Zn–O05 (α-keto)'),
    ('Zn_O07_coo',    '#ca8a04', 'Zn–O07 (COO⁻)'),
]

fig, (ax, tax) = plt.subplots(
    2, 1, figsize=(12, 8.5),
    gridspec_kw={'height_ratios': [4, 1.2], 'hspace': 0.18},
    facecolor=BG
)

ax.axhline(2.1, color=INK3, lw=0.9, ls='--', label='Target 2.1 Å', zorder=1)

for key, col, lbl in series:
    arr  = np.array(c_data[key])
    smth = pd.Series(arr).rolling(win_colv, center=True, min_periods=1).mean().values
    ax.plot(ct, arr,  color=col, lw=0.4, alpha=0.22, zorder=2)
    ax.plot(ct, smth, color=col, lw=1.6, label=lbl, zorder=3)

ax.set_xlabel('Time (ns)', fontsize=11)
ax.set_ylabel('Distance (Å)', fontsize=11)
ax.set_xlim(0, ct[-1])
ax.legend(loc='upper right', fontsize=9, ncol=2)
ax.set_title(f'Zn Coordination Distances — 6E6I {DESIGN}', fontsize=12, loc='left',
             pad=8, color=INK, fontweight='bold')

# Summary table
tax.axis('off')
tbl_data = []
for key, col, lbl in series:
    arr = np.array(c_data[key])
    tbl_data.append([
        lbl,
        f'{arr.mean():.3f} ± {arr.std():.3f}',
        f'{arr.min():.3f}',
        f'{arr.max():.3f}',
        '✓' if arr.mean() < 2.4 else '✗',
    ])
col_labels = ['Distance', 'Mean ± SD (Å)', 'Min (Å)', 'Max (Å)', '< 2.4 Å']
tbl = tax.table(cellText=tbl_data, colLabels=col_labels, loc='center', cellLoc='center')
tbl.auto_set_font_size(False); tbl.set_fontsize(9); tbl.scale(1, 1.45)
series_colors = [s[1] for s in series]
for (r, c), cell in tbl.get_celld().items():
    cell.set_edgecolor(GRID)
    if r == 0:
        cell.set_facecolor('#dde8f5')
        cell.set_text_props(fontweight='bold', color=INK)
    else:
        cell.set_facecolor('white')
        if c == 1:
            cell.set_text_props(color=series_colors[r-1], fontweight='bold')

fig.savefig(OUT / 'zn_distances_plot.png', dpi=150, bbox_inches='tight', facecolor=BG)
plt.close(fig)
print('  Saved zn_distances_plot.png', flush=True)

# ── Summary stats CSV ────────────────────────────────────────────────────────
stats = {
    'metric': [
        'BB_RMSD_mean', 'BB_RMSD_std', 'BB_RMSD_max', 'BB_RMSD_plateau_mean',
        'TSA_RMSD_mean','TSA_RMSD_std','TSA_RMSD_max','TSA_RMSD_plateau_mean',
        'RMSF_mean', 'RMSF_max', 'RMSF_max_resid',
    ],
    'value': [
        f'{bb_rmsd.mean():.4f}', f'{bb_rmsd.std():.4f}',
        f'{bb_rmsd.max():.4f}',  f'{bb_stats["plateau_mean"]:.4f}',
        f'{tsa_rmsd.mean():.4f}',f'{tsa_rmsd.std():.4f}',
        f'{tsa_rmsd.max():.4f}', f'{tsa_stats["plateau_mean"]:.4f}',
        f'{rmsf.mean():.4f}', f'{rmsf.max():.4f}', f'{resids[rmsf.argmax()]}',
    ],
}
pd.DataFrame(stats).to_csv(OUT / 'summary_stats.csv', index=False)

print(f'\n{"="*55}')
print(f'All outputs saved to: {OUT}')
print(f'  rmsd.csv, rmsf.csv, colvar_distances.csv, summary_stats.csv')
print(f'  rmsd_bb_plot.png, rmsd_tsa_plot.png, rmsd_combined_plot.png')
print(f'  rmsf_plot.png, zn_distances_plot.png')
print('='*55)
