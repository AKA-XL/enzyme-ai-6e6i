#!/usr/bin/env python3
"""Regenerate plots from saved CSVs (skip MD recomputation)."""
import warnings; warnings.filterwarnings('ignore')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import cm
from matplotlib.colors import Normalize
from pathlib import Path

OUT    = Path('/global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/analysis')
DESIGN = 'T100_d0_s3'
ZN_HIS_RESIDS  = {36, 141, 188}
ACT_SITE_RESIDS= {62, 175, 11, 93, 69, 165, 142}
EQUIL_NS       = 5.0
PLATEAU_FRAC   = 0.1

BG='#f5f8fc'; GRID='#dde5f0'; INK='#0d1b2a'; INK2='#475c74'; INK3='#8898aa'
BLUE='#1a56db'; BLUE_LT='#93c5fd'; GREEN='#059669'; GRN_LT='#6ee7b7'; ORANGE='#d97706'
RED='#c0392b'; AMBER='#f59e0b'

plt.rcParams.update({
    'font.family':'sans-serif','font.size':10,
    'axes.facecolor':'white','figure.facecolor':BG,
    'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':GRID,'xtick.color':INK3,'ytick.color':INK3,
    'axes.labelcolor':INK2,'axes.grid':True,'axes.grid.axis':'y',
    'grid.color':GRID,'grid.linewidth':0.7,
    'legend.frameon':True,'legend.framealpha':0.92,'legend.edgecolor':GRID,'legend.fontsize':9,
})

# Load CSVs
rmsd_df  = pd.read_csv(OUT/'rmsd.csv')
rmsf_df  = pd.read_csv(OUT/'rmsf.csv')
colv_df  = pd.read_csv(OUT/'colvar_distances.csv')

times    = rmsd_df['time_ns'].values
bb_rmsd  = rmsd_df['bb_rmsd_A'].values
tsa_rmsd = rmsd_df['tsa_rmsd_A'].values
N        = len(times)
resids   = rmsf_df['resid'].values
resnames = rmsf_df['resname'].values
rmsf     = rmsf_df['rmsf_A'].values

col_names = ['Zn_His36_NE2','Zn_His141_NE2','Zn_His188_NE2','Zn_O05_keto','Zn_O07_coo']
ct        = colv_df['time_ns'].values
c_data    = {k: colv_df[k].values for k in col_names}

# ── RMSD helper ──────────────────────────────────────────────────────────────
def make_rmsd_plot(t, raw, label_y, color_raw, color_mean, title, fname,
                   thresh1=(2.0,'#6b7280'), thresh2=(3.0,'#d97706')):
    dt     = t[1]-t[0] if len(t)>1 else 0.05
    win    = max(1, int(round(1.0/dt)))
    smooth = pd.Series(raw).rolling(win, center=True, min_periods=1).mean().values
    plateau_start_idx = int(PLATEAU_FRAC * len(t))
    mean_all  = raw.mean()
    max_val   = raw.max(); max_idx = int(raw.argmax())
    final_val = raw[-1]
    plat_mean = raw[plateau_start_idx:].mean()

    fig, (ax, tax) = plt.subplots(2,1, figsize=(11,8.5),
        gridspec_kw={'height_ratios':[4,1],'hspace':0.18}, facecolor=BG)

    ax.axvspan(0, EQUIL_NS, color='#e2e8f0', alpha=0.5, zorder=0)
    ax.axhline(thresh1[0], color=thresh1[1], lw=1.0, ls='--',
               label=f'{thresh1[0]:.1f} Å threshold', zorder=1)
    ax.axhline(thresh2[0], color=thresh2[1], lw=1.0, ls='--',
               label=f'{thresh2[0]:.1f} Å threshold', zorder=1)
    ax.plot(t, raw, color=color_raw, lw=0.5, alpha=0.30, zorder=2, label='Raw (50 ps)')
    ax.plot(t, smooth, color=color_mean, lw=1.8, zorder=3, label='1 ns rolling mean')
    ax.scatter([t[max_idx]], [max_val], color=ORANGE, s=30, zorder=5, clip_on=False)

    ax.set_xlim(0, t[-1]); ax.set_ylim(bottom=0)
    _, yhi = ax.get_ylim()
    ax.text(0.25, yhi*0.97, 'Equilibration', fontsize=8, color=INK3, va='top')

    ax.set_xlabel('Time (ns)', fontsize=11); ax.set_ylabel(label_y, fontsize=11)
    ax.legend(loc='lower right', fontsize=9)
    ax.set_title(title, fontsize=12, loc='left', pad=8, color=INK, fontweight='bold')

    tax.axis('off')
    plateau_t0 = t[plateau_start_idx]
    tbl_data = [
        ['Mean RMSD',    f'{mean_all:.3f}',  f'0 – {N-1}',                f'{t[0]:.2f} – {t[-1]:.2f}'],
        ['Maximum',      f'{max_val:.3f}',    f'{max_idx}',                f'{t[max_idx]:.2f}'],
        ['Final',        f'{final_val:.3f}',  f'{N-1}',                    f'{t[-1]:.2f}'],
        ['Plateau mean', f'{plat_mean:.3f}',  f'{plateau_start_idx} – {N-1}', f'{plateau_t0:.2f} – {t[-1]:.2f}'],
    ]
    tbl = tax.table(cellText=tbl_data, colLabels=['Metric','RMSD (Å)','Frame(s)','Time (ns)'],
                    loc='center', cellLoc='center')
    tbl.auto_set_font_size(False); tbl.set_fontsize(9.5); tbl.scale(1,1.5)
    for (r,c), cell in tbl.get_celld().items():
        cell.set_edgecolor(GRID)
        if r==0: cell.set_facecolor('#dde8f5'); cell.set_text_props(fontweight='bold',color=INK)
        else:
            cell.set_facecolor('white')
            if c==1: cell.set_text_props(color=BLUE, fontweight='bold')

    fig.savefig(OUT/fname, dpi=150, bbox_inches='tight', facecolor=BG)
    plt.close(fig)
    print(f'  Saved {fname}')
    return {'mean':mean_all,'max':max_val,'max_frame':max_idx,'final':final_val,'plateau_mean':plat_mean}

bb_stats  = make_rmsd_plot(times, bb_rmsd,  'RMSD (Å)', BLUE_LT, BLUE,
    f'Backbone RMSD over 50 ns — 6E6I {DESIGN}', 'rmsd_bb_plot.png',
    thresh1=(2.0,'#6b7280'), thresh2=(3.0,'#d97706'))
tsa_stats = make_rmsd_plot(times, tsa_rmsd, 'RMSD (Å)', GRN_LT, GREEN,
    f'TSA Ligand RMSD over 50 ns — 6E6I {DESIGN}', 'rmsd_tsa_plot.png',
    thresh1=(1.5,'#6b7280'), thresh2=(2.0,'#d97706'))

# Combined
fig, axes = plt.subplots(2,1, figsize=(11,10), facecolor=BG, sharex=True,
                          gridspec_kw={'hspace':0.08})
for ax,(raw,col_r,col_m,lbl,t1,t2) in zip(axes,[
    (bb_rmsd, BLUE_LT, BLUE,  'Backbone RMSD (Å)', 2.0, 3.0),
    (tsa_rmsd,GRN_LT,  GREEN, 'TSA RMSD (Å)',       1.5, 2.0),
]):
    win = max(1, int(round(1.0/(times[1]-times[0]))))
    smooth = pd.Series(raw).rolling(win, center=True, min_periods=1).mean().values
    ax.axvspan(0, EQUIL_NS, color='#e2e8f0', alpha=0.5)
    ax.axhline(t1, color='#6b7280', lw=1.0, ls='--', label=f'{t1:.1f} Å')
    ax.axhline(t2, color=ORANGE,    lw=1.0, ls='--', label=f'{t2:.1f} Å')
    ax.plot(times, raw, color=col_r, lw=0.5, alpha=0.28, label='Raw (50 ps)')
    ax.plot(times, smooth, color=col_m, lw=1.8, label='1 ns rolling mean')
    mi = int(raw.argmax())
    ax.scatter([times[mi]], [raw[mi]], color=ORANGE, s=28, zorder=5)
    ax.set_ylabel(lbl, fontsize=11); ax.set_ylim(bottom=0)
    _, yhi = ax.get_ylim()
    ax.text(0.3, yhi*0.96, 'Equilibration', fontsize=8, color=INK3)
    ax.legend(loc='lower right', fontsize=8.5)
axes[1].set_xlabel('Time (ns)', fontsize=11)
axes[0].set_title(f'RMSD over 50 ns — 6E6I {DESIGN}', fontsize=12, loc='left', pad=8,
                   color=INK, fontweight='bold')
fig.savefig(OUT/'rmsd_combined_plot.png', dpi=150, bbox_inches='tight', facecolor=BG)
plt.close(fig); print('  Saved rmsd_combined_plot.png')

# ── RMSF ────────────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(14,5), facecolor=BG)
ax.set_facecolor('white')
norm  = Normalize(vmin=0, vmax=rmsf.max()); cmap = cm.Blues
bar_w = max(0.6, 230/len(resids))
for rid, rn, rv in zip(resids, resnames, rmsf):
    if   rid in ZN_HIS_RESIDS:   color = RED
    elif rid in ACT_SITE_RESIDS:  color = AMBER
    else:                          color = cmap(norm(rv))
    ax.bar(rid, rv, width=bar_w, color=color, linewidth=0, zorder=2)

ax.axhline(1.0, color=INK3,   lw=0.9, ls='--', zorder=3)
ax.axhline(2.0, color=ORANGE, lw=0.9, ls='--', zorder=3)

# Cluster-aware label placement: label only local maxima ≥ MIN_SEP apart
MIN_SEP = 8
labeled_positions = []; labeled_ids = set()
def far_enough(rid):
    return all(abs(rid-p) >= MIN_SEP for p in labeled_positions)

for rid, rn, rv in zip(resids, resnames, rmsf):  # Zn-His always
    if rid in ZN_HIS_RESIDS:
        ax.text(rid, rv+0.08, f'HSD{rid}', fontsize=7.5, ha='center', va='bottom',
                color=RED, fontweight='bold')
        labeled_ids.add(rid); labeled_positions.append(rid)

peaks = [(rv,rid,rn) for rid,rn,rv in zip(resids,resnames,rmsf) if rv>2.0 and rid not in labeled_ids]
for rv,rid,rn in sorted(peaks, reverse=True):  # tallest first
    if far_enough(rid):
        ax.text(rid, rv+0.08, f'{rn}{rid}', fontsize=7.5, ha='center', va='bottom', color=INK2)
        labeled_ids.add(rid); labeled_positions.append(rid)

from matplotlib.patches import Patch
ax.legend(handles=[
    Patch(facecolor=cmap(norm(0.5)), label='Non-Zn residues (light=rigid, dark=flexible)'),
    Patch(facecolor=RED,             label='Zn-coordinating His'),
    Patch(facecolor=AMBER,           label='Active-site residues'),
], loc='upper left', fontsize=9)
ax.set_xlabel('Residue', fontsize=11); ax.set_ylabel('RMSF (Å)', fontsize=11)
ax.set_xlim(resids[0]-1, resids[-1]+1)
ax.set_ylim(bottom=0, top=rmsf.max()*1.20)   # headroom for text labels
ax.set_title(f'Per-residue RMSF (aligned) — 6E6I_{DESIGN}', fontsize=12, loc='left',
             pad=8, color=INK, fontweight='bold')
ax.yaxis.grid(True, color=GRID, linewidth=0.7, zorder=0); ax.set_axisbelow(True)
fig.savefig(OUT/'rmsf_plot.png', dpi=150, bbox_inches='tight', facecolor=BG)
plt.close(fig); print('  Saved rmsf_plot.png')

# ── Zn distances (unchanged — already good) ──────────────────────────────────
series = [
    ('Zn_His36_NE2', '#38bdf8','Zn–His36 NE2'),
    ('Zn_His141_NE2','#7c3aed','Zn–His141 NE2'),
    ('Zn_His188_NE2','#db2777','Zn–His188 NE2'),
    ('Zn_O05_keto',  '#ea580c','Zn–O05 (α-keto)'),
    ('Zn_O07_coo',   '#ca8a04','Zn–O07 (COO⁻)'),
]
win_colv = max(1, int(round(1.0/(ct[1]-ct[0]))))
fig,(ax,tax)=plt.subplots(2,1,figsize=(12,8.5),gridspec_kw={'height_ratios':[4,1.2],'hspace':0.18},facecolor=BG)
ax.axhline(2.1, color=INK3, lw=0.9, ls='--', label='Target 2.1 Å', zorder=1)
for key,col,lbl in series:
    arr  = c_data[key]
    smth = pd.Series(arr).rolling(win_colv, center=True, min_periods=1).mean().values
    ax.plot(ct, arr,  color=col, lw=0.4, alpha=0.22, zorder=2)
    ax.plot(ct, smth, color=col, lw=1.6, label=lbl, zorder=3)
ax.set_xlabel('Time (ns)',fontsize=11); ax.set_ylabel('Distance (Å)',fontsize=11)
ax.set_xlim(0,ct[-1]); ax.legend(loc='upper right',fontsize=9,ncol=2)
ax.set_title(f'Zn Coordination Distances — 6E6I {DESIGN}',fontsize=12,loc='left',pad=8,color=INK,fontweight='bold')
tax.axis('off')
tbl_data=[]
for key,col,lbl in series:
    v=c_data[key]
    tbl_data.append([lbl,f'{v.mean():.3f} ± {v.std():.3f}',f'{v.min():.3f}',f'{v.max():.3f}','✓' if v.mean()<2.4 else '✗'])
tbl=tax.table(cellText=tbl_data,colLabels=['Distance','Mean ± SD (Å)','Min (Å)','Max (Å)','< 2.4 Å'],
               loc='center',cellLoc='center')
tbl.auto_set_font_size(False); tbl.set_fontsize(9); tbl.scale(1,1.45)
sc=[s[1] for s in series]
for (r,c),cell in tbl.get_celld().items():
    cell.set_edgecolor(GRID)
    if r==0: cell.set_facecolor('#dde8f5'); cell.set_text_props(fontweight='bold',color=INK)
    else:
        cell.set_facecolor('white')
        if c==1: cell.set_text_props(color=sc[r-1],fontweight='bold')
fig.savefig(OUT/'zn_distances_plot.png',dpi=150,bbox_inches='tight',facecolor=BG)
plt.close(fig); print('  Saved zn_distances_plot.png')
print('Done.')
