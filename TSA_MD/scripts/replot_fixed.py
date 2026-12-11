#!/usr/bin/env python3
"""
Regenerate three corrected plots from saved CSVs:
  1. rmsd_combined_plot.png  — BB + TSA on ONE axis, raw + 1 ns rolling mean
  2. rmsf_plot.png           — corrected 9-residue active site (from RFdiffusion2 MAP)
  3. scatter_zno05_zno07.png — Zn-O05 vs Zn-O07 joint scatter, colored by time
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import cm
from matplotlib.colors import Normalize
from matplotlib.patches import Patch
from pathlib import Path

OUT    = Path('/global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/analysis')
DESIGN = 'T100_d0_s3'

# ── Active site from RFdiffusion2 MAP (d0) ────────────────────────────────────
# (design_res, orig_6E6I_res, type)
ZN_HIS_RESIDS   = {36, 141, 188}           # A36→C8, A141→C179, A188→C223 (Zn-coord His)
ACT_SITE_RESIDS = {10, 69, 62, 11, 214, 215}  # A10→C6(His), A69→C72(Arg), A62→C190(Tyr),
                                               # A11→C282(Glu), A214→C285, A215→C286

# ── Style ─────────────────────────────────────────────────────────────────────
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
    'legend.frameon':True,'legend.framealpha':0.92,'legend.edgecolor':GRID,
})

# ── Load data ─────────────────────────────────────────────────────────────────
rmsd_df = pd.read_csv(OUT/'rmsd.csv')
rmsf_df = pd.read_csv(OUT/'rmsf.csv')
colv_df = pd.read_csv(OUT/'colvar_distances.csv')

times    = rmsd_df['time_ns'].values
bb_rmsd  = rmsd_df['bb_rmsd_A'].values
tsa_rmsd = rmsd_df['tsa_rmsd_A'].values
N        = len(times)
resids   = rmsf_df['resid'].values
resnames = rmsf_df['resname'].values
rmsf     = rmsf_df['rmsf_A'].values
ct       = colv_df['time_ns'].values
o05      = colv_df['Zn_O05_keto'].values
o07      = colv_df['Zn_O07_coo'].values

EQUIL_NS = 5.0; PLATEAU_FRAC = 0.1
win      = max(1, int(round(1.0 / (times[1] - times[0]))))  # 1 ns window at 50 ps

# ════════════════════════════════════════════════════════════════════════════════
# 1. COMBINED RMSD — BB + TSA on same axis
# ════════════════════════════════════════════════════════════════════════════════
print('Plotting combined RMSD...', flush=True)

bb_smooth  = pd.Series(bb_rmsd).rolling(win, center=True, min_periods=1).mean().values
tsa_smooth = pd.Series(tsa_rmsd).rolling(win, center=True, min_periods=1).mean().values

plat0      = int(PLATEAU_FRAC * N)
bb_stats   = dict(mean=bb_rmsd.mean(), plateau=bb_rmsd[plat0:].mean(),
                   max=bb_rmsd.max(), maxf=int(bb_rmsd.argmax()), final=bb_rmsd[-1])
tsa_stats  = dict(mean=tsa_rmsd.mean(), plateau=tsa_rmsd[plat0:].mean(),
                   max=tsa_rmsd.max(), maxf=int(tsa_rmsd.argmax()), final=tsa_rmsd[-1])

fig, (ax, tax) = plt.subplots(2, 1, figsize=(12, 9),
    gridspec_kw={'height_ratios': [4, 1.4], 'hspace': 0.18}, facecolor=BG)

ax.axvspan(0, EQUIL_NS, color='#e2e8f0', alpha=0.5, zorder=0)

# Reference lines
ax.axhline(2.0, color='#6b7280', lw=0.9, ls='--', zorder=1)
ax.axhline(3.0, color=ORANGE,    lw=0.9, ls='--', zorder=1)
ax.axhline(1.5, color='#10b981', lw=0.8, ls=':',  zorder=1, alpha=0.7)

# Raw traces (faint)
ax.plot(times, bb_rmsd,  color=BLUE_LT, lw=0.5, alpha=0.28, zorder=2)
ax.plot(times, tsa_rmsd, color=GRN_LT,  lw=0.5, alpha=0.28, zorder=2)

# Rolling means (bold)
ax.plot(times, bb_smooth,  color=BLUE,  lw=1.8, zorder=3, label='Backbone (1 ns mean)')
ax.plot(times, tsa_smooth, color=GREEN, lw=1.8, zorder=3, label='TSA ligand (1 ns mean)')

# Faint raw in legend
ax.plot([], [], color='#94a3b8', lw=0.8, alpha=0.5, label='Raw (50 ps)')

# Max markers
ax.scatter([times[bb_stats['maxf']]], [bb_stats['max']],
           color=BLUE, marker='o', s=28, zorder=5, edgecolors='white', linewidths=0.8)
ax.scatter([times[tsa_stats['maxf']]], [tsa_stats['max']],
           color=GREEN, marker='o', s=28, zorder=5, edgecolors='white', linewidths=0.8)

ax.set_xlim(0, times[-1]); ax.set_ylim(bottom=0)
_, yhi = ax.get_ylim()
ax.text(0.25, yhi * 0.97, 'Equilibration', fontsize=8, color=INK3, va='top')
ax.set_xlabel('Time (ns)', fontsize=11)
ax.set_ylabel('RMSD (Å)', fontsize=11)
ax.legend(loc='upper left', fontsize=9.5, ncol=1)
ax.set_title(f'RMSD over 50 ns — 6E6I {DESIGN}', fontsize=12, loc='left',
             pad=8, color=INK, fontweight='bold')

# ── Summary table ──────────────────────────────────────────────────────────────
tax.axis('off')
plateau_t = times[plat0]
tbl_data = [
    ['BB RMSD',  f'{bb_stats["mean"]:.3f}',  f'{bb_stats["plateau"]:.3f}',
                 f'{bb_stats["max"]:.3f}',   f'{times[bb_stats["maxf"]]:.2f}', f'{bb_stats["final"]:.3f}'],
    ['TSA RMSD', f'{tsa_stats["mean"]:.3f}', f'{tsa_stats["plateau"]:.3f}',
                 f'{tsa_stats["max"]:.3f}',  f'{times[tsa_stats["maxf"]]:.2f}',f'{tsa_stats["final"]:.3f}'],
]
col_labels = ['Series', 'Mean (Å)', f'Plateau\n({plateau_t:.1f}–50 ns)', 'Max (Å)', 'Max at (ns)', 'Final (Å)']
tbl = tax.table(cellText=tbl_data, colLabels=col_labels, loc='center', cellLoc='center')
tbl.auto_set_font_size(False); tbl.set_fontsize(9.5); tbl.scale(1, 1.6)
row_colors = [BLUE, GREEN]
for (r, c), cell in tbl.get_celld().items():
    cell.set_edgecolor(GRID)
    if r == 0:
        cell.set_facecolor('#dde8f5'); cell.set_text_props(fontweight='bold', color=INK)
    else:
        cell.set_facecolor('white')
        if c >= 1: cell.set_text_props(color=row_colors[r-1], fontweight='bold')

fig.savefig(OUT/'rmsd_combined_plot.png', dpi=150, bbox_inches='tight', facecolor=BG)
plt.close(fig)
print('  Saved rmsd_combined_plot.png')

# ════════════════════════════════════════════════════════════════════════════════
# 2. RMSF — corrected active site (9 residues from RFdiffusion2 MAP)
# ════════════════════════════════════════════════════════════════════════════════
print('Plotting RMSF (corrected active site)...', flush=True)

fig, ax = plt.subplots(figsize=(14, 5.5), facecolor=BG)
ax.set_facecolor('white')
norm  = Normalize(vmin=0, vmax=rmsf.max()); cmap = cm.Blues
bar_w = max(0.6, 220 / len(resids))

for rid, rn, rv in zip(resids, resnames, rmsf):
    if   rid in ZN_HIS_RESIDS:   color = RED
    elif rid in ACT_SITE_RESIDS:  color = AMBER
    else:                          color = cmap(norm(rv))
    ax.bar(rid, rv, width=bar_w, color=color, linewidth=0, zorder=2)

ax.axhline(1.0, color=INK3,   lw=0.9, ls='--', zorder=3)
ax.axhline(2.0, color=ORANGE, lw=0.9, ls='--', zorder=3)

# Cluster-aware labels: Zn-His + active site + high-RMSF peaks
MIN_SEP = 8
labeled_pos = []; labeled_ids = set()
def far(rid): return all(abs(rid - p) >= MIN_SEP for p in labeled_pos)

# Always label Zn-His and active site residues
act_site_label = {10:'His10(C6)', 69:'Arg69', 62:'Tyr62', 11:'Glu11', 214:'Glu214', 215:'Ala215'}
for rid, rn, rv in zip(resids, resnames, rmsf):
    if rid in ZN_HIS_RESIDS:
        ax.text(rid, rv + 0.08, f'HSD{rid}', fontsize=7.5, ha='center', va='bottom',
                color=RED, fontweight='bold')
        labeled_ids.add(rid); labeled_pos.append(rid)
    elif rid in ACT_SITE_RESIDS:
        lbl = act_site_label.get(rid, f'{rn}{rid}')
        ax.text(rid, rv + 0.08, lbl, fontsize=7.0, ha='center', va='bottom',
                color='#92400e', fontstyle='italic')
        labeled_ids.add(rid); labeled_pos.append(rid)

# High-RMSF peaks (> 2.0 Å), tallest first, min separation
peaks = [(rv, rid, rn) for rid, rn, rv in zip(resids, resnames, rmsf)
         if rv > 2.0 and rid not in labeled_ids]
for rv, rid, rn in sorted(peaks, reverse=True):
    if far(rid):
        ax.text(rid, rv + 0.08, f'{rn}{rid}', fontsize=7.5, ha='center', va='bottom', color=INK2)
        labeled_ids.add(rid); labeled_pos.append(rid)

ax.legend(handles=[
    Patch(facecolor=cmap(norm(0.5)), label='Non-active residues (light=rigid → dark=flexible)'),
    Patch(facecolor=RED,             label='Zn-coordinating His (A36→C8, A141→C179, A188→C223)'),
    Patch(facecolor=AMBER,           label='Active site (RFdiffusion2 hotspots, 6 residues)'),
], loc='upper left', fontsize=8.5)

ax.set_xlabel('Residue', fontsize=11); ax.set_ylabel('RMSF (Å)', fontsize=11)
ax.set_xlim(resids[0] - 1, resids[-1] + 1)
ax.set_ylim(bottom=0, top=rmsf.max() * 1.22)
ax.set_title(f'Per-residue RMSF (aligned) — 6E6I_{DESIGN}  |  9-residue active site from RFdiffusion2',
             fontsize=11, loc='left', pad=8, color=INK, fontweight='bold')
ax.yaxis.grid(True, color=GRID, linewidth=0.7, zorder=0); ax.set_axisbelow(True)

fig.savefig(OUT/'rmsf_plot.png', dpi=150, bbox_inches='tight', facecolor=BG)
plt.close(fig)
print('  Saved rmsf_plot.png')

# ════════════════════════════════════════════════════════════════════════════════
# 3. Zn-O05 vs Zn-O07 SCATTER with marginal histograms
# ════════════════════════════════════════════════════════════════════════════════
print('Plotting Zn-O05 vs Zn-O07 scatter...', flush=True)

tMax = ct[-1]
n    = len(o05)

def time_color(t, alpha=0.6):
    """Blue → emerald → orange gradient mapped to time 0→50 ns."""
    f = t / tMax
    if f < 0.5:
        r = int(59  + (16  - 59)  * f * 2)
        g = int(130 + (185 - 130) * f * 2)
        b = int(246 + (129 - 246) * f * 2)
    else:
        r = int(16  + (234 - 16)  * (f - 0.5) * 2)
        g = int(185 + (115 - 185) * (f - 0.5) * 2)
        b = int(129 + (22  - 129) * (f - 0.5) * 2)
    return (r/255, g/255, b/255, alpha)

MARG = 0.04   # fraction of axes for marginals
fig  = plt.figure(figsize=(8, 7.5), facecolor=BG)
# Layout: main scatter + top marginal + right marginal
ax_main  = fig.add_axes([0.12, 0.11, 0.68, 0.68])
ax_top   = fig.add_axes([0.12, 0.79, 0.68, 0.12])
ax_right = fig.add_axes([0.80, 0.11, 0.10, 0.68])

xMin, xMax = o05.min() - 0.03, o05.max() + 0.03
yMin, yMax = o07.min() - 0.03, o07.max() + 0.03

# ── Main scatter ──
ax_main.set_facecolor('white')
for sp in ax_main.spines.values(): sp.set_color(GRID)

# Faint grid at round values
for v in [1.9, 2.0, 2.1, 2.2, 2.3, 2.4]:
    if xMin < v < xMax: ax_main.axvline(v, color=GRID, lw=0.5, zorder=0)
    if yMin < v < yMax: ax_main.axhline(v, color=GRID, lw=0.5, zorder=0)

# Target crosshair at (2.1, 2.1)
ax_main.axvline(2.1, color=INK3, lw=0.8, ls='--', zorder=1)
ax_main.axhline(2.1, color=INK3, lw=0.8, ls='--', zorder=1)

# Scatter points colored by time
colors = [time_color(t) for t in ct]
ax_main.scatter(o05, o07, c=colors, s=4, linewidths=0, zorder=2, rasterized=True)

ax_main.set_xlim(xMin, xMax); ax_main.set_ylim(yMin, yMax)
ax_main.set_xlabel('Zn–O05 α-keto (Å)', fontsize=11)
ax_main.set_ylabel('Zn–O07 COO⁻ (Å)', fontsize=11)
ax_main.tick_params(colors=INK3, labelsize=9)

# Mark means
mx, my = o05.mean(), o07.mean()
ax_main.scatter([mx], [my], marker='+', s=120, color=INK, lw=1.5, zorder=5)
ax_main.text(mx + 0.008, my + 0.008,
             f'mean ({mx:.3f}, {my:.3f})', fontsize=8, color=INK2)

# ── Marginal histograms ──
bins = 40
kw = dict(linewidth=0, zorder=2)
ax_top.hist(o05, bins=bins, color='#3b82f6', alpha=0.6, **kw)
ax_top.set_xlim(xMin, xMax); ax_top.axis('off')

ax_right.hist(o07, bins=bins, orientation='horizontal', color='#ca8a04', alpha=0.6, **kw)
ax_right.set_ylim(yMin, yMax); ax_right.axis('off')

# ── Colorbar (time gradient) ──
ax_cb = fig.add_axes([0.82, 0.79, 0.08, 0.12])
grad  = np.linspace(0, 1, 256).reshape(256, 1)
colors_cb = [time_color(t * tMax, 1.0) for t in np.linspace(0, 1, 256)]
ax_cb.imshow(np.array(colors_cb)[::-1].reshape(256,1,4), aspect='auto', extent=[0,1,0,tMax])
ax_cb.set_xticks([]); ax_cb.yaxis.tick_right()
ax_cb.tick_params(colors=INK3, labelsize=8)
ax_cb.set_ylabel('Time (ns)', fontsize=8, color=INK2)
ax_cb.yaxis.set_label_position('right')
for sp in ax_cb.spines.values(): sp.set_color(GRID)

fig.text(0.12, 0.795, f'6E6I {DESIGN}  |  Zn–O05 vs Zn–O07 (n={n:,} colvar frames)',
         fontsize=11, color=INK, fontweight='bold')

fig.savefig(OUT/'scatter_zno05_zno07.png', dpi=150, bbox_inches='tight', facecolor=BG)
plt.close(fig)
print('  Saved scatter_zno05_zno07.png')
print('Done.')
