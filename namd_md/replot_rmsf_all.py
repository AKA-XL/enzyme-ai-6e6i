#!/usr/bin/env python3
"""
Replot rmsf_plot.png for all systems under namd_md/systems/.
Fixes:
  - Bars colored by RMSF VALUE (Blues: light=rigid, dark=flexible), not position
  - Zn-coordinating His highlighted in red
  - Summary table below the plot
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np
import pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib import cm
from matplotlib.patches import Patch
import re
from pathlib import Path

SYSROOT = Path('/global/home/hpc4763/RFdiffusion2/namd_md/systems')

BG='#f5f8fc'; GRID='#dde5f0'; INK='#0d1b2a'; INK2='#475c74'; INK3='#8898aa'
RED='#c0392b'; BLUE='#1a56db'

plt.rcParams.update({
    'font.family':'sans-serif','font.size':10,
    'axes.facecolor':'white','figure.facecolor':BG,
    'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':GRID,'xtick.color':INK3,'ytick.color':INK3,
    'axes.labelcolor':INK2,'axes.grid':True,'axes.grid.axis':'y',
    'grid.color':GRID,'grid.linewidth':0.7,
})

def get_zn_his(sysdir):
    """Parse Zn-coordinating His resids from zn_colvars.conf."""
    conf = sysdir / 'zn_colvars.conf'
    if not conf.exists():
        # fallback by design name
        name = sysdir.name
        if 'cp' in name:   return {6, 43, 69}
        if 'T100' in name: return {36, 141, 188}
        return set()
    txt = conf.read_text()
    return {int(m) for m in re.findall(r'Zn_HSD(\d+)_NE2', txt)}

def cluster_label(resids, rmsf, zn_his, min_sep=8, thresh=1.5):
    """Return list of (resid, resname, rmsf) to label — tallest peaks, cluster-aware."""
    labeled_pos = list(zn_his)  # Zn-His already labeled separately
    to_label = []
    peaks = [(rv, rid, rn) for rid, rn, rv in zip(resids, rmsf.index.map(
        lambda r: r), rmsf.values) if rv > thresh and rid not in zn_his]
    # build resid→resname map
    return to_label  # handled inline below

def plot_rmsf(sysdir):
    csv = sysdir / 'analysis' / 'rmsf.csv'
    if not csv.exists():
        print(f'  SKIP (no rmsf.csv): {sysdir.name}')
        return

    df = pd.read_csv(csv)
    resids   = df['resid'].values
    resnames = df['resname'].values
    rmsf     = df['rmsf_A'].values
    n_res    = len(resids)
    design   = sysdir.name

    zn_his = get_zn_his(sysdir)

    # Color map: by VALUE
    cmap = cm.Blues
    norm = Normalize(vmin=0, vmax=rmsf.max())
    bar_w = max(0.5, min(0.9, 200 / n_res))

    fig, (ax, tax) = plt.subplots(2, 1, figsize=(14, 7),
        gridspec_kw={'height_ratios': [4, 1.4], 'hspace': 0.22}, facecolor=BG)

    # ── bars ──────────────────────────────────────────────────────────────────
    for rid, rn, rv in zip(resids, resnames, rmsf):
        color = RED if rid in zn_his else cmap(norm(rv))
        ax.bar(rid, rv, width=bar_w, color=color, linewidth=0, zorder=2)

    ax.axhline(1.0, color=INK3,  lw=0.9, ls='--', zorder=3)
    ax.axhline(2.0, color='#d97706', lw=0.9, ls='--', zorder=3)

    # ── labels: Zn-His always; high peaks cluster-aware ───────────────────────
    # Zn-His labels are placed at low y-values and must NOT block nearby peaks.
    # Peak labels use their own exclusion list (sep=8 from each other only).
    peak_labeled_pos = []

    def peak_far_enough(rid, sep=8):
        return all(abs(rid - p) >= sep for p in peak_labeled_pos)

    for rid in sorted(zn_his):
        if rid in set(resids):
            idx = list(resids).index(rid)
            rv  = rmsf[idx]
            ax.text(rid, rv + rmsf.max()*0.02, f'His{rid}',
                    fontsize=7.5, ha='center', va='bottom', color=RED, fontweight='bold')

    peaks = sorted([(rv, rid, rn) for rid, rn, rv in zip(resids, resnames, rmsf)
                    if rv > 2.0 and rid not in zn_his], reverse=True)
    for rv, rid, rn in peaks:
        if peak_far_enough(rid):
            ax.text(rid, rv + rmsf.max()*0.02, f'{rn}{rid}',
                    fontsize=7, ha='center', va='bottom', color=INK2)
            peak_labeled_pos.append(rid)

    ax.set_xlim(resids[0] - 1, resids[-1] + 1)
    ax.set_ylim(bottom=0, top=rmsf.max() * 1.22)
    ax.set_xlabel('Residue Position', fontsize=11)
    ax.set_ylabel('RMSF (Å)', fontsize=11)
    ax.set_title(f'Per-residue RMSF — {design}', fontsize=12,
                 loc='left', pad=8, color=INK, fontweight='bold')

    ax.legend(handles=[
        Patch(facecolor=cmap(norm(rmsf.max()*0.5)),
              label='RMSF (sequential blue: low → high)'),
        Patch(facecolor=RED,
              label=f'Zn-coordinating His ({", ".join(f"His{r}" for r in sorted(zn_his))})'),
    ], fontsize=9, loc='upper left')

    # reference line annotations
    _, yhi = ax.get_ylim()
    ax.text(resids[-1] + 0.5, 1.0, '1.0 Å', fontsize=7.5, color=INK3, va='center')
    ax.text(resids[-1] + 0.5, 2.0, '2.0 Å', fontsize=7.5, color='#d97706', va='center')

    # ── summary table ─────────────────────────────────────────────────────────
    tax.axis('off')
    max_idx  = int(np.argmax(rmsf))
    max_rid  = resids[max_idx]; max_rn = resnames[max_idx]; max_rv = rmsf[max_idx]
    last5    = set(resids[-5:])
    max_note = 'C-terminal tail' if max_rid in last5 else ''

    tbl_data = [
        ['Mean RMSF', f'{rmsf.mean():.3f}', f'all 1–{resids[-1]}', '—'],
        ['Maximum',   f'{max_rv:.3f}',       f'{max_rid} ({max_rn})', max_note],
    ]
    for rid in sorted(zn_his):
        if rid in set(resids):
            idx = list(resids).index(rid)
            tbl_data.append([f'His{rid} (Zn ligand)', f'{rmsf[idx]:.3f}',
                             f'{rid} (HSD)', 'Zn-coord.'])

    tbl = tax.table(cellText=tbl_data,
                    colLabels=['Metric', 'RMSF (Å)', 'Residue', 'Note'],
                    loc='center', cellLoc='center')
    tbl.auto_set_font_size(False); tbl.set_fontsize(9.5); tbl.scale(1, 1.5)

    for (r, c), cell in tbl.get_celld().items():
        cell.set_edgecolor(GRID)
        if r == 0:
            cell.set_facecolor('#dde8f5')
            cell.set_text_props(fontweight='bold', color=INK)
        else:
            cell.set_facecolor('white')
            if c == 1:
                color = RED if r - 1 >= 2 else BLUE
                cell.set_text_props(color=color, fontweight='bold')

    out = sysdir / 'analysis' / 'rmsf_plot.png'
    fig.savefig(out, dpi=150, bbox_inches='tight', facecolor=BG)
    plt.close(fig)
    print(f'  Saved: {out}')

# ── run for all systems ───────────────────────────────────────────────────────
systems = sorted(SYSROOT.iterdir())
print(f'Found {len(systems)} systems')
for sysdir in systems:
    if sysdir.is_dir():
        print(f'Processing {sysdir.name} ...')
        try:
            plot_rmsf(sysdir)
        except Exception as e:
            print(f'  ERROR: {e}')

print('\nAll done.')
