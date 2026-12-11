#!/usr/bin/env python3
"""Fix RMSF: redo with trajectory alignment for one design.
Usage: python3 fix_rmsf.py <design_name>
"""
import sys, os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import csv as csv_mod
import warnings
warnings.filterwarnings('ignore')

import MDAnalysis as mda
from MDAnalysis.analysis.rms import RMSF
from MDAnalysis.analysis import align as mda_align

DESIGN  = sys.argv[1]
NAMD_MD = "/global/home/hpc4763/RFdiffusion2/namd_md"
SYSDIR  = f"{NAMD_MD}/systems/6E6I_{DESIGN}"
OUTDIR  = f"{SYSDIR}/analysis"

PSF  = f"{SYSDIR}/ionized.psf"
dcds = [f"{SYSDIR}/{n}" for n in ["prod.dcd","prod_gpu.dcd","prod_gpu2.dcd"]
        if os.path.exists(f"{SYSDIR}/{n}")]

# Style
BG     = '#f5f8fc'
GRID   = '#dde5f0'
INK1   = '#0d1b2a'
INK2   = '#475c74'
INK3   = '#8898aa'
ACCENT = '#2563eb'
ZN_COL = '#c2410c'

def styled_ax(ax):
    ax.set_facecolor('white')
    for sp in ax.spines.values(): sp.set_color(GRID)
    ax.tick_params(colors=INK3, labelsize=8.5)
    ax.yaxis.grid(True, color=GRID, linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)

# Parse colvars
def parse_colvars(path):
    zn_num = None; his_entries = []
    with open(path) as f: content = f.read()
    colvar_blocks = []
    i = 0
    while i < len(content):
        m = re.search(r'\bcolvar\s*\{', content[i:])
        if not m: break
        start = i + m.end(); depth = 1; j = start
        while j < len(content) and depth > 0:
            if content[j] == '{': depth += 1
            elif content[j] == '}': depth -= 1
            j += 1
        colvar_blocks.append(content[start: j - 1])
        i = i + m.start() + 1
    for blk in colvar_blocks:
        nm  = re.search(r'name\s+(\S+)', blk)
        g1  = re.search(r'group1\s*\{[^}]*atomNumbers\s+(\d+)', blk)
        g2  = re.search(r'group2\s*\{[^}]*atomNumbers\s+(\d+)', blk)
        if nm and g1 and g2:
            zn_num = int(g1.group(1)); his_entries.append((int(g2.group(1)), nm.group(1)))
    return zn_num, his_entries

_, his_list = parse_colvars(f"{SYSDIR}/zn_colvars.conf")
his_resids = set()
for _, label in his_list:
    m = re.search(r'(?:His|HSD|HSE|HSP)(\d+)', label, re.IGNORECASE)
    if m: his_resids.add(int(m.group(1)))

print(f"[RMSF fix] {DESIGN} — loading trajectory ({dcds})...")
u = mda.Universe(PSF, dcds)
ca_atoms = u.select_atoms("protein and name CA")
resids   = ca_atoms.resids
resnames = ca_atoms.resnames
n_res    = ca_atoms.n_residues

print(f"  Frames: {u.trajectory.n_frames}, Cα atoms: {n_res}")
print("  Aligning trajectory to frame 0 (in-memory)...")
aligner = mda_align.AlignTraj(u, u, select='protein and name CA', in_memory=True)
aligner.run()

print("  Computing RMSF...")
rmsf_ana = RMSF(ca_atoms)
rmsf_ana.run()
rmsf_vals = rmsf_ana.results.rmsf

print(f"  RMSF mean {rmsf_vals.mean():.2f} ± {rmsf_vals.std():.2f} Å  max {rmsf_vals.max():.2f} Å")

# Save CSV (overwrite the bad one)
with open(f"{OUTDIR}/rmsf.csv", 'w', newline='') as f:
    w = csv_mod.writer(f)
    w.writerow(['resid', 'resname', 'segname', 'rmsf_A'])
    for rid, rname, rv in zip(resids, resnames, rmsf_vals):
        seg = ca_atoms.select_atoms(f'resid {rid}').segids[0]
        w.writerow([rid, rname, seg, f'{rv:.6f}'])

# Identify Zn-His bars
from matplotlib.cm import Blues
cmap_vals = np.linspace(0.22, 0.87, n_res)
bar_colors = [ZN_COL if rid in his_resids else Blues(cmap_vals[i])
              for i, rid in enumerate(resids)]

# Annotate peaks (RMSF > mean + 2σ)
threshold = rmsf_vals.mean() + 2 * rmsf_vals.std()
peaks = [(rv, rid, rname) for rv, rid, rname in zip(rmsf_vals, resids, resnames)
         if rv > threshold or rid in his_resids]
peak_sorted = sorted(peaks, key=lambda x: x[1])
merged, i = [], 0
while i < len(peak_sorted):
    rv, rid, rn = peak_sorted[i]
    g_v, g_r, g_n = [rv], [rid], [rn]
    j = i + 1
    while j < len(peak_sorted) and peak_sorted[j][1] - g_r[-1] <= 2:
        g_v.append(peak_sorted[j][0]); g_r.append(peak_sorted[j][1])
        g_n.append(peak_sorted[j][2]); j += 1
    x_c = sum(g_r)/len(g_r); y_t = max(g_v)
    lbl = (f'{g_n[0][:3].title()}{g_r[0]}' if len(g_r)==1
           else f'{g_n[0][:3].title()}{g_r[0]}–{g_r[-1]}')
    merged.append((y_t, x_c, lbl)); i = j

fig, ax = plt.subplots(figsize=(14, 5), dpi=180)
fig.patch.set_facecolor(BG)
styled_ax(ax)
ax.bar(resids, rmsf_vals, color=bar_colors, width=0.85, zorder=3)
ax.axhline(1.0, color='#94a3b8', linewidth=0.8, linestyle='--', zorder=4)
ax.axhline(2.0, color='#d97706', linewidth=0.8, linestyle='--', zorder=4)
for y_t, x_c, lbl in merged:
    ax.annotate(lbl, xy=(x_c, y_t), xytext=(0, 5),
                textcoords='offset points', ha='center', fontsize=7,
                color=INK2, arrowprops=dict(arrowstyle='-', color=GRID, lw=0.5))
ax.set_xlim(resids[0]-1, resids[-1]+1)
ax.set_xlabel('Residue', fontsize=10, color=INK2)
ax.set_ylabel('RMSF (Å)', fontsize=10, color=INK2)
ax.set_title(f'Per-residue RMSF (aligned) — 6E6I_{DESIGN}', fontsize=11, color=INK1,
             loc='left', pad=8)
from matplotlib.patches import Patch
legend_els = [Patch(facecolor=Blues(0.55), label='Non-Zn residues'),
              Patch(facecolor=ZN_COL, label='Zn-coordinating His')]
ax.legend(handles=legend_els, fontsize=8.5, edgecolor=GRID, labelcolor=INK2,
          framealpha=0.92, loc='upper left')
fig.tight_layout()
fig.savefig(f"{OUTDIR}/rmsf_plot.png", dpi=180, facecolor=BG, bbox_inches='tight')
plt.close(fig)
print(f"  Saved rmsf_plot.png (overwritten)")
print(f"✅  RMSF fix complete for {DESIGN}")
