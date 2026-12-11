#!/usr/bin/env python3
"""
TSA MD analysis — extends backbone analysis with TSA-specific metrics.

Computes per-frame:
  1. TSA heavy-atom RMSD (ligand stability in pocket)
  2. Zn–O05 and Zn–O08 distances (bidentate chelation integrity)
  3. Zn–His distances (same as HVS MD, for comparison)
  4. Key active-site contacts:
       TSA O04/O05 (gem-diol OHs) ← Tyr190 OH, Glu282 OE1/OE2
       TSA O01/O02 (carboxylate)  ← Arg72 NH1/NH2, Arg234 NH1/NH2

Outputs to systems/6E6I_<design>_tsa/analysis/:
  tsa_ligand_rmsd.csv
  zn_distances.csv
  tsa_contacts.csv
  tsa_ligand_rmsd_plot.png
  zn_distances_plot.png
  tsa_contacts_plot.png

Usage: python3 analyze_tsa.py <design_name>
"""
import sys, os, re, warnings
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import csv

warnings.filterwarnings('ignore')
import MDAnalysis as mda
from MDAnalysis.analysis.rms import RMSD

DESIGN  = sys.argv[1]
NAMD_MD = "/global/home/hpc4763/RFdiffusion2/namd_md"
SYSDIR  = f"{NAMD_MD}/systems/6E6I_{DESIGN}_tsa"
OUTDIR  = f"{SYSDIR}/analysis"
os.makedirs(OUTDIR, exist_ok=True)

PSF  = f"{SYSDIR}/ionized.psf"
dcds = [f"{SYSDIR}/{n}" for n in ["prod.dcd", "prod_gpu.dcd", "prod_gpu2.dcd"]
        if os.path.exists(f"{SYSDIR}/{n}")]

if not dcds:
    print("ERROR: No production DCDs found.")
    sys.exit(1)

print(f"[TSA analysis] {DESIGN}  — {len(dcds)} DCD(s): {dcds}")
u = mda.Universe(PSF, dcds)
n_frames = u.trajectory.n_frames
print(f"  Frames: {n_frames}")

# ── Atom selections ───────────────────────────────────────────────────────────
tsa_heavy  = u.select_atoms("resname TSA and not name H*")
zn_atom    = u.select_atoms("resname ZN2")
tsa_O_keto = u.select_atoms("resname TSA and name O05")   # α-keto arm (coordinates Zn)
tsa_O_coo  = u.select_atoms("resname TSA and name O07")   # carboxylate arm (coordinates Zn)
tsa_O_gem1 = u.select_atoms("resname TSA and name O11")   # gem-diol OH-1 (was keto C=O)
tsa_O_gem2 = u.select_atoms("resname TSA and name O12")   # gem-diol OH-2 (new atom)
tyr190_OH  = u.select_atoms("resname TYR and resid 190 and name OH")
glu282_OE  = u.select_atoms("resname GLU and resid 282 and name OE1 OE2")
arg72_NH   = u.select_atoms("resname ARG and resid 72  and name NH1 NH2")
arg234_NH  = u.select_atoms("resname ARG and resid 234 and name NH1 NH2")

# His NE2 coordinating Zn (from colvars conf)
colvars_f = f"{SYSDIR}/tsa_colvars.conf"
his_NE2 = []
if os.path.exists(colvars_f):
    with open(colvars_f) as f:
        for block in re.findall(r'atomNumbers\s+(\d+)', f.read()):
            idx = int(block)
            sel = u.select_atoms(f"bynum {idx}")
            if sel.n_atoms and sel.names[0] == 'NE2':
                his_NE2.append((sel, idx))

print(f"  TSA heavy atoms: {tsa_heavy.n_atoms}")
print(f"  Zn atoms: {zn_atom.n_atoms}")
print(f"  Zn–O(keto) atom: {tsa_O_keto.n_atoms}  Zn–O(coo) atom: {tsa_O_coo.n_atoms}")
print(f"  His NE2 (colvars): {len(his_NE2)}")

# ── Plotting style ────────────────────────────────────────────────────────────
BG = '#f5f8fc'; GRID = '#dde5f0'; INK1 = '#0d1b2a'; INK2 = '#475c74'
INK3 = '#8898aa'; ACCENT = '#2563eb'; ZN_COL = '#c2410c'; GEM_COL = '#16a34a'

def styled_ax(ax):
    ax.set_facecolor('white')
    for sp in ax.spines.values(): sp.set_color(GRID)
    ax.tick_params(colors=INK3, labelsize=8.5)
    ax.yaxis.grid(True, color=GRID, linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)

# ── 1. TSA ligand RMSD ────────────────────────────────────────────────────────
print("  Computing TSA ligand RMSD...")
ref_pos = tsa_heavy.positions.copy()   # initial frame
rmsd_rows = []
for ts in u.trajectory:
    d = tsa_heavy.positions - ref_pos
    tsa_rmsd = np.sqrt((d**2).sum(axis=1).mean())
    rmsd_rows.append({'frame': ts.frame, 'time_ns': ts.time/1000.0, 'tsa_rmsd_A': tsa_rmsd})

with open(f"{OUTDIR}/tsa_ligand_rmsd.csv", 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['frame','time_ns','tsa_rmsd_A']); w.writeheader(); w.writerows(rmsd_rows)

fig, ax = plt.subplots(figsize=(10,4), dpi=150)
fig.patch.set_facecolor(BG); styled_ax(ax)
t_arr = np.array([r['time_ns'] for r in rmsd_rows])
v_arr = np.array([r['tsa_rmsd_A'] for r in rmsd_rows])
ax.plot(t_arr, v_arr, color=ACCENT, lw=1.2, label='TSA RMSD')
ax.axhline(1.5, color='#94a3b8', lw=0.8, ls='--')
ax.set_xlabel('Time (ns)', fontsize=10, color=INK2)
ax.set_ylabel('RMSD (Å)', fontsize=10, color=INK2)
ax.set_title(f'TSA Ligand Heavy-Atom RMSD — 6E6I_{DESIGN}', fontsize=11, color=INK1, loc='left', pad=8)
ax.legend(fontsize=8.5, edgecolor=GRID, labelcolor=INK2)
fig.tight_layout(); fig.savefig(f"{OUTDIR}/tsa_ligand_rmsd_plot.png", dpi=150, facecolor=BG, bbox_inches='tight')
plt.close()
print(f"  TSA RMSD: mean {v_arr.mean():.2f} ± {v_arr.std():.2f} Å  max {v_arr.max():.2f} Å")

# ── 2. Zn–O bidentate distances ───────────────────────────────────────────────
print("  Computing Zn–O bidentate distances...")
zn_rows = []
for ts in u.trajectory:
    row = {'frame': ts.frame, 'time_ns': ts.time/1000.0}
    if zn_atom.n_atoms:
        zp = zn_atom.positions[0]
        if tsa_O_keto.n_atoms:
            row['Zn_O05_A'] = float(np.linalg.norm(tsa_O_keto.positions[0] - zp))
        if tsa_O_coo.n_atoms:
            row['Zn_O07_A'] = float(np.linalg.norm(tsa_O_coo.positions[0] - zp))
        for sel, idx in his_NE2:
            row[f'Zn_His{idx}_A'] = float(np.linalg.norm(sel.positions[0] - zp))
    zn_rows.append(row)

fields = list(zn_rows[0].keys()) if zn_rows else []
# update key references for downstream plot/summary
with open(f"{OUTDIR}/zn_distances.csv", 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(zn_rows)

fig, axes = plt.subplots(2, 1, figsize=(10,7), dpi=150, sharex=True)
fig.patch.set_facecolor(BG)
t_arr = np.array([r['time_ns'] for r in zn_rows])

ax = axes[0]; styled_ax(ax)
for key, col, lbl in [('Zn_O05_A', ZN_COL, 'Zn–O05 (α-keto)'), ('Zn_O07_A', ACCENT, 'Zn–O07 (carboxylate)')]:
    if key in fields:
        v = np.array([r.get(key, np.nan) for r in zn_rows])
        ax.plot(t_arr, v, color=col, lw=1.1, label=lbl)
ax.axhline(2.1, color='#94a3b8', lw=0.8, ls='--', label='Target 2.1 Å')
ax.set_ylabel('Distance (Å)', fontsize=10, color=INK2)
ax.set_title('Zn–TSA Bidentate Distances', fontsize=10, color=INK1, loc='left')
ax.legend(fontsize=8, edgecolor=GRID, labelcolor=INK2)

ax = axes[1]; styled_ax(ax)
his_cols = ['#6366f1','#f59e0b','#10b981']
for i, (sel, idx) in enumerate(his_NE2):
    key = f'Zn_His{idx}_A'
    if key in fields:
        v = np.array([r.get(key, np.nan) for r in zn_rows])
        ax.plot(t_arr, v, color=his_cols[i % len(his_cols)], lw=1.1, label=f'Zn–His(NE2) atom {idx}')
ax.axhline(2.1, color='#94a3b8', lw=0.8, ls='--')
ax.set_xlabel('Time (ns)', fontsize=10, color=INK2)
ax.set_ylabel('Distance (Å)', fontsize=10, color=INK2)
ax.set_title('Zn–His Distances', fontsize=10, color=INK1, loc='left')
ax.legend(fontsize=8, edgecolor=GRID, labelcolor=INK2)

fig.tight_layout(); fig.savefig(f"{OUTDIR}/zn_distances_plot.png", dpi=150, facecolor=BG, bbox_inches='tight')
plt.close()

# ── 3. Active-site contacts ───────────────────────────────────────────────────
print("  Computing active-site contacts...")
contact_rows = []
for ts in u.trajectory:
    row = {'frame': ts.frame, 'time_ns': ts.time/1000.0}
    def min_dist(sel_a, sel_b):
        if sel_a.n_atoms and sel_b.n_atoms:
            d = np.linalg.norm(sel_a.positions[:, None] - sel_b.positions[None, :], axis=2)
            return float(d.min())
        return np.nan
    row['gem1_Tyr190_A'] = min_dist(tsa_O_gem1, tyr190_OH)
    row['gem2_Tyr190_A'] = min_dist(tsa_O_gem2, tyr190_OH)
    row['gem_Glu282_A']  = min(min_dist(tsa_O_gem1, glu282_OE), min_dist(tsa_O_gem2, glu282_OE))
    row['coo_Arg72_A']   = min_dist(tsa_O_coo, arg72_NH) if tsa_O_coo.n_atoms else np.nan
    row['coo_Arg234_A']  = min_dist(tsa_O_coo, arg234_NH)
    contact_rows.append(row)

fields_c = list(contact_rows[0].keys())
with open(f"{OUTDIR}/tsa_contacts.csv", 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fields_c); w.writeheader(); w.writerows(contact_rows)

fig, ax = plt.subplots(figsize=(10,5), dpi=150)
fig.patch.set_facecolor(BG); styled_ax(ax)
t_arr = np.array([r['time_ns'] for r in contact_rows])
palette = ['#2563eb','#7c3aed','#16a34a','#dc2626','#ea580c']
labels  = {'gem1_Tyr190_A':'O11(gem-OH)···Tyr190', 'gem2_Tyr190_A':'O12(gem-OH)···Tyr190',
           'gem_Glu282_A':'gem-OH···Glu282', 'coo_Arg72_A':'O07(COO⁻)···Arg72',
           'coo_Arg234_A':'O07(COO⁻)···Arg234'}
for i, (key, lbl) in enumerate(labels.items()):
    v = np.array([r.get(key, np.nan) for r in contact_rows])
    ax.plot(t_arr, v, color=palette[i], lw=1.0, label=lbl)
ax.axhline(3.5, color='#94a3b8', lw=0.8, ls='--', label='H-bond cutoff 3.5 Å')
ax.set_xlabel('Time (ns)', fontsize=10, color=INK2)
ax.set_ylabel('Min distance (Å)', fontsize=10, color=INK2)
ax.set_title(f'TSA Active-Site Contacts — 6E6I_{DESIGN}', fontsize=11, color=INK1, loc='left', pad=8)
ax.legend(fontsize=8, edgecolor=GRID, labelcolor=INK2, ncol=2)
fig.tight_layout(); fig.savefig(f"{OUTDIR}/tsa_contacts_plot.png", dpi=150, facecolor=BG, bbox_inches='tight')
plt.close()

# ── Summary ───────────────────────────────────────────────────────────────────
print(f"\n{'='*60}")
print(f"TSA MD Analysis Summary: {DESIGN}")
print(f"{'='*60}")
print(f"  Frames: {n_frames}")
print(f"  TSA RMSD:  mean {v_arr.mean():.2f} ± {v_arr.std():.2f} Å  (plateau last 25 ns: "
      f"{v_arr[t_arr >= 25.0].mean():.2f} Å)")
if 'Zn_O05_A' in fields:
    v = np.array([r.get('Zn_O05_A', np.nan) for r in zn_rows])
    print(f"  Zn–O05 (α-keto):     mean {np.nanmean(v):.2f} ± {np.nanstd(v):.2f} Å")
if 'Zn_O07_A' in fields:
    v = np.array([r.get('Zn_O07_A', np.nan) for r in zn_rows])
    print(f"  Zn–O07 (carboxylate): mean {np.nanmean(v):.2f} ± {np.nanstd(v):.2f} Å")
for key, lbl in labels.items():
    v = np.array([r.get(key, np.nan) for r in contact_rows])
    print(f"  {lbl}: mean {np.nanmean(v):.2f} Å")
print(f"\n  Output: {OUTDIR}")
print("  Files: tsa_ligand_rmsd.csv  zn_distances.csv  tsa_contacts.csv")
print("         tsa_ligand_rmsd_plot.png  zn_distances_plot.png  tsa_contacts_plot.png")
