#!/usr/bin/env python3
"""
Backbone RMSD over time + per-residue Cα RMSF for a NAMD trajectory.

Usage:
    python3 analyze_rmsd_rmsf.py <psf> <dcd> <out_dir> [step_ps]

Outputs (in out_dir):
    rmsd.csv  — frame, time_ns, rmsd_A
    rmsf.csv  — resid, resname, segname, rmsf_A
    summary.txt
"""

import sys
import os
import numpy as np

import MDAnalysis as mda
from MDAnalysis.analysis import rms, align

# ── arguments ────────────────────────────────────────────────────────────────
if len(sys.argv) < 4:
    print(__doc__)
    sys.exit(1)

psf_file = sys.argv[1]
dcd_file = sys.argv[2]
out_dir  = sys.argv[3]
step_ps  = float(sys.argv[4]) if len(sys.argv) > 4 else 50.0  # ps per frame

os.makedirs(out_dir, exist_ok=True)

# ── load trajectory ──────────────────────────────────────────────────────────
print(f"Loading {psf_file} + {dcd_file} ...")
u = mda.Universe(psf_file, dcd_file)
n_frames = len(u.trajectory)
print(f"  {n_frames} frames, {len(u.atoms)} atoms")

# ── RMSD over time ───────────────────────────────────────────────────────────
print("Computing backbone RMSD ...")

# Align each frame to frame 0 and record RMSD
# MDAnalysis RMSD: reference = frame 0, mobile = each frame, aligned in place
R = rms.RMSD(
    u,
    select="protein and backbone",   # atoms used for both alignment and RMSD
    groupselections=None,
    ref_frame=0,
)
R.run(verbose=True)

# R.results.rmsd columns: [frame_index, time_ps, rmsd_Å]
rmsd_data = R.results.rmsd
time_ns   = rmsd_data[:, 1] / 1000.0   # ps → ns
rmsd_vals = rmsd_data[:, 2]

rmsd_path = os.path.join(out_dir, "rmsd.csv")
with open(rmsd_path, "w") as f:
    f.write("frame,time_ns,rmsd_A\n")
    for i, (t, r) in enumerate(zip(time_ns, rmsd_vals)):
        f.write(f"{i},{t:.4f},{r:.6f}\n")
print(f"  -> {rmsd_path}")

# ── RMSF per residue (Cα) ────────────────────────────────────────────────────
print("Aligning trajectory for RMSF ...")

# AlignTraj modifies coordinates in-memory so RMSF sees aligned frames
aligner = align.AlignTraj(
    u, u,
    select="protein and backbone",
    in_memory=True,       # load all frames into RAM (~372 MB × coords)
    verbose=True,
)
aligner.run()

print("Computing per-residue Cα RMSF ...")
ca_atoms = u.select_atoms("protein and name CA")
RMSF = rms.RMSF(ca_atoms, verbose=True)
RMSF.run()

rmsf_path = os.path.join(out_dir, "rmsf.csv")
with open(rmsf_path, "w") as f:
    f.write("resid,resname,segname,rmsf_A\n")
    for atom, rmsf_val in zip(ca_atoms, RMSF.results.rmsf):
        f.write(f"{atom.resid},{atom.resname},{atom.segid},{rmsf_val:.6f}\n")
print(f"  -> {rmsf_path}")

# ── summary ──────────────────────────────────────────────────────────────────
rmsd_min   = rmsd_vals.min()
rmsd_max   = rmsd_vals.max()
rmsd_final = rmsd_vals[-1]
rmsd_mean  = rmsd_vals.mean()

rmsf_arr   = RMSF.results.rmsf
rmsf_min   = rmsf_arr.min()
rmsf_max   = rmsf_arr.max()
rmsf_mean  = rmsf_arr.mean()

# top-5 most flexible residues
top5_idx   = np.argsort(rmsf_arr)[-5:][::-1]

summary_lines = [
    f"Design         : {os.path.basename(os.path.dirname(out_dir))}",
    f"Frames         : {n_frames}",
    f"Simulation time: {(n_frames - 1) * step_ps / 1000:.1f} ns",
    "",
    f"Backbone RMSD  : min={rmsd_min:.3f} Å  mean={rmsd_mean:.3f} Å  "
    f"max={rmsd_max:.3f} Å  final={rmsd_final:.3f} Å",
    "",
    f"Cα RMSF        : min={rmsf_min:.3f} Å  mean={rmsf_mean:.3f} Å  max={rmsf_max:.3f} Å",
    "",
    "Top 5 most flexible residues:",
]
for idx in top5_idx:
    atom = ca_atoms[idx]
    summary_lines.append(
        f"  {atom.resname}{atom.resid} ({atom.segid})  {rmsf_arr[idx]:.3f} Å"
    )

summary_text = "\n".join(summary_lines)
print("\n=== Summary ===")
print(summary_text)

summary_path = os.path.join(out_dir, "summary.txt")
with open(summary_path, "w") as f:
    f.write(summary_text + "\n")
print(f"\n  -> {summary_path}")
print("Done.")
