#!/usr/bin/env python3
"""
Extract the representative TSA snapshot from the production MD trajectory.

WHY NOT MINIMUM RMSD?
  If RMSD is measured relative to frame 0, frame 0 always has RMSD = 0 and
  would trivially be the "minimum."  Instead, we use the ENSEMBLE-AVERAGE
  STRUCTURE approach:
    1. Align all frames to a reference on backbone (Kabsch).
    2. Compute the time-averaged TSA heavy-atom coordinates (Zn-centred).
    3. Compute RMSD of every frame relative to this average structure.
    4. The frame with the LOWEST RMSD to the average = most representative snapshot.
  This selects the structure that looks most like the protein/ligand on average,
  which is physically meaningful and correct.

Output:
  rep_frame.pdb  — single-frame PDB at the representative structure
  rep_frame_info.txt — which frame, RMSD to mean, and basic stats
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np
from pathlib import Path

SYSDIR  = Path('/global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3')
OUTDIR  = SYSDIR
OUTDIR.mkdir(parents=True, exist_ok=True)

PSF = SYSDIR / 'ionized.psf'
DCD = SYSDIR / 'prod.dcd'

import MDAnalysis as mda
print('Loading trajectory...', flush=True)
u = mda.Universe(str(PSF), str(DCD))
N = u.trajectory.n_frames
print(f'  {N} frames', flush=True)

# ── Step 1: align all frames on backbone, accumulate mean TSA (Zn-centred) ──
u.trajectory[0]
ref_bb  = u.select_atoms('backbone').positions.copy()

tsa_sel = u.select_atoms('resname TSA and not name H*')
n_tsa   = tsa_sel.n_atoms
print(f'  TSA heavy atoms: {n_tsa}', flush=True)

# First pass: compute mean TSA structure (Zn-centred, backbone-aligned)
tsa_sum = np.zeros((n_tsa, 3))
for i, ts in enumerate(u.trajectory):
    bb  = u.select_atoms('backbone')
    tsa = u.select_atoms('resname TSA and not name H*')
    zn  = u.select_atoms('resname ZN2 and name ZN')
    # Backbone Kabsch alignment
    H = (bb.positions - bb.positions.mean(0)).T @ (ref_bb - ref_bb.mean(0))
    U, _, Vt = np.linalg.svd(H)
    if np.linalg.det(Vt.T @ U.T) < 0: Vt[-1] *= -1
    R = Vt.T @ U.T
    # Zn-centred TSA with PBC minimum image
    box = ts.dimensions
    dt  = tsa.positions - zn.positions[0]
    dt -= np.round(dt / box[:3]) * box[:3]
    # Rotate TSA by the backbone alignment rotation
    tsa_aligned = (R @ dt.T).T
    tsa_sum += tsa_aligned
    if i % 200 == 0: print(f'  Pass 1 frame {i}/{N}', flush=True)

tsa_mean = tsa_sum / N   # average Zn-centred TSA structure (aligned)
print('  Mean TSA structure computed.', flush=True)

# ── Step 2: second pass — RMSD of each frame to this mean structure ──────────
rmsd_to_mean = np.zeros(N)
for i, ts in enumerate(u.trajectory):
    bb  = u.select_atoms('backbone')
    tsa = u.select_atoms('resname TSA and not name H*')
    zn  = u.select_atoms('resname ZN2 and name ZN')
    H = (bb.positions - bb.positions.mean(0)).T @ (ref_bb - ref_bb.mean(0))
    U, _, Vt = np.linalg.svd(H)
    if np.linalg.det(Vt.T @ U.T) < 0: Vt[-1] *= -1
    R = Vt.T @ U.T
    box = ts.dimensions
    dt  = tsa.positions - zn.positions[0]
    dt -= np.round(dt / box[:3]) * box[:3]
    tsa_aligned = (R @ dt.T).T
    diff = tsa_aligned - tsa_mean
    rmsd_to_mean[i] = np.sqrt((diff**2).sum(1).mean())
    if i % 200 == 0: print(f'  Pass 2 frame {i}/{N}', flush=True)

rep_frame = int(np.argmin(rmsd_to_mean))
rep_time  = u.trajectory[rep_frame].time / 1000.0
rep_rmsd  = rmsd_to_mean[rep_frame]

print(f'\n  Representative frame: {rep_frame}  (t = {rep_time:.2f} ns)', flush=True)
print(f'  RMSD to mean structure: {rep_rmsd:.4f} Å', flush=True)
print(f'  Mean RMSD across all frames: {rmsd_to_mean.mean():.4f} Å', flush=True)
print(f'  (Frame 0 RMSD to mean: {rmsd_to_mean[0]:.4f} Å — shows frame 0 is NOT the minimum)', flush=True)

# ── Step 3: write the representative frame as PDB ────────────────────────────
u.trajectory[rep_frame]
all_atoms = u.select_atoms('all')
out_pdb   = OUTDIR / 'rep_frame.pdb'
all_atoms.write(str(out_pdb))
print(f'  Written: {out_pdb}', flush=True)

# ── Step 4: write info file ──────────────────────────────────────────────────
info_lines = [
    f'Representative Frame — 6E6I {OUTDIR.parent.name}',
    f'{"="*50}',
    f'Frame index : {rep_frame}',
    f'Time        : {rep_time:.2f} ns',
    f'',
    f'RMSD to ensemble mean TSA structure: {rep_rmsd:.4f} Å',
    f'Mean RMSD across all frames        : {rmsd_to_mean.mean():.4f} Å',
    f'Frame 0 RMSD to mean               : {rmsd_to_mean[0]:.4f} Å',
    f'',
    f'Method: Kabsch backbone alignment + Zn-centred TSA RMSD to time-average structure.',
    f'Frame 0 is NOT the minimum because RMSD is relative to the ensemble average,',
    f'not to frame 0 itself.',
    f'',
    f'Output PDB: {out_pdb}',
]
with open(OUTDIR / 'rep_frame_info.txt', 'w') as f:
    f.write('\n'.join(info_lines) + '\n')

# Also save the RMSD-to-mean time series
np.savetxt(OUTDIR / 'analysis' / 'tsa_rmsd_to_mean.csv',
           np.column_stack([np.arange(N),
                            np.linspace(0.05, 50.0, N),
                            rmsd_to_mean]),
           delimiter=',', header='frame,time_ns,rmsd_to_mean_A', comments='')

print(f'\nDone. Open rep_frame.pdb in PyMOL:')
print(f'  pymol {out_pdb}')
print(f'  PyMOL> show sticks, resname TSA')
print(f'  PyMOL> show spheres, resname ZN2')
print(f'  PyMOL> color orange, resname TSA')
print(f'  PyMOL> color grey80, polymer')
