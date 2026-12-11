#!/usr/bin/env python3
"""
Extract the representative snapshot from the 6E6I_T100_d0_s3 production MD.

Method: two-pass ensemble-average RMSD
  Pass 1 — align every frame on backbone (Kabsch), accumulate mean positions
            for the active-site atoms (backbone + Zn + Zn-His NE2/ND1)
  Pass 2 — RMSD of each frame to that mean
  Select  — frame with lowest RMSD to the mean = most representative

WHY NOT FRAME 0?
  RMSD to frame 0 is always 0 for frame 0 — trivially "minimum".
  RMSD to the ensemble mean picks the frame that looks most like
  the time-averaged structure, which is physically meaningful.

Output (all in systems/6E6I_T100_d0_s3/):
  rep_frame.pdb          — full-system PDB at the representative frame
  rep_frame_info.txt     — frame index, time, RMSD stats
  analysis/rep_rmsd_to_mean.csv  — full RMSD-to-mean time series
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np
from pathlib import Path
import MDAnalysis as mda

SYSDIR  = Path('/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3')
OUTDIR  = SYSDIR
PSF     = SYSDIR / 'ionized.psf'
DCD     = SYSDIR / 'prod_v2.dcd'

# Zn-coordinating His resids for T100 design
ZN_HIS  = [36, 141, 188]

u = mda.Universe(str(PSF), str(DCD))
N = u.trajectory.n_frames
print(f'Loaded: {N} frames  ({u.trajectory[0].time/1000:.3f}–{u.trajectory[-1].time/1000:.1f} ns)',
      flush=True)

# ── Define the active-site selection used for the RMSD ───────────────────────
# Backbone + Zn + Zn-His heavy atoms (NE2, ND1, CG, CD2, CE1)
his_sel = ' or '.join(f'resid {r}' for r in ZN_HIS)
ASSITE  = (f'(backbone) or '
           f'(resname ZN2 and name ZN) or '
           f'(({his_sel}) and not name H*)')
print(f'Active-site selection: {ASSITE}', flush=True)

# Reference for Kabsch alignment = backbone of frame 0
u.trajectory[0]
bb_ref  = u.select_atoms('backbone').positions.copy()
n_bb    = len(bb_ref)

as_atoms = u.select_atoms(ASSITE)
n_as     = as_atoms.n_atoms
print(f'Active-site atoms: {n_as}', flush=True)

# ── Pass 1: accumulate mean active-site structure (backbone-aligned) ──────────
as_sum = np.zeros((n_as, 3))
for i, ts in enumerate(u.trajectory):
    bb = u.select_atoms('backbone')
    # Kabsch rotation: align current backbone to frame-0 backbone
    A = bb.positions - bb.positions.mean(0)
    B = bb_ref       - bb_ref.mean(0)
    H = A.T @ B
    UU, _, Vt = np.linalg.svd(H)
    if np.linalg.det(Vt.T @ UU.T) < 0:
        Vt[-1] *= -1
    R = Vt.T @ UU.T
    # Translate current frame so backbone centroid = frame-0 centroid, then rotate
    as_pos  = u.select_atoms(ASSITE).positions
    as_pos  = (R @ (as_pos - bb.positions.mean(0)).T).T + bb_ref.mean(0)
    as_sum += as_pos
    if i % 200 == 0:
        print(f'  Pass 1  frame {i}/{N}', flush=True)

as_mean = as_sum / N
print('  Mean active-site structure computed.', flush=True)

# ── Pass 2: RMSD of each frame to the mean ───────────────────────────────────
rmsd_to_mean = np.zeros(N)
time_ns      = np.zeros(N)
for i, ts in enumerate(u.trajectory):
    time_ns[i] = ts.time / 1000.0
    bb = u.select_atoms('backbone')
    A  = bb.positions - bb.positions.mean(0)
    B  = bb_ref       - bb_ref.mean(0)
    H  = A.T @ B
    UU, _, Vt = np.linalg.svd(H)
    if np.linalg.det(Vt.T @ UU.T) < 0:
        Vt[-1] *= -1
    R = Vt.T @ UU.T
    as_pos = u.select_atoms(ASSITE).positions
    as_pos = (R @ (as_pos - bb.positions.mean(0)).T).T + bb_ref.mean(0)
    diff   = as_pos - as_mean
    rmsd_to_mean[i] = np.sqrt((diff**2).sum(1).mean())
    if i % 200 == 0:
        print(f'  Pass 2  frame {i}/{N}', flush=True)

rep_frame = int(np.argmin(rmsd_to_mean))
rep_time  = time_ns[rep_frame]
rep_rmsd  = rmsd_to_mean[rep_frame]

print(f'\n  Representative frame : {rep_frame}  (t = {rep_time:.2f} ns)', flush=True)
print(f'  RMSD to mean         : {rep_rmsd:.4f} Å', flush=True)
print(f'  Mean RMSD (all)      : {rmsd_to_mean.mean():.4f} Å', flush=True)
print(f'  Frame 0 RMSD to mean : {rmsd_to_mean[0]:.4f} Å', flush=True)

# ── Write PDB ─────────────────────────────────────────────────────────────────
u.trajectory[rep_frame]
u.select_atoms('all').write(str(OUTDIR / 'rep_frame.pdb'))
print(f'  Written: {OUTDIR}/rep_frame.pdb', flush=True)

# ── Write info file ───────────────────────────────────────────────────────────
info = [
    'Representative Frame — 6E6I_T100_d0_s3 (prod_v2.dcd)',
    '=' * 52,
    f'Frame index : {rep_frame}',
    f'Time        : {rep_time:.2f} ns',
    '',
    f'RMSD to ensemble mean (active-site): {rep_rmsd:.4f} Å',
    f'Mean RMSD across all frames         : {rmsd_to_mean.mean():.4f} Å',
    f'Frame 0 RMSD to mean                : {rmsd_to_mean[0]:.4f} Å',
    '',
    'Active-site selection for RMSD:',
    f'  backbone + Zn + His{ZN_HIS} heavy atoms',
    '',
    'Method: Kabsch backbone alignment + active-site RMSD to ensemble mean.',
    'Frame 0 RMSD != 0 because RMSD is vs. the time-averaged structure.',
    '',
    f'Output PDB: {OUTDIR}/rep_frame.pdb',
]
with open(OUTDIR / 'rep_frame_info.txt', 'w') as f:
    f.write('\n'.join(info) + '\n')

# ── Save RMSD-to-mean time series ─────────────────────────────────────────────
(OUTDIR / 'analysis').mkdir(exist_ok=True)
np.savetxt(str(OUTDIR / 'analysis' / 'rep_rmsd_to_mean.csv'),
           np.column_stack([np.arange(N), time_ns, rmsd_to_mean]),
           delimiter=',',
           header='frame,time_ns,rmsd_to_mean_A',
           comments='')

print('\nDone.')
print(f'  pymol {OUTDIR}/rep_frame.pdb')
