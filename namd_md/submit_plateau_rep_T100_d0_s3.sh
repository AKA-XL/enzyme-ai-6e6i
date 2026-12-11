#!/bin/bash
#SBATCH --job-name=plat_rep_T100
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/plat_rep_T100_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/plat_rep_T100_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --account=def-hpcg1830
#SBATCH --time=00:30:00

PYTHON=/global/software/python/anaconda3-2024.06-1/bin/python3
echo "Job started: $(date)"

$PYTHON - << 'PYEOF'
import warnings; warnings.filterwarnings('ignore')
import numpy as np
from pathlib import Path
import MDAnalysis as mda
from MDAnalysis.analysis.align import rotation_matrix

SYSDIR = Path('/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3')
ZN_HIS = [36, 141, 188]
PLATEAU_NS = 25.0

u = mda.Universe(str(SYSDIR/'ionized.psf'), str(SYSDIR/'prod_v2.dcd'))
N = u.trajectory.n_frames

# Plateau frame indices
plateau_idx = [i for i, ts in enumerate(u.trajectory)
               if ts.time / 1000.0 >= PLATEAU_NS]
n_plat = len(plateau_idx)
t0 = u.trajectory[plateau_idx[0]].time / 1000.0
t1 = u.trajectory[plateau_idx[-1]].time / 1000.0
print(f'Total frames: {N}  |  Plateau: {n_plat} frames  (t={t0:.1f}–{t1:.1f} ns)', flush=True)

# Active-site selection: backbone + Zn + Zn-His heavy atoms
his_sel = ' or '.join(f'resid {r}' for r in ZN_HIS)
ASSITE  = (f'(backbone) or (resname ZN2 and name ZN) or '
           f'(({his_sel}) and not name H*)')

# Reference backbone for Kabsch (frame 0)
u.trajectory[0]
bb_ref  = u.select_atoms('backbone').positions.copy()      # (N_bb, 3)
cen_ref = bb_ref.mean(0)
bb_ref0 = bb_ref - cen_ref                                # centred

n_as = u.select_atoms(ASSITE).n_atoms
print(f'Active-site atoms: {n_as}', flush=True)

def align_frame(u):
    """Return active-site positions aligned to frame-0 backbone."""
    bb  = u.select_atoms('backbone').positions
    cen = bb.mean(0)
    R, _ = rotation_matrix(bb - cen, bb_ref0)             # (3, 3)
    ats  = u.select_atoms(ASSITE).positions
    return (R @ (ats - cen).T).T + cen_ref                # (n_as, 3)

# ── Pass 1: plateau mean ──────────────────────────────────────────────────────
as_sum = np.zeros((n_as, 3))
for count, fi in enumerate(plateau_idx):
    u.trajectory[fi]
    as_sum += align_frame(u)
    if count % 100 == 0:
        print(f'  Pass 1  {count}/{n_plat}', flush=True)

plat_mean = as_sum / n_plat
print('  Plateau mean computed.', flush=True)

# ── Pass 2: RMSD of each plateau frame to plateau mean ───────────────────────
best_rmsd = np.inf
best_fi   = -1
results   = []

for count, fi in enumerate(plateau_idx):
    u.trajectory[fi]
    aligned = align_frame(u)
    diff    = aligned - plat_mean
    rmsd    = np.sqrt((diff**2).sum(1).mean())
    results.append((fi, u.trajectory.time/1000.0, rmsd))
    if rmsd < best_rmsd:
        best_rmsd = rmsd
        best_fi   = fi
    if count % 100 == 0:
        print(f'  Pass 2  {count}/{n_plat}', flush=True)

rmsds      = np.array([r[2] for r in results])
plat_stats = f'mean={rmsds.mean():.3f} A  sigma={rmsds.std():.3f} A'
best_t     = next(r[1] for r in results if r[0] == best_fi)

print(f'\nPlateau representative frame : {best_fi}  (t = {best_t:.2f} ns)', flush=True)
print(f'RMSD to plateau mean         : {best_rmsd:.4f} A', flush=True)
print(f'Plateau RMSD stats           : {plat_stats}', flush=True)

# ── Write PDB ─────────────────────────────────────────────────────────────────
u.trajectory[best_fi]
u.select_atoms('all').write(str(SYSDIR / 'rep_frame_plateau.pdb'))
print(f'Written: rep_frame_plateau.pdb', flush=True)

# ── Write info ────────────────────────────────────────────────────────────────
info = [
    'Plateau Representative Frame — 6E6I_T100_d0_s3 (prod_v2.dcd)',
    '=' * 56,
    f'Frame index : {best_fi}',
    f'Time        : {best_t:.2f} ns',
    '',
    f'RMSD to plateau mean ({PLATEAU_NS}–50 ns): {best_rmsd:.4f} A',
    f'Plateau RMSD: {plat_stats}',
    '',
    'Active-site selection for RMSD:',
    f'  backbone + Zn + His{ZN_HIS} heavy atoms',
    '',
    'Method: Kabsch backbone alignment, mean computed from plateau frames only.',
    f'Output PDB: {SYSDIR}/rep_frame_plateau.pdb',
]
(SYSDIR / 'rep_frame_plateau_info.txt').write_text('\n'.join(info) + '\n')

# ── Save CSV ──────────────────────────────────────────────────────────────────
(SYSDIR / 'analysis').mkdir(exist_ok=True)
np.savetxt(str(SYSDIR / 'analysis' / 'rep_plateau_rmsd.csv'),
           np.array([(fi, t, r) for fi, t, r in results]),
           delimiter=',', header='frame,time_ns,rmsd_to_plateau_mean_A', comments='')
print('Written: analysis/rep_plateau_rmsd.csv', flush=True)
print('\nDone.', flush=True)
PYEOF

echo ""
echo "Job finished: $(date)"
cat /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/rep_frame_plateau_info.txt
