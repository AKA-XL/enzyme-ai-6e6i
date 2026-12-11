#!/bin/bash
#SBATCH --job-name=plat_rep_TSA
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/plat_rep_TSA_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/plat_rep_TSA_%j.err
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

SYSDIR     = Path('/global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3')
PLATEAU_NS = 25.0

u = mda.Universe(str(SYSDIR/'ionized.psf'), str(SYSDIR/'prod.dcd'))
N = u.trajectory.n_frames

plateau_idx = [i for i, ts in enumerate(u.trajectory)
               if ts.time / 1000.0 >= PLATEAU_NS]
n_plat = len(plateau_idx)
t0 = u.trajectory[plateau_idx[0]].time  / 1000.0
t1 = u.trajectory[plateau_idx[-1]].time / 1000.0
print(f'Total frames: {N}  |  Plateau: {n_plat}  (t={t0:.1f}–{t1:.1f} ns)', flush=True)

# Active-site: backbone + TSA heavy atoms + Zn
# (same Zn-centred PBC approach as original extract_rep_frame.py)
TSA_SEL = 'resname TSA and not name H*'
ZN_SEL  = 'resname ZN2 and name ZN'

u.trajectory[0]
bb_ref  = u.select_atoms('backbone').positions.copy()
cen_ref = bb_ref.mean(0)
bb_ref0 = bb_ref - cen_ref

# Build combined active-site: backbone-aligned positions + Zn-centred TSA
n_bb  = u.select_atoms('backbone').n_atoms
n_tsa = u.select_atoms(TSA_SEL).n_atoms
n_zn  = 1
n_as  = n_bb + n_tsa + n_zn
print(f'Active-site atoms: {n_as}  (backbone {n_bb} + TSA {n_tsa} + Zn {n_zn})', flush=True)

def aligned_assite(u, bb_ref0, cen_ref):
    """Return (n_as, 3) array: backbone-aligned bb + Zn + Zn-centred TSA."""
    bb  = u.select_atoms('backbone')
    zn  = u.select_atoms(ZN_SEL)
    tsa = u.select_atoms(TSA_SEL)
    cen = bb.positions.mean(0)
    R, _ = rotation_matrix(bb.positions - cen, bb_ref0)

    bb_al  = (R @ (bb.positions  - cen).T).T + cen_ref      # (n_bb, 3)
    zn_al  = (R @ (zn.positions  - cen).T).T + cen_ref      # (1, 3)

    # TSA: Zn-centred with PBC minimum image, then rotate
    box    = u.trajectory.ts.dimensions
    dt_tsa = tsa.positions - zn.positions[0]
    dt_tsa -= np.round(dt_tsa / box[:3]) * box[:3]
    tsa_al = (R @ dt_tsa.T).T + zn_al                        # (n_tsa, 3)

    return np.vstack([bb_al, zn_al, tsa_al])

# ── Pass 1: plateau mean ──────────────────────────────────────────────────────
as_sum = np.zeros((n_as, 3))
for count, fi in enumerate(plateau_idx):
    u.trajectory[fi]
    as_sum += aligned_assite(u, bb_ref0, cen_ref)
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
    aligned = aligned_assite(u, bb_ref0, cen_ref)
    diff    = aligned - plat_mean
    rmsd    = np.sqrt((diff**2).sum(1).mean())
    results.append((fi, u.trajectory.time / 1000.0, rmsd))
    if rmsd < best_rmsd:
        best_rmsd = rmsd
        best_fi   = fi
    if count % 100 == 0:
        print(f'  Pass 2  {count}/{n_plat}', flush=True)

rmsds  = np.array([r[2] for r in results])
best_t = next(r[1] for r in results if r[0] == best_fi)

print(f'\nPlateau representative frame : {best_fi}  (t = {best_t:.2f} ns)', flush=True)
print(f'RMSD to plateau mean         : {best_rmsd:.4f} A', flush=True)
print(f'Plateau RMSD: mean={rmsds.mean():.3f} A  sigma={rmsds.std():.3f} A', flush=True)

# ── Write PDB ─────────────────────────────────────────────────────────────────
u.trajectory[best_fi]
u.select_atoms('all').write(str(SYSDIR / 'rep_frame_plateau.pdb'))
print(f'Written: rep_frame_plateau.pdb', flush=True)

# ── Write info ────────────────────────────────────────────────────────────────
info = [
    'Plateau Representative Frame — TSA T100_d0_s3 (prod.dcd)',
    '=' * 54,
    f'Frame index : {best_fi}',
    f'Time        : {best_t:.2f} ns',
    '',
    f'RMSD to plateau mean ({PLATEAU_NS}–50 ns): {best_rmsd:.4f} A',
    f'Plateau RMSD: mean={rmsds.mean():.3f} A  sigma={rmsds.std():.3f} A',
    '',
    'Active-site selection: backbone + TSA heavy atoms (Zn-centred) + Zn',
    'Method: Kabsch backbone alignment, mean from plateau frames only.',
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
cat /global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/rep_frame_plateau_info.txt
