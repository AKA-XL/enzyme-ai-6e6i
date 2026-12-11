#!/bin/bash
#SBATCH --job-name=md_T100_v2
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/T100_v2_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/T100_v2_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --gres=gpu:1
#SBATCH --account=def-hpcg1830

module purge
module load cuda/12.2 2>/dev/null || module load cuda/11.0

NAMD3=/global/home/hpc4763/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3
SYSDIR=/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3
TOPPAR=/global/home/hpc4763/RFdiffusion2/namd_md/toppar

echo "Job started: $(date)"
echo "Node: $(hostname)"
echo "GPU: $(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null)"

# ── Minimization (reuse existing — system unchanged) ──────────────────────────
echo "=== Minimization ==="
$NAMD3 +p8 +setcpuaffinity +devices 0 $SYSDIR/min.conf > $SYSDIR/min_v2.log
if [ $? -ne 0 ]; then echo "ERROR: minimization failed"; exit 1; fi
echo "  Done: $(date)"

# ── Heating (v2) ──────────────────────────────────────────────────────────────
echo "=== Heating (0 → 298 K, 500 ps) ==="
cat > $SYSDIR/heat_v2.conf << 'HEAT_EOF'
structure   /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/ionized.psf
coordinates /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/ionized.pdb
binCoordinates  /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/min.coor
binVelocities   /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/min.vel
extendedSystem  /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/min.xsc
paraTypeCharmm  on
parameters  /global/home/hpc4763/RFdiffusion2/namd_md/toppar/par_all36_prot.prm
parameters  /global/home/hpc4763/RFdiffusion2/namd_md/toppar/par_water_ions.prm
parameters  /global/home/hpc4763/RFdiffusion2/namd_md/toppar/par_hvs.prm
outputName  /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/heat_v2
restartfreq 5000
dcdfreq     2500
outputEnergies 500
xstFreq     5000
timestep        2.0
nonbondedFreq   1
fullElectFrequency 2
exclude         scaled1-4
oneFourScaling  1.0
cutoff          12.0
switching       on
switchdist      10.0
pairlistdist    14.0
margin          2.0
PME             yes
PMEGridSpacing  1.0
wrapAll         on
wrapWater       on
rigidBonds      all
rigidTolerance  0.00001
langevin        on
langevinDamping 1
langevinTemp    298
langevinHydrogen no
GPUresident     on
constraints       on
consref   /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/constraints.pdb
conskfile /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/constraints.pdb
conskcol          B
constraintScaling 5.0
colvars           on
colvarsConfig     /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/zn_colvars.conf
numsteps        250000
HEAT_EOF

$NAMD3 +p8 +setcpuaffinity +devices 0 $SYSDIR/heat_v2.conf > $SYSDIR/heat_v2.log
if [ $? -ne 0 ]; then echo "ERROR: heating failed"; exit 1; fi
echo "  Done: $(date)"

# ── Equilibration (v2) ────────────────────────────────────────────────────────
echo "=== Equilibration (NPT, 2 ns) ==="
cat > $SYSDIR/equil_v2.conf << 'EQUIL_EOF'
structure   /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/ionized.psf
coordinates /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/ionized.pdb
binCoordinates  /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/heat_v2.coor
binVelocities   /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/heat_v2.vel
extendedSystem  /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/heat_v2.xsc
paraTypeCharmm  on
parameters  /global/home/hpc4763/RFdiffusion2/namd_md/toppar/par_all36_prot.prm
parameters  /global/home/hpc4763/RFdiffusion2/namd_md/toppar/par_water_ions.prm
parameters  /global/home/hpc4763/RFdiffusion2/namd_md/toppar/par_hvs.prm
outputName  /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/equil_v2
restartfreq 10000
dcdfreq     5000
outputEnergies 1000
xstFreq     10000
timestep        2.0
nonbondedFreq   1
fullElectFrequency 2
exclude         scaled1-4
oneFourScaling  1.0
cutoff          12.0
switching       on
switchdist      10.0
pairlistdist    14.0
margin          2.0
PME             yes
PMEGridSpacing  1.0
wrapAll         on
wrapWater       on
rigidBonds      all
rigidTolerance  0.00001
langevin        on
langevinDamping 1
langevinTemp    298
langevinHydrogen no
langevinPiston        on
langevinPistonTarget  1.01325
langevinPistonPeriod  200
langevinPistonDecay   100
langevinPistonTemp    298
GPUresident     on
constraints       on
consref   /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/constraints.pdb
conskfile /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/constraints.pdb
conskcol          B
constraintScaling 1.0
colvars           on
colvarsConfig     /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/zn_colvars.conf
numsteps        1000000
EQUIL_EOF

$NAMD3 +p8 +setcpuaffinity +devices 0 $SYSDIR/equil_v2.conf > $SYSDIR/equil_v2.log
if [ $? -ne 0 ]; then echo "ERROR: equilibration failed"; exit 1; fi
echo "  Done: $(date)"

# ── Production (v2, 50 ns) ────────────────────────────────────────────────────
echo "=== Production (NPT, 50 ns) ==="
$NAMD3 +p8 +setcpuaffinity +devices 0 $SYSDIR/prod_v2.conf > $SYSDIR/prod_v2.log
if [ $? -ne 0 ]; then echo "ERROR: production failed"; exit 1; fi
echo "  Done: $(date)"

echo ""
echo "=== All stages complete: $(date) ==="
grep '^PERFORMANCE:' $SYSDIR/prod_v2.log | tail -1
echo "prod_v2.dcd frame count:"
/global/software/python/anaconda3-2024.06-1/bin/python3 - <<'EOF'
import MDAnalysis as mda, warnings; warnings.filterwarnings('ignore')
u = mda.Universe('/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/ionized.psf',
                 '/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/prod_v2.dcd')
u.trajectory[-1]
print(f'  {u.trajectory.n_frames} frames, last t = {u.trajectory.time/1000:.3f} ns')
EOF
