#!/bin/bash
# Submit 3 independent replicate TSA-MD runs for T100_d0_s3.
# Each replicate: min → heat (seed differs) → equil → prod (50 ns, GPU).
# Minimization is included per-rep since there are no shared min checkpoints.

SYSDIR=/global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3
TOPPAR=/global/home/hpc4763/RFdiffusion2/namd_md/toppar
CONSTRAINTS=$SYSDIR/constraints.pdb
LOGDIR=/global/home/hpc4763/RFdiffusion2/TSA_MD/logs
NAMD3=/global/home/hpc4763/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3
PYTHON=/global/software/python/anaconda3-2024.06-1/bin/python3

SEEDS=(12345 23456 34567)
REPS=(1 2 3)

mkdir -p $LOGDIR

for i in 0 1 2; do
    REP=${REPS[$i]}
    SEED=${SEEDS[$i]}
    REPDIR=$SYSDIR/rep${REP}
    mkdir -p $REPDIR

    # ── min.conf ──────────────────────────────────────────────────────────────
    cat > $REPDIR/min.conf << MIN_EOF
structure        $SYSDIR/ionized.psf
coordinates      $SYSDIR/ionized.pdb
extendedSystem   $SYSDIR/ionized.xsc
paraTypeCharmm   on
parameters       $TOPPAR/par_all36_prot.prm
parameters       $TOPPAR/par_water_ions.prm
parameters       $TOPPAR/par_tsa.prm
outputName       $REPDIR/min
restartfreq      1000
dcdfreq          500
outputEnergies   200
temperature      0
COMmotion        no
dielectric       1.0
wrapAll          on
wrapWater        on
exclude          scaled1-4
oneFourScaling   1.0
cutoff           12.0
switching        on
switchdist       10.0
pairlistdist     14.0
PME              yes
PMEGridSpacing   1.0
constraints      on
consref          $CONSTRAINTS
conskfile        $CONSTRAINTS
conskcol         B
constraintScaling 10.0
minimize         5000
reinitvels       10
run              0
MIN_EOF

    # ── heat.conf ─────────────────────────────────────────────────────────────
    cat > $REPDIR/heat.conf << HEAT_EOF
structure        $SYSDIR/ionized.psf
coordinates      $SYSDIR/ionized.pdb
binCoordinates   $REPDIR/min.coor
binVelocities    $REPDIR/min.vel
extendedSystem   $REPDIR/min.xsc
paraTypeCharmm   on
parameters       $TOPPAR/par_all36_prot.prm
parameters       $TOPPAR/par_water_ions.prm
parameters       $TOPPAR/par_tsa.prm
outputName       $REPDIR/heat
restartfreq      5000
dcdfreq          2500
outputEnergies   500
xstFreq          5000
seed             $SEED
timestep         2.0
nonbondedFreq    1
fullElectFrequency 2
exclude          scaled1-4
oneFourScaling   1.0
cutoff           12.0
switching        on
switchdist       10.0
pairlistdist     14.0
margin           2.0
PME              yes
PMEGridSpacing   1.0
wrapAll          on
wrapWater        on
rigidBonds       all
rigidTolerance   0.00001
langevin         on
langevinDamping  1
langevinTemp     298
langevinHydrogen no
GPUresident      on
constraints      on
consref          $CONSTRAINTS
conskfile        $CONSTRAINTS
conskcol         B
constraintScaling 5.0
colvars          on
colvarsConfig    $SYSDIR/tsa_colvars.conf
numsteps         250000
HEAT_EOF

    # ── equil.conf ────────────────────────────────────────────────────────────
    cat > $REPDIR/equil.conf << EQUIL_EOF
structure        $SYSDIR/ionized.psf
coordinates      $SYSDIR/ionized.pdb
binCoordinates   $REPDIR/heat.coor
binVelocities    $REPDIR/heat.vel
extendedSystem   $REPDIR/heat.xsc
paraTypeCharmm   on
parameters       $TOPPAR/par_all36_prot.prm
parameters       $TOPPAR/par_water_ions.prm
parameters       $TOPPAR/par_tsa.prm
outputName       $REPDIR/equil
restartfreq      10000
dcdfreq          5000
outputEnergies   1000
xstFreq          10000
timestep         2.0
nonbondedFreq    1
fullElectFrequency 2
exclude          scaled1-4
oneFourScaling   1.0
cutoff           12.0
switching        on
switchdist       10.0
pairlistdist     14.0
margin           2.0
PME              yes
PMEGridSpacing   1.0
wrapAll          on
wrapWater        on
rigidBonds       all
rigidTolerance   0.00001
langevin         on
langevinDamping  1
langevinTemp     298
langevinHydrogen no
langevinPiston       on
langevinPistonTarget 1.01325
langevinPistonPeriod 200
langevinPistonDecay  100
langevinPistonTemp   298
GPUresident      on
constraints      on
consref          $CONSTRAINTS
conskfile        $CONSTRAINTS
conskcol         B
constraintScaling 1.0
colvars          on
colvarsConfig    $SYSDIR/tsa_colvars.conf
numsteps         1000000
EQUIL_EOF

    # ── prod.conf ─────────────────────────────────────────────────────────────
    cat > $REPDIR/prod.conf << PROD_EOF
structure          $SYSDIR/ionized.psf
coordinates        $SYSDIR/ionized.pdb
binCoordinates     $REPDIR/equil.coor
binVelocities      $REPDIR/equil.vel
extendedSystem     $REPDIR/equil.xsc
paraTypeCharmm     on
parameters         $TOPPAR/par_all36_prot.prm
parameters         $TOPPAR/par_water_ions.prm
parameters         $TOPPAR/par_tsa.prm
outputName         $REPDIR/prod
dcdfreq            25000
restartfreq        500000
outputEnergies     5000
xstFreq            50000
timestep           2.0
nonbondedFreq      1
fullElectFrequency 2
exclude            scaled1-4
oneFourScaling     1.0
cutoff             12.0
switching          on
switchdist         10.0
pairlistdist       14.0
margin             2.0
PME                yes
PMEGridSpacing     1.0
wrapNearest        on
wrapWater          on
rigidBonds         all
rigidTolerance     1e-5
langevin           on
langevinTemp       298
langevinDamping    1
langevinHydrogen   no
langevinPiston         on
langevinPistonTarget   1.01325
langevinPistonPeriod   200
langevinPistonDecay    100
langevinPistonTemp     298
GPUresident        on
colvars            on
colvarsConfig      $SYSDIR/tsa_colvars.conf
numsteps           25000000
PROD_EOF

    # ── SLURM job script ──────────────────────────────────────────────────────
    cat > $LOGDIR/run_tsa_rep${REP}.sh << JOB_EOF
#!/bin/bash
#SBATCH --job-name=TSA_rep${REP}
#SBATCH --output=$LOGDIR/TSA_rep${REP}_%j.out
#SBATCH --error=$LOGDIR/TSA_rep${REP}_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --gres=gpu:1
#SBATCH --account=def-hpcg1830
#SBATCH --time=24:00:00

module purge
module load cuda/12.2 2>/dev/null || module load cuda/11.0

echo "=== TSA Replicate ${REP} | seed ${SEED} | started \$(date) ==="
echo "Node: \$(hostname)"
echo "GPU:  \$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null)"

echo "--- Minimization (5000 steps) ---"
$NAMD3 +p8 +setcpuaffinity +devices 0 $REPDIR/min.conf > $REPDIR/min.log
[ \$? -ne 0 ] && echo "MIN FAILED" && exit 1

echo "--- Heating (0.5 ns) ---"
$NAMD3 +p8 +setcpuaffinity +devices 0 $REPDIR/heat.conf > $REPDIR/heat.log
[ \$? -ne 0 ] && echo "HEAT FAILED" && exit 1

echo "--- Equilibration (2 ns) ---"
$NAMD3 +p8 +setcpuaffinity +devices 0 $REPDIR/equil.conf > $REPDIR/equil.log
[ \$? -ne 0 ] && echo "EQUIL FAILED" && exit 1

echo "--- Production (50 ns) ---"
$NAMD3 +p8 +setcpuaffinity +devices 0 $REPDIR/prod.conf > $REPDIR/prod.log
[ \$? -ne 0 ] && echo "PROD FAILED" && exit 1

echo ""
echo "=== TSA Replicate ${REP} complete: \$(date) ==="
grep '^PERFORMANCE:' $REPDIR/prod.log | tail -1

echo "Frame count:"
$PYTHON - << 'PYEOF'
import MDAnalysis as mda, warnings; warnings.filterwarnings('ignore')
import os
d = '$REPDIR'
u = mda.Universe(os.path.join(d,'..','ionized.psf'), os.path.join(d,'prod.dcd'))
u.trajectory[-1]
print(f'  {u.trajectory.n_frames} frames, last t = {u.trajectory.time/1000:.2f} ns')
PYEOF
JOB_EOF

    chmod +x $LOGDIR/run_tsa_rep${REP}.sh
    JOBID=$(sbatch --parsable $LOGDIR/run_tsa_rep${REP}.sh)
    echo "Submitted TSA rep${REP} (seed=${SEED}) → job ${JOBID}"
done

echo ""
echo "All 3 TSA replicates submitted. Monitor with:"
echo "  squeue -u $USER"
echo ""
echo "Output DCDs will be at:"
for REP in 1 2 3; do
    echo "  $SYSDIR/rep${REP}/prod.dcd"
done
