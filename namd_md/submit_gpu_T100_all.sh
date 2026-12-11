#!/bin/bash
# submit_gpu_T100_all.sh
# Continues production for all 16 T100 designs on GPU (A100),
# picking up from the last CPU checkpoint (prod.restart.*).
# Appends GPU frames to the existing partial prod.dcd.
#
# Usage: bash submit_gpu_T100_all.sh

NAMD_MD=/global/home/hpc4763/RFdiffusion2/namd_md
NAMD3=/global/home/hpc4763/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3
LOG_DIR=$NAMD_MD/logs
TOPPAR=$NAMD_MD/toppar

mkdir -p "$LOG_DIR"

T100_DESIGNS=(
    6E6I_T100_d0_s0
    6E6I_T100_d0_s1
    6E6I_T100_d0_s2
    6E6I_T100_d0_s3
    6E6I_T100_d0_s4
    6E6I_T100_d0_s5
    6E6I_T100_d0_s6
    6E6I_T100_d0_s7
    6E6I_T100_d1_s0
    6E6I_T100_d1_s1
    6E6I_T100_d1_s2
    6E6I_T100_d1_s3
    6E6I_T100_d1_s4
    6E6I_T100_d1_s5
    6E6I_T100_d1_s6
    6E6I_T100_d1_s7
)

echo "Submitting GPU continuation jobs for ${#T100_DESIGNS[@]} T100 designs..."
echo ""

for DESIGN in "${T100_DESIGNS[@]}"; do
    SYSDIR=$NAMD_MD/systems/$DESIGN

    # Read restart step from checkpoint XSC
    XSC=$SYSDIR/prod.restart.xsc
    if [[ ! -f "$XSC" ]]; then
        echo "  SKIP $DESIGN — no prod.restart.xsc found"
        continue
    fi
    RESTART_STEP=$(awk 'NR==3{print $1}' "$XSC")
    REMAINING_STEPS=$((25000000 - RESTART_STEP))

    if [[ "$REMAINING_STEPS" -le 0 ]]; then
        echo "  SKIP $DESIGN — already complete (step $RESTART_STEP)"
        continue
    fi

    # Generate GPU production continuation config
    CONF=$SYSDIR/prod_gpu.conf
    cat > "$CONF" << EOF
# GPU continuation of production — resumes from CPU checkpoint
# Restart step: $RESTART_STEP  Remaining: $REMAINING_STEPS steps

structure          $SYSDIR/ionized.psf
coordinates        $SYSDIR/ionized.pdb

# Restart from last CPU checkpoint
binCoordinates     $SYSDIR/prod.restart.coor
binVelocities      $SYSDIR/prod.restart.vel
extendedSystem     $SYSDIR/prod.restart.xsc
firsttimestep      $RESTART_STEP

# Force field
paraTypeCharmm     on
parameters         $TOPPAR/par_all36_prot.prm
parameters         $TOPPAR/par_water_ions.prm
parameters         $TOPPAR/par_hvs.prm

# Non-bonded
exclude            scaled1-4
oneFourScaling     1.0
cutoff             12.0
switching          on
switchdist         10.0
pairlistdist       14.0
margin             2.0

# PME
PME                yes
PMEGridSpacing     1.0

# Rigid bonds
rigidBonds         all
rigidTolerance     1e-5

# Thermostat (298 K)
langevin           on
langevinTemp       298
langevinDamping    1
langevinHydrogen   no

# Barostat (1 atm NPT)
langevinPiston         on
langevinPistonTarget   1.01325
langevinPistonPeriod   200
langevinPistonDecay    100
langevinPistonTemp     298

# PBC wrapping
wrapNearest        on
wrapWater          on

# GPU integrator
GPUresident        on

# Colvars (Zn restraints)
colvars            on
colvarsConfig      $SYSDIR/zn_colvars.conf

# Output — append to existing prod.dcd so trajectory is continuous
outputName         $SYSDIR/prod
appenddcd          yes
dcdfreq            25000
restartfreq        50000
outputEnergies     5000
xstFreq            50000

# Remaining steps to reach 50 ns
numsteps           $REMAINING_STEPS
EOF

    # Submit SLURM job
    JOBID=$(sbatch --parsable \
        --job-name="gpu_T100_$(echo $DESIGN | grep -oP 'd\d_s\d')" \
        --output="$LOG_DIR/gpu_T100_${DESIGN}_%j.out" \
        --error="$LOG_DIR/gpu_T100_${DESIGN}_%j.err" \
        --ntasks=1 \
        --cpus-per-task=8 \
        --mem=32G \
        --gres=gpu:a100:1 \
        --account=def-hpcg1830 \
        --time=15:00:00 \
        --wrap="
module purge
module load cuda/12.2 2>/dev/null || module load cuda/11.0

echo 'Job started: \$(date)'
echo 'Node: \$(hostname)'
echo 'GPU: \$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null)'
echo 'Design: $DESIGN'
echo 'Restart step: $RESTART_STEP  Remaining steps: $REMAINING_STEPS'
echo ''

$NAMD3 +p 8 +devices 0 +setcpuaffinity $CONF 2>&1 | tee -a $SYSDIR/prod.log

echo ''
echo 'Job finished: \$(date)'
grep '^PERFORMANCE:' $SYSDIR/prod.log | tail -1
")

    NS_DONE=$(echo "scale=1; $RESTART_STEP * 2 / 1000000" | bc)
    NS_LEFT=$(echo "scale=1; $REMAINING_STEPS * 2 / 1000000" | bc)
    echo "  $DESIGN -> job $JOBID  (resume at ${NS_DONE} ns, ${NS_LEFT} ns remaining)"
done

echo ""
echo "All T100 GPU jobs submitted."
echo "At ~155 ns/day each, expected completion: ~$(echo 'scale=1; 38.3/155*24' | bc) hours"
echo "Monitor with: squeue -u \$USER"
