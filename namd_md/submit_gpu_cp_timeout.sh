#!/bin/bash
# submit_gpu_cp_timeout.sh
# GPU continuation for cp designs that will time out on CPU.
# Cancels the running CPU jobs, picks up from prod.restart.* checkpoint,
# appends frames to existing prod.dcd for a continuous trajectory.
#
# Designs: cp_d0_s0, cp_d0_s1, cp_d0_s2, cp_d0_s4, cp_d0_s5, cp_d1_s6
# Usage: bash submit_gpu_cp_timeout.sh

NAMD_MD=/global/home/hpc4763/RFdiffusion2/namd_md
NAMD3=/global/home/hpc4763/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3
TOPPAR=$NAMD_MD/toppar
LOG_DIR=$NAMD_MD/logs

mkdir -p "$LOG_DIR"

# Designs and their running CPU job IDs to cancel
declare -A CPU_JOBS
CPU_JOBS[6E6I_cp_d0_s0]=12067733
CPU_JOBS[6E6I_cp_d0_s1]=12067734
CPU_JOBS[6E6I_cp_d0_s2]=12067735
CPU_JOBS[6E6I_cp_d0_s4]=12067736
CPU_JOBS[6E6I_cp_d0_s5]=12067737
CPU_JOBS[6E6I_cp_d1_s6]=12067746

DESIGNS=(6E6I_cp_d0_s0 6E6I_cp_d0_s1 6E6I_cp_d0_s2 6E6I_cp_d0_s4 6E6I_cp_d0_s5 6E6I_cp_d1_s6)

echo "=== Cancelling CPU jobs for at-risk designs ==="
for DESIGN in "${DESIGNS[@]}"; do
    JOBID=${CPU_JOBS[$DESIGN]}
    echo "  scancel $JOBID  ($DESIGN)"
    scancel "$JOBID"
done
echo "Waiting 10 s for job state to settle..."
sleep 10

echo ""
echo "=== Submitting GPU continuation jobs ==="

for DESIGN in "${DESIGNS[@]}"; do
    SYSDIR=$NAMD_MD/systems/$DESIGN

    XSC=$SYSDIR/prod.restart.xsc
    if [[ ! -f "$XSC" ]]; then
        echo "  SKIP $DESIGN — no prod.restart.xsc"
        continue
    fi

    RESTART_STEP=$(awk 'NR==3{print $1}' "$XSC")
    REMAINING_STEPS=$((25000000 - RESTART_STEP))

    if [[ "$REMAINING_STEPS" -le 0 ]]; then
        echo "  SKIP $DESIGN — already complete (step $RESTART_STEP)"
        continue
    fi

    # Write GPU continuation config
    CONF=$SYSDIR/prod_gpu.conf
    cat > "$CONF" << EOF
# GPU continuation — resumes from CPU prod checkpoint
# Restart step: $RESTART_STEP  Remaining: $REMAINING_STEPS steps (~$(echo "scale=1; $REMAINING_STEPS*2/1000000" | bc) ns)

structure          $SYSDIR/ionized.psf
coordinates        $SYSDIR/ionized.pdb

binCoordinates     $SYSDIR/prod.restart.coor
binVelocities      $SYSDIR/prod.restart.vel
extendedSystem     $SYSDIR/prod.restart.xsc
firsttimestep      $RESTART_STEP

paraTypeCharmm     on
parameters         $TOPPAR/par_all36_prot.prm
parameters         $TOPPAR/par_water_ions.prm
parameters         $TOPPAR/par_hvs.prm

exclude            scaled1-4
oneFourScaling     1.0
cutoff             12.0
switching          on
switchdist         10.0
pairlistdist       14.0
margin             2.0

PME                yes
PMEGridSpacing     1.0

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

wrapNearest        on
wrapWater          on

GPUresident        on

colvars            on
colvarsConfig      $SYSDIR/zn_colvars.conf

# Append to existing prod.dcd so trajectory is continuous
outputName         $SYSDIR/prod
appenddcd          yes
dcdfreq            25000
restartfreq        50000
outputEnergies     5000
xstFreq            50000

numsteps           $REMAINING_STEPS
EOF

    # Submit GPU job
    JOBID=$(sbatch --parsable \
        --job-name="gpu_cp_$(echo $DESIGN | grep -oP 'd\d_s\d')" \
        --output="$LOG_DIR/gpu_cp_${DESIGN}_%j.out" \
        --error="$LOG_DIR/gpu_cp_${DESIGN}_%j.err" \
        --ntasks=1 \
        --cpus-per-task=8 \
        --mem=32G \
        --gres=gpu:a100:1 \
        --account=def-hpcg1830 \
        --time=15:00:00 \
        --wrap="
module purge
module load StdEnv/2023 gcc/12.3 cuda/12.2 2>/dev/null || \
module load StdEnv/2020 cuda/11.0 2>/dev/null || true

echo 'Job started: \$(date)'
echo 'Node: \$(hostname)'
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null
echo 'Design: $DESIGN'
echo 'Restart step: $RESTART_STEP  Remaining: $REMAINING_STEPS steps'
echo ''

$NAMD3 +p 8 +devices 0 +setcpuaffinity $CONF 2>&1 | tee -a $SYSDIR/prod.log

echo ''
echo 'Job finished: \$(date)'
grep '^PERFORMANCE:' $SYSDIR/prod.log | tail -1
")

    NS_DONE=$(echo "scale=1; $RESTART_STEP * 2 / 1000000" | bc)
    NS_LEFT=$(echo "scale=1; $REMAINING_STEPS * 2 / 1000000" | bc)
    echo "  $DESIGN -> GPU job $JOBID  (resume at ${NS_DONE} ns, ${NS_LEFT} ns remaining)"
done

echo ""
echo "Done. GPU jobs at ~155 ns/day → each should finish in ~2-4 hours."
echo "Monitor: squeue -u \$USER"
