#!/bin/bash
# submit_keto_replicates.sh
# Submit 3 independent keto-TSA NAC-MD replicates to Frontenac.
# Run AFTER submit_keto_build.sh has completed successfully.
#
# Usage: bash submit_keto_replicates.sh

set -euo pipefail

NAMD_SYSDIR=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3_keto
LOGDIR=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs

# Verify build output exists before submitting
for f in \
    /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_keto/system.prmtop \
    /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_keto/system.inpcrd \
    /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_keto/constraints.pdb \
    $NAMD_SYSDIR/keto_colvars.conf \
    $NAMD_SYSDIR/min.conf \
    $NAMD_SYSDIR/heat.conf \
    $NAMD_SYSDIR/equil.conf \
    $NAMD_SYSDIR/prod.conf; do
    if [[ ! -f "$f" ]]; then
        echo "ERROR: Missing file: $f"
        echo "Run submit_keto_build.sh first."
        exit 1
    fi
done

echo "All prerequisite files found. Submitting 3 keto replicates..."

for REP in 1 2 3; do
    REPDIR=$NAMD_SYSDIR/rep${REP}
    mkdir -p "$REPDIR"

    SCRIPT=$LOGDIR/run_keto_rep${REP}.sh
    cat > "$SCRIPT" << SBATCH
#!/bin/bash
#SBATCH --job-name=keto_nac_rep${REP}
#SBATCH --output=$LOGDIR/keto_rep${REP}_%j.out
#SBATCH --error=$LOGDIR/keto_rep${REP}_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --gres=gpu:1
#SBATCH --account=def-hpcg1830
#SBATCH --time=24:00:00

set -euo pipefail
module purge
module load cuda/12.2 2>/dev/null || module load cuda/11.0
NAMD=/global/home/hpc4763/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3
echo "Rep ${REP} started: \$(date)"
echo "Node: \$(hostname)"
echo "GPU:  \$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null)"

# Write per-rep wrapper confs that set REPDIR before sourcing the shared conf.
for STAGE in min heat equil prod; do
    cat > $REPDIR/\${STAGE}.conf << CONF
set REPDIR $REPDIR
source $NAMD_SYSDIR/\${STAGE}.conf
CONF
done

echo "--- Minimization ---"
\$NAMD +p8 +setcpuaffinity +devices 0 \\
      $REPDIR/min.conf  > $REPDIR/min.log  2>&1

echo "--- Heating ---"
\$NAMD +p8 +setcpuaffinity +devices 0 \\
      $REPDIR/heat.conf > $REPDIR/heat.log 2>&1

echo "--- Equilibration ---"
\$NAMD +p8 +setcpuaffinity +devices 0 \\
      $REPDIR/equil.conf > $REPDIR/equil.log 2>&1

echo "--- Production (50 ns) ---"
\$NAMD +p8 +setcpuaffinity +devices 0 \\
      $REPDIR/prod.conf  > $REPDIR/prod.log  2>&1

echo "Rep ${REP} finished: \$(date)"
echo "Final timestep:"
grep "TIMING:" $REPDIR/prod.log | tail -1
SBATCH

    chmod +x "$SCRIPT"
    JOB=$(sbatch "$SCRIPT")
    echo "  rep${REP}: $JOB"
done

echo ""
echo "All 3 keto replicates submitted. Monitor with: squeue -u $USER"
echo ""
echo "After production completes, run the NAC analysis:"
echo "  python3 /global/home/hpc4763/RFdiffusion2/namd_md/scripts/10_nac_analysis.py"
