#!/bin/bash
# resume_from_equil.sh
# Resume 3 replicates from equilibration stage (min + heat already done).

set -euo pipefail

SYSDIR=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3
LOGDIR=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs

echo "Submitting 3 replicates resuming from equil..."

for REP in 1 2 3; do
    REPDIR=$SYSDIR/rep${REP}

    SCRIPT=$LOGDIR/resume_gaff2_rep${REP}.sh
    cat > "$SCRIPT" << SBATCH
#!/bin/bash
#SBATCH --job-name=gaff2_tsa_rep${REP}
#SBATCH --output=$LOGDIR/gaff2_rep${REP}_%j.out
#SBATCH --error=$LOGDIR/gaff2_rep${REP}_%j.err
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
echo "Rep ${REP} resuming from equil: \$(date)"
echo "Node: \$(hostname)"
echo "GPU:  \$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null)"

# Write per-rep wrapper confs (REPDIR set explicitly so [pwd] is not needed)
for STAGE in equil prod; do
    cat > $REPDIR/\${STAGE}.conf << CONF
set REPDIR $REPDIR
source $SYSDIR/\${STAGE}.conf
CONF
done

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
echo "All 3 replicates submitted. Monitor with: squeue -u $USER"
