#!/bin/bash
# submit_gaff2_replicates.sh
# Submit 3 independent GAFF2 TSA-MD replicates to Frontenac.
# Run AFTER verifying the gem-diol structure in PyMOL.
#
# Usage: bash submit_gaff2_replicates.sh

set -euo pipefail

SYSDIR=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3
LOGDIR=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs

# Verify system files exist before submitting
for f in \
    /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_gaff2/system.prmtop \
    /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_gaff2/system.inpcrd \
    /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_gaff2/constraints.pdb \
    $SYSDIR/gaff2_colvars.conf; do
    if [[ ! -f "$f" ]]; then
        echo "ERROR: Missing file: $f"
        echo "Run steps 1-4 first (parameterize, build, write_colvars)."
        exit 1
    fi
done

echo "All prerequisite files found. Submitting 3 replicates..."

for REP in 1 2 3; do
    REPDIR=$SYSDIR/rep${REP}
    mkdir -p "$REPDIR"

    SCRIPT=$LOGDIR/run_gaff2_rep${REP}.sh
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
echo "Rep ${REP} started: \$(date)"
echo "Node: \$(hostname)"
echo "GPU:  \$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null)"

# Write per-rep wrapper confs that set REPDIR before sourcing the shared conf.
# NAMD changes its working directory to the conf file's directory, so placing
# the wrapper in REPDIR makes [pwd] resolve correctly for colvars output.
for STAGE in min heat equil prod; do
    cat > $REPDIR/\${STAGE}.conf << CONF
set REPDIR $REPDIR
source $SYSDIR/\${STAGE}.conf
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
grep "TIMING:" prod.log | tail -1
SBATCH

    chmod +x "$SCRIPT"
    JOB=$(sbatch "$SCRIPT")
    echo "  rep${REP}: $JOB"
done

echo ""
echo "All 3 replicates submitted. Monitor with: squeue -u $USER"
