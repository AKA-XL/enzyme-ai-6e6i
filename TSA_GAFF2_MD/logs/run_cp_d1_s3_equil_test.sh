#!/bin/bash
#SBATCH --job-name=cpd1s3_equil
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/cpd1s3_equil_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/cpd1s3_equil_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --gres=gpu:1
#SBATCH --account=def-hpcg1830
#SBATCH --time=24:00:00

# Short equilibration test for cp_d1_s3 keto system (rep1 only).
# Run min + heat + 2 ns equil — stop before production.
# Inspect equil.colvars.traj to verify colvar stability before submitting 3×50 ns.

set -euo pipefail
module purge
module load cuda/12.2 2>/dev/null || module load cuda/11.0
NAMD=/global/home/hpc4763/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3
SYSNAMD=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/cp_d1_s3_keto
REPDIR=$SYSNAMD/rep1

echo "cp_d1_s3 equil test started: $(date)"
echo "Node: $(hostname)"
echo "GPU:  $(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null)"

for STAGE in min heat equil; do
    cat > $REPDIR/${STAGE}.conf << CONF
set REPDIR $REPDIR
source $SYSNAMD/${STAGE}.conf
CONF
done

echo "--- Minimization ---"
$NAMD +p8 +setcpuaffinity +devices 0 $REPDIR/min.conf  > $REPDIR/min.log  2>&1

echo "--- Heating ---"
$NAMD +p8 +setcpuaffinity +devices 0 $REPDIR/heat.conf > $REPDIR/heat.log 2>&1

echo "--- Equilibration (2 ns) ---"
$NAMD +p8 +setcpuaffinity +devices 0 $REPDIR/equil.conf > $REPDIR/equil.log 2>&1

echo "cp_d1_s3 equil test finished: $(date)"
echo ""
echo "=== COLVAR CHECK (last 10 lines of equil.colvars.traj) ==="
tail -10 $REPDIR/equil.colvars.traj 2>/dev/null || echo "No colvars.traj found"
echo ""
echo "=== Colvar means (zn_his11, zn_his36, zn_his99, zn_tsa_coo, zn_c6) ==="
# Headers: step zn_his11 zn_his36 zn_his99 zn_tsa_coo zn_c6
awk 'NR>1 {h11+=$2; h36+=$3; h99+=$4; coo+=$5; c6+=$6; n++}
     END {if(n>0) printf "  zn_his11=%.3f  zn_his36=%.3f  zn_his99=%.3f  zn_tsa_coo=%.3f  zn_c6=%.3f  (n=%d frames)\n", h11/n, h36/n, h99/n, coo/n, c6/n, n}' \
    $REPDIR/equil.colvars.traj 2>/dev/null || echo "Cannot parse colvars.traj"
