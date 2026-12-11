#!/bin/bash
#SBATCH --job-name=cpd1s3_rep3
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/cpd1s3_rep3_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/cpd1s3_rep3_%j.err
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
SYSNAMD=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/cp_d1_s3_keto

for STAGE in min heat equil prod; do
    cat > $SYSNAMD/rep3/${STAGE}.conf << CONF
set REPDIR $SYSNAMD/rep3
source $SYSNAMD/${STAGE}.conf
CONF
done

echo "Rep 3 started: $(date)"
echo "Node: $(hostname)"
echo "GPU:  $(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null)"

echo "--- Minimization ---"
$NAMD +p8 +setcpuaffinity +devices 0 $SYSNAMD/rep3/min.conf  > $SYSNAMD/rep3/min.log  2>&1
echo "--- Heating ---"
$NAMD +p8 +setcpuaffinity +devices 0 $SYSNAMD/rep3/heat.conf > $SYSNAMD/rep3/heat.log 2>&1
echo "--- Equilibration ---"
$NAMD +p8 +setcpuaffinity +devices 0 $SYSNAMD/rep3/equil.conf > $SYSNAMD/rep3/equil.log 2>&1
echo "--- Production (50 ns) ---"
$NAMD +p8 +setcpuaffinity +devices 0 $SYSNAMD/rep3/prod.conf  > $SYSNAMD/rep3/prod.log  2>&1

echo "Rep 3 finished: $(date)"
grep "TIMING:" $SYSNAMD/rep3/prod.log | tail -1
