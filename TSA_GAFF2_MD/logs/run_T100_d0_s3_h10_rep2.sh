#!/bin/bash
#SBATCH --job-name=s3h10_rep2
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/s3h10_rep2_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/s3h10_rep2_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --gres=gpu:1
#SBATCH --account=def-hpcg1830
#SBATCH --time=36:00:00

# T100_d0_s3 keto-TSA NAC, His10/141/188 Zn cradle variant.
# 36 h walltime: Frontenac routes to a partition automatically from --time
# (an explicit --partition=gpubase_14days is rejected by this scheduler).
# 24 h was not enough when a replicate landed on a slow node
# when a replicate landed on a slow node (cp_d1_s3 rep3 ran at ~35 ns/day).

set -euo pipefail
module purge
module load cuda/12.2 2>/dev/null || module load cuda/11.0
NAMD=/global/home/hpc4763/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3
SYSNAMD=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3_keto_h10

for STAGE in min heat equil prod; do
    cat > $SYSNAMD/rep2/${STAGE}.conf << CONF
set REPDIR $SYSNAMD/rep2
source $SYSNAMD/${STAGE}.conf
CONF
done

echo "Rep 2 started: $(date)"
echo "Node: $(hostname)"
echo "GPU:  $(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null)"

echo "--- Minimization ---"
$NAMD +p8 +setcpuaffinity +devices 0 $SYSNAMD/rep2/min.conf   > $SYSNAMD/rep2/min.log   2>&1
echo "--- Heating ---"
$NAMD +p8 +setcpuaffinity +devices 0 $SYSNAMD/rep2/heat.conf  > $SYSNAMD/rep2/heat.log  2>&1
echo "--- Equilibration ---"
$NAMD +p8 +setcpuaffinity +devices 0 $SYSNAMD/rep2/equil.conf > $SYSNAMD/rep2/equil.log 2>&1
echo "--- Production (50 ns) ---"
$NAMD +p8 +setcpuaffinity +devices 0 $SYSNAMD/rep2/prod.conf  > $SYSNAMD/rep2/prod.log  2>&1

echo "Rep 2 finished: $(date)"
grep "TIMING:" $SYSNAMD/rep2/prod.log | tail -1
