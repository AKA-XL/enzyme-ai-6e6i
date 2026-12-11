#!/bin/bash
#SBATCH --job-name=native_nac_rep1
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/native_rep1_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/native_rep1_%j.err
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
REPDIR=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/6E6I_native/rep1
SYSDIR=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/6E6I_native

echo "Rep 1 started: $(date)"
echo "Node: $(hostname)"
echo "GPU:  $(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null)"

for STAGE in min heat equil prod; do
    cat > ${REPDIR}/${STAGE}.conf << CONF
set REPDIR ${REPDIR}
source ${SYSDIR}/${STAGE}.conf
CONF
done

echo "--- Minimization ---"
$NAMD +p8 +setcpuaffinity +devices 0 \
      ${REPDIR}/min.conf  > ${REPDIR}/min.log  2>&1

echo "--- Heating ---"
$NAMD +p8 +setcpuaffinity +devices 0 \
      ${REPDIR}/heat.conf > ${REPDIR}/heat.log 2>&1

echo "--- Equilibration ---"
$NAMD +p8 +setcpuaffinity +devices 0 \
      ${REPDIR}/equil.conf > ${REPDIR}/equil.log 2>&1

echo "--- Production (50 ns) ---"
$NAMD +p8 +setcpuaffinity +devices 0 \
      ${REPDIR}/prod.conf  > ${REPDIR}/prod.log  2>&1

echo "Rep 1 finished: $(date)"
echo "Final timestep:"
grep "TIMING:" ${REPDIR}/prod.log | tail -1
