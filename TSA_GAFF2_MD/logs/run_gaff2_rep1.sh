#!/bin/bash
#SBATCH --job-name=gaff2_tsa_rep1
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/gaff2_rep1_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/gaff2_rep1_%j.err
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
echo "Rep 1 started: $(date)"
echo "Node: $(hostname)"
echo "GPU:  $(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null)"

# Write per-rep wrapper confs that set REPDIR before sourcing the shared conf.
# NAMD changes its working directory to the conf file's directory, so placing
# the wrapper in REPDIR makes [pwd] resolve correctly for colvars output.
for STAGE in min heat equil prod; do
    cat > /global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3/rep1/${STAGE}.conf << CONF
set REPDIR /global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3/rep1
source /global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3/${STAGE}.conf
CONF
done

echo "--- Minimization ---"
$NAMD +p8 +setcpuaffinity +devices 0 \
      /global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3/rep1/min.conf  > /global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3/rep1/min.log  2>&1

echo "--- Heating ---"
$NAMD +p8 +setcpuaffinity +devices 0 \
      /global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3/rep1/heat.conf > /global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3/rep1/heat.log 2>&1

echo "--- Equilibration ---"
$NAMD +p8 +setcpuaffinity +devices 0 \
      /global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3/rep1/equil.conf > /global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3/rep1/equil.log 2>&1

echo "--- Production (50 ns) ---"
$NAMD +p8 +setcpuaffinity +devices 0 \
      /global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3/rep1/prod.conf  > /global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3/rep1/prod.log  2>&1

echo "Rep 1 finished: $(date)"
echo "Final timestep:"
grep "TIMING:" prod.log | tail -1
