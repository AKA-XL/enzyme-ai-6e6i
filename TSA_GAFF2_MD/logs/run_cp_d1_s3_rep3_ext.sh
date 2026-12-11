#!/bin/bash
#SBATCH --job-name=cpd1s3_rep3_ext
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/cpd1s3_rep3_ext_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/cpd1s3_rep3_ext_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --gres=gpu:1
#SBATCH --account=def-hpcg1830
#SBATCH --time=18:00:00
#SBATCH --exclude=frnt143

# Continue cp_d1_s3 rep3 production from step 16750000 (33.5 ns) to 25000000 (50 ns).
# Original job 12495713 hit the 24 h limit on frnt143 (~35 ns/day).

set -euo pipefail
module purge
module load cuda/12.2 2>/dev/null || module load cuda/11.0
NAMD=/global/home/hpc4763/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3
PYTHON=/global/software/python/anaconda3-2024.06-1/bin/python3
SYSNAMD=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/cp_d1_s3_keto

echo "Rep 3 continuation started: $(date)"
echo "Node: $(hostname)"
echo "GPU:  $(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null)"

echo "--- Production continuation (33.5 -> 50 ns) ---"
$NAMD +p8 +setcpuaffinity +devices 0 $SYSNAMD/rep3/prod_ext.conf > $SYSNAMD/rep3/prod_ext.log 2>&1

echo "Rep 3 continuation finished: $(date)"
grep "TIMING:" $SYSNAMD/rep3/prod_ext.log | tail -1

echo "--- NAC analysis (all 3 reps, rep3 = prod.dcd + prod_ext.dcd) ---"
$PYTHON -W ignore $SYSNAMD/analysis/nac_analysis_cp_d1_s3.py
