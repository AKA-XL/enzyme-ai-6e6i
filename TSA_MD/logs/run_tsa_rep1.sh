#!/bin/bash
#SBATCH --job-name=TSA_rep1
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/TSA_MD/logs/TSA_rep1_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/TSA_MD/logs/TSA_rep1_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --gres=gpu:1
#SBATCH --account=def-hpcg1830
#SBATCH --time=24:00:00

module purge
module load cuda/12.2 2>/dev/null || module load cuda/11.0

echo "=== TSA Replicate 1 | seed 12345 | started $(date) ==="
echo "Node: $(hostname)"
echo "GPU:  $(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null)"

echo "--- Minimization (5000 steps) ---"
/global/home/hpc4763/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3 +p8 +setcpuaffinity +devices 0 /global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/rep1/min.conf > /global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/rep1/min.log
[ $? -ne 0 ] && echo "MIN FAILED" && exit 1

echo "--- Heating (0.5 ns) ---"
/global/home/hpc4763/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3 +p8 +setcpuaffinity +devices 0 /global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/rep1/heat.conf > /global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/rep1/heat.log
[ $? -ne 0 ] && echo "HEAT FAILED" && exit 1

echo "--- Equilibration (2 ns) ---"
/global/home/hpc4763/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3 +p8 +setcpuaffinity +devices 0 /global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/rep1/equil.conf > /global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/rep1/equil.log
[ $? -ne 0 ] && echo "EQUIL FAILED" && exit 1

echo "--- Production (50 ns) ---"
/global/home/hpc4763/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3 +p8 +setcpuaffinity +devices 0 /global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/rep1/prod.conf > /global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/rep1/prod.log
[ $? -ne 0 ] && echo "PROD FAILED" && exit 1

echo ""
echo "=== TSA Replicate 1 complete: $(date) ==="
grep '^PERFORMANCE:' /global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/rep1/prod.log | tail -1

echo "Frame count:"
/global/software/python/anaconda3-2024.06-1/bin/python3 - << 'PYEOF'
import MDAnalysis as mda, warnings; warnings.filterwarnings('ignore')
import os
d = '/global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/rep1'
u = mda.Universe(os.path.join(d,'..','ionized.psf'), os.path.join(d,'prod.dcd'))
u.trajectory[-1]
print(f'  {u.trajectory.n_frames} frames, last t = {u.trajectory.time/1000:.2f} ns')
PYEOF
