#!/bin/bash
#SBATCH --job-name=md_T100_gpu3
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/T100_gpu3_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/T100_gpu3_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --gres=gpu:1
#SBATCH --account=def-hpcg1830

module purge
module load cuda/12.2 2>/dev/null || module load cuda/11.0

NAMD3=/global/home/hpc4763/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3
SYSDIR=/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3

echo "Job started: $(date)"
echo "Node: $(hostname)"
echo "GPU: $(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null)"
echo "Resuming from prod_gpu restart (19.5 ns) → target 39.0 ns"

$NAMD3 +p8 +setcpuaffinity +devices 0 $SYSDIR/prod_gpu3.conf > $SYSDIR/prod_gpu3.log

echo ""
echo "Job finished: $(date)"
grep '^PERFORMANCE:' $SYSDIR/prod_gpu3.log | tail -1
echo "Final frame count:"
/global/software/python/anaconda3-2024.06-1/bin/python3 - <<'EOF'
import MDAnalysis as mda, warnings; warnings.filterwarnings('ignore')
u = mda.Universe('/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/ionized.psf',
                 '/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/prod_gpu3.dcd')
u.trajectory[-1]
print(f'  {u.trajectory.n_frames} frames, last t = {u.trajectory.time/1000:.3f} ns')
EOF
