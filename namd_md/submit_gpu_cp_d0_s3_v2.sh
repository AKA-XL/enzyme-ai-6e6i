#!/bin/bash
#SBATCH --job-name=namd_gpu_cp
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/gpu_cp_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/gpu_cp_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --gres=gpu:a100:1
#SBATCH --account=def-hpcg1830
#SBATCH --time=15:00:00

DESIGN="6E6I_cp_d0_s3"
NAMD3=/global/home/hpc4763/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3
NAMD_MD=/global/home/hpc4763/RFdiffusion2/namd_md
SYSDIR=$NAMD_MD/systems/$DESIGN
NAMD_OPTS="+p ${SLURM_CPUS_PER_TASK:-8} +devices 0 +setcpuaffinity"

echo "Job started: $(date)"
echo "Node: $(hostname)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null

module load StdEnv/2023 gcc/12.3 cuda/12.2 2>/dev/null || \
module load StdEnv/2020 cuda/11.0 2>/dev/null || true

echo ""
echo "=== Minimization ==="
$NAMD3 $NAMD_OPTS "$SYSDIR/min.conf" 2>&1 | tee "$SYSDIR/min.log"
grep -q "FATAL ERROR" "$SYSDIR/min.log" && { echo "FATAL in min"; exit 1; }

echo ""
echo "=== Heating (0->298K, 500 ps) ==="
$NAMD3 $NAMD_OPTS "$SYSDIR/heat.conf" 2>&1 | tee "$SYSDIR/heat.log"
grep -q "FATAL ERROR" "$SYSDIR/heat.log" && { echo "FATAL in heat"; exit 1; }

echo ""
echo "=== Equilibration (NPT 298K 1atm, 2 ns) ==="
$NAMD3 $NAMD_OPTS "$SYSDIR/equil.conf" 2>&1 | tee "$SYSDIR/equil.log"
grep -q "FATAL ERROR" "$SYSDIR/equil.log" && { echo "FATAL in equil"; exit 1; }

echo ""
echo "=== Production (NPT 298K 1atm, 50 ns) ==="
$NAMD3 $NAMD_OPTS "$SYSDIR/prod.conf" 2>&1 | tee "$SYSDIR/prod.log"

echo ""
echo "=== DONE: $(date) ==="
echo "Production performance:"
grep "^PERFORMANCE:" "$SYSDIR/prod.log" | tail -3
