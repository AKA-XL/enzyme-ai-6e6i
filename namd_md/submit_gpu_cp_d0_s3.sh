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
NAMD_MD=/global/home/hpc4763/RFdiffusion2/namd_md
SYSDIR=$NAMD_MD/systems/$DESIGN

echo "Job started: $(date)"
echo "Node: $(hostname)"
echo "GPU: $CUDA_VISIBLE_DEVICES"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null || echo "(nvidia-smi unavailable)"

module purge
module load StdEnv/2020 intel/2020.1.217 cuda/11.0 namd-ucx-smp/2.14 2>&1 | tail -3

# Find NAMD binary
NAMD2=$(which namd2 2>/dev/null)
if [[ -z "$NAMD2" ]]; then
    NAMD2=/cvmfs/soft.computecanada.ca/easybuild/software/2020/avx2/CUDA/intel2020/cuda11.0/namd-ucx-smp/2.14/namd2
fi
echo "NAMD binary: $NAMD2"
echo ""

NAMD_OPTS="+p ${SLURM_CPUS_PER_TASK:-8} +devices 0"

# --- Try 1: plain SMP invocation (UCX may work on GPU node) ---
echo "=== Minimization (GPU, UCX-SMP) ==="
$NAMD2 $NAMD_OPTS "$SYSDIR/min.conf" 2>&1 | tee "$SYSDIR/min_gpu.log"
MIN_EXIT=${PIPESTATUS[0]}

# Check for fatal UCX error
if grep -q "runtime_init failed\|OFI.*failed\|CmiAbort\|FATAL ERROR" "$SYSDIR/min_gpu.log" 2>/dev/null; then
    echo ""
    echo "UCX-SMP failed — retrying with ++local (shared-memory Charm++ mode)..."
    $NAMD2 $NAMD_OPTS ++local "$SYSDIR/min.conf" 2>&1 | tee "$SYSDIR/min_gpu.log"
    MIN_EXIT=${PIPESTATUS[0]}
fi

if grep -q "FATAL ERROR\|runtime_init failed" "$SYSDIR/min_gpu.log" 2>/dev/null || \
   ! grep -q "^ENERGY:" "$SYSDIR/min_gpu.log" 2>/dev/null; then
    echo "ERROR: GPU NAMD minimization failed. Check logs."
    exit 1
fi

echo ""
echo "=== GPU NAMD working! Proceeding with full pipeline ==="
grep "^PERFORMANCE:" "$SYSDIR/min_gpu.log" | tail -1

echo ""
echo "=== Heating (0->298K, 500 ps) ==="
$NAMD2 $NAMD_OPTS "$SYSDIR/heat.conf" 2>&1 | tee "$SYSDIR/heat.log"

echo ""
echo "=== Equilibration (NPT 298K 1atm, 2 ns) ==="
$NAMD2 $NAMD_OPTS "$SYSDIR/equil.conf" 2>&1 | tee "$SYSDIR/equil.log"

echo ""
echo "=== Production (NPT 298K 1atm, 50 ns) ==="
$NAMD2 $NAMD_OPTS "$SYSDIR/prod.conf" 2>&1 | tee "$SYSDIR/prod.log"

echo ""
echo "=== DONE: $(date) ==="
grep "^PERFORMANCE:" "$SYSDIR/prod.log" | tail -1
