#!/bin/bash
#SBATCH --job-name=vina_chai1
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/logs/vina_chai1_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/logs/vina_chai1_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00

# Vina is CPU-only — no GPU requested.
# 32 designs x ~2 min each at exhaustiveness=16 → ~64 min total.
# 8 CPUs: Vina uses all detected CPUs automatically.

echo "Job started: $(date)"
echo "Running on node: $(hostname)"

# Activate chai1_env which has vina and obabel installed
source /global/home/hpc4763/miniconda3/etc/profile.d/conda.sh
conda activate /global/home/hpc4763/miniconda3/envs/chai1_env

echo "vina:   $(which vina) — $(vina --version 2>&1 | head -1)"
echo "obabel: $(which obabel) — $(obabel --version 2>&1 | head -1)"
echo "python: $(which python3)"

WORKDIR=/global/home/hpc4763/RFdiffusion2
cd "$WORKDIR"

RUN_KEY="${1:-all}"    # override: sbatch submit_vina_chai1.sh t100
echo "Docking run key: $RUN_KEY"

python3 pipeline_outputs/run_vina_chai1.py "$RUN_KEY"

echo "Job finished: $(date)"
