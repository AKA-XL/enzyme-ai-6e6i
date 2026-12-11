#!/bin/bash
#SBATCH --job-name=namd_prep01
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/prep01_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/prep01_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --account=def-hpcg1830
#SBATCH --time=00:20:00

echo "Job started: $(date)"

module load StdEnv/2023 python/3.10

NUMPY_OVERRIDE=/tmp/numpy_fix_prep01_${SLURM_JOB_ID}
mkdir -p "$NUMPY_OVERRIDE"
python3 -m pip install --quiet --target="$NUMPY_OVERRIDE" "numpy==1.26.4" 2>&1 | tail -2
export PYTHONPATH="${NUMPY_OVERRIDE}:${PYTHONPATH}"
python3 -c "import numpy; print('numpy:', numpy.__version__)"

cd /global/home/hpc4763/RFdiffusion2/namd_md
python3 01_prepare_structures.py

echo "Job finished: $(date)"
