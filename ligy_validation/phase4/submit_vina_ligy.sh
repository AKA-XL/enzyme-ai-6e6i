#!/bin/bash
#SBATCH --job-name=vina_ligy
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/ligy_validation/phase4/logs/vina_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/ligy_validation/phase4/logs/vina_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00

echo "Job started: $(date)"
echo "Node: $(hostname)"

# conda activate: puts vina/obabel into PATH
source /global/home/hpc4763/miniconda3/etc/profile.d/conda.sh
conda activate /global/home/hpc4763/miniconda3/envs/chai1_env

echo "vina:   $(vina --version 2>&1 | head -1)"
echo "obabel: $(obabel --version 2>&1 | head -1)"

# Use CC system Python (GLIBC-compatible) instead of conda Python
module load StdEnv/2023
module load python/3.10
echo "Python: $(which python3)"

# run_rmsd_vina.py only needs numpy; install GLIBC-compatible numpy<2.0 to temp dir
export NUMPY_OVERRIDE=/tmp/numpy_fix_vina_${SLURM_JOB_ID}
mkdir -p "$NUMPY_OVERRIDE"
echo "Installing numpy 1.26.4 override to $NUMPY_OVERRIDE ..."
python3 -m pip install --quiet --target="$NUMPY_OVERRIDE" "numpy>=1.24,<2.0" 2>&1 | tail -3
export PYTHONPATH="${NUMPY_OVERRIDE}:${PYTHONPATH}"
python3 -c "import numpy; print('numpy override active:', numpy.__version__, numpy.__file__)"

cd /global/home/hpc4763/RFdiffusion2/ligy_validation/phase4

echo "--- Running RMSD + Vina for LigY variants ---"
python3 run_rmsd_vina.py

echo "Job finished: $(date)"
