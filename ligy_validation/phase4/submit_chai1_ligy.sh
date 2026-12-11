#!/bin/bash
#SBATCH --job-name=chai1_ligy
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/ligy_validation/phase4/logs/chai1_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/ligy_validation/phase4/logs/chai1_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --gres=gpu:a100:1
#SBATCH --time=02:00:00

echo "Job started: $(date)"
echo "Node: $(hostname)"
nvidia-smi | head -10

module load StdEnv/2023
module load python/3.10

export PYTHONPATH=/global/home/hpc4763/miniconda3/envs/chai1_env/lib/python3.10/site-packages:$PYTHONPATH
export LD_LIBRARY_PATH=/global/home/hpc4763/RFdiffusion2/lib_stubs:$LD_LIBRARY_PATH
export CHAI_DOWNLOADS_DIR=/global/home/hpc4763/RFdiffusion2/chai_weights

cd /global/home/hpc4763/RFdiffusion2/ligy_validation/phase4

echo "Python: $(which python3)"
python3 -c "import torch; print('torch', torch.__version__, '| CUDA:', torch.cuda.is_available())"

# chai1_env has numpy 2.2.x which breaks numba 0.61.0 (requires numpy ≤ 2.1).
# Fix: install numpy 1.26.4 to a temp dir and prepend it so it wins over 2.2.x.
export NUMPY_OVERRIDE=/tmp/numpy_fix_${SLURM_JOB_ID}
mkdir -p "$NUMPY_OVERRIDE"
echo "Installing numpy 1.26.4 override to $NUMPY_OVERRIDE ..."
python3 -m pip install --quiet --target="$NUMPY_OVERRIDE" "numpy>=1.24,<2.0" 2>&1 | tail -3
export PYTHONPATH="${NUMPY_OVERRIDE}:${PYTHONPATH}"
python3 -c "import numpy; print('numpy override active:', numpy.__version__, numpy.__file__)"

echo "--- Running Chai-1 for LigY WT + S222A + H223Q + R234K ---"
python3 run_chai1_ligy.py

echo "Job finished: $(date)"
