#!/bin/bash
#SBATCH --job-name=chai1_rfd3
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/RFdiffusion3/logs/chai1_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/RFdiffusion3/logs/chai1_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --account=def-hpcg1830_gpu
#SBATCH --gres=gpu:1
#SBATCH --time=06:00:00

echo "Job started: $(date)"
echo "Running on node: $(hostname)"

nvidia-smi

# Module + PYTHONPATH approach (same as RFD2 Chai-1 that ran on frnt154/A100).
# lib_stubs provides CUDA library stubs for GPU detection on CC compute nodes.
module load StdEnv/2023
module load python/3.10
export PYTHONPATH=/global/home/hpc4763/miniconda3/envs/chai1_env/lib/python3.10/site-packages:$PYTHONPATH
export LD_LIBRARY_PATH=/global/home/hpc4763/RFdiffusion2/lib_stubs:$LD_LIBRARY_PATH
export CHAI_DOWNLOADS_DIR=/global/home/hpc4763/RFdiffusion2/chai_weights

# numpy override: chai1_env ships 2.2.2 which breaks numba (needs <=2.1),
# chai-lab (needs ~=1.21 i.e. <2.0), and torch (needs <2.0,>=1.26).
# numpy 1.26.4+computecanada satisfies all three. pip --target approach confirmed
# working on CC compute nodes (job 12055722 used same method for LigandMPNN).
NUMPY_OVERRIDE=/tmp/numpy_fix_chai1_${SLURM_JOB_ID}
mkdir -p "$NUMPY_OVERRIDE"
python3 -m pip install --quiet --target="$NUMPY_OVERRIDE" "numpy==1.26.4" 2>&1 | tail -3
export PYTHONPATH="${NUMPY_OVERRIDE}:${PYTHONPATH}"

python3 -c "import numpy; print('numpy:', numpy.__version__, numpy.__file__)"
python3 -c "import numba; print('numba OK:', numba.__version__)"
python3 -c "import torch; print('torch', torch.__version__, '| CUDA:', torch.cuda.is_available())"

WORKDIR=/global/home/hpc4763/RFdiffusion2
cd "$WORKDIR"

echo "Running Chai-1 holo prediction for RFD3 designs..."
python3 RFdiffusion3/step4_run_chai1_batch.py

echo "Job finished: $(date)"
