#!/bin/bash
#SBATCH --job-name=mbl_chai1_new
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/mbl_validation/logs/chai1_new_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/mbl_validation/logs/chai1_new_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --account=def-hpcg1830_gpu
#SBATCH --gres=gpu:1
#SBATCH --time=02:00:00

echo "Job started: $(date)"
echo "Running on: $(hostname)"
nvidia-smi

module load StdEnv/2023
module load python/3.10
export PYTHONPATH=/global/home/hpc4763/miniconda3/envs/chai1_env/lib/python3.10/site-packages:$PYTHONPATH
export LD_LIBRARY_PATH=/global/home/hpc4763/RFdiffusion2/lib_stubs:$LD_LIBRARY_PATH
export CHAI_DOWNLOADS_DIR=/global/home/hpc4763/RFdiffusion2/chai_weights

# numpy 1.26.4 override — same fix as all previous Chai-1 jobs
NUMPY_OVERRIDE=/tmp/numpy_fix_new_${SLURM_JOB_ID}
mkdir -p "$NUMPY_OVERRIDE"
python3 -m pip install --quiet --target="$NUMPY_OVERRIDE" "numpy==1.26.4" 2>&1 | tail -3
export PYTHONPATH="${NUMPY_OVERRIDE}:${PYTHONPATH}"

python3 -c "import numpy; print('numpy:', numpy.__version__)"
python3 -c "import torch; print('torch', torch.__version__, '| CUDA:', torch.cuda.is_available())"

cd /global/home/hpc4763/RFdiffusion2/mbl_validation
echo ""
echo "--- Step 10: Chai-1 holo predictions for 5 new B1 variants ---"
python3 step10_run_chai1_new.py

echo ""
echo "Job finished: $(date)"
