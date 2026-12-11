#!/bin/bash
#SBATCH --job-name=ad4zn_rfd3
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/RFdiffusion3/logs/ad4zn_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/RFdiffusion3/logs/ad4zn_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00

echo "Job started: $(date)"
echo "Running on node: $(hostname)"

# Module pattern — same fix as Vina
module load StdEnv/2023
module load python/3.10
export PYTHONPATH=/global/home/hpc4763/miniconda3/envs/chai1_env/lib/python3.10/site-packages:$PYTHONPATH
export LD_LIBRARY_PATH=/global/home/hpc4763/RFdiffusion2/lib_stubs:$LD_LIBRARY_PATH
export PATH="$PATH:/global/home/hpc4763/miniconda3/envs/chai1_env/bin"

NUMPY_OVERRIDE=/tmp/numpy_fix_ad4zn_${SLURM_JOB_ID}
mkdir -p "$NUMPY_OVERRIDE"
python3 -m pip install --quiet --target="$NUMPY_OVERRIDE" "numpy==1.26.4" 2>&1 | tail -2
export PYTHONPATH="${NUMPY_OVERRIDE}:${PYTHONPATH}"
python3 -c "import numpy; print('numpy:', numpy.__version__)"

python3 /global/home/hpc4763/RFdiffusion2/RFdiffusion3/step7_run_ad4zn.py --dock --exhaustiveness 32

echo "Job finished: $(date)"
