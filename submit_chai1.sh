#!/bin/bash
#SBATCH --job-name=chai1_6E6I
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/logs/chai1_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/logs/chai1_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --gres=gpu:a100:1
#SBATCH --time=04:00:00

echo "Job started: $(date)"
echo "Running on node: $(hostname)"

nvidia-smi

# Load CC standard environment — provides OpenMPI 4.1.5 and sysroot glibc 2.37 via RPATH
module load StdEnv/2023

# Use CC Python 3.10 (linked against sysroot glibc 2.37, satisfies libmpi's GLIBC_2.33 requirement).
# Miniconda Python uses system glibc 2.28 which is too old for the CC torch wheel.
module load python/3.10

# Point CC Python at the chai1_env site-packages (all built as +computecanada wheels)
# chai1_env site-packages first (torch, numpy, chai_lab); ~/.local fills the rest (einops etc.)
export PYTHONPATH=/global/home/hpc4763/miniconda3/envs/chai1_env/lib/python3.10/site-packages:$PYTHONPATH

# Missing CC sysroot libs (ze_loader, libevent) not registered in system ldconfig
export LD_LIBRARY_PATH=/global/home/hpc4763/RFdiffusion2/lib_stubs:$LD_LIBRARY_PATH

# Pre-downloaded weights: no internet needed on compute node
export CHAI_DOWNLOADS_DIR=/global/home/hpc4763/RFdiffusion2/chai_weights

WORKDIR=/global/home/hpc4763/RFdiffusion2
cd "$WORKDIR"

echo "Python: $(which python3)"
python3 -c "import torch; print('torch', torch.__version__, '| CUDA:', torch.cuda.is_available())"

RUN_KEY="${1:-t100}"   # override with: sbatch submit_chai1.sh crossprotomer
echo "Running Chai-1 holo prediction for run key: $RUN_KEY"
python3 pipeline_outputs/run_chai1_batch.py "$RUN_KEY"

echo "Job finished: $(date)"
