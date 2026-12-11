#!/bin/bash
#SBATCH --job-name=diag
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/logs/diag_%j.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --gres=gpu:a100:1
#SBATCH --time=00:05:00

module load StdEnv/2023
source /global/home/hpc4763/miniconda3/etc/profile.d/conda.sh
conda activate chai1_env
export PYTHONNOUSERSITE=1

echo "=== OS ===" && cat /etc/os-release | grep -E "^(NAME|VERSION)="
echo "=== glibc ===" && /lib64/libc.so.6 --version 2>&1 | head -1
echo "=== libm ===" && /lib64/libm.so.6 --version 2>&1 | head -1
echo "=== CVMFS ze_loader ===" && ls /cvmfs/soft.computecanada.ca/gentoo/2023/x86-64-v3/usr/lib64/libze_loader.so.1 2>/dev/null || echo "NOT FOUND"
echo "=== ldconfig ze ===" && ldconfig -p 2>/dev/null | grep ze_loader || echo "not in ldconfig"
echo "=== LD_LIBRARY_PATH ===" && echo $LD_LIBRARY_PATH
echo "=== ldd libtorch_global_deps ===" && ldd /global/home/hpc4763/miniconda3/envs/chai1_env/lib/python3.10/site-packages/torch/lib/libtorch_global_deps.so 2>&1 | grep "ze_loader\|mpi\|cuda\|not found"
echo "=== python torch test ===" && python -c "import torch; print('torch OK:', torch.__version__)" 2>&1
