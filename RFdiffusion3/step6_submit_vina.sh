#!/bin/bash
#SBATCH --job-name=vina_rfd3
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/RFdiffusion3/logs/vina_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/RFdiffusion3/logs/vina_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00

echo "Job started: $(date)"
echo "Running on node: $(hostname)"

# Module pattern (same as LigandMPNN/Chai-1): CC Python + chai1_env site-packages.
# conda-activate pip --target produces "source directory" numpy; module approach does not.
module load StdEnv/2023
module load python/3.10
export PYTHONPATH=/global/home/hpc4763/miniconda3/envs/chai1_env/lib/python3.10/site-packages:$PYTHONPATH
export LD_LIBRARY_PATH=/global/home/hpc4763/RFdiffusion2/lib_stubs:$LD_LIBRARY_PATH
# Add chai1_env/bin to PATH so vina and obabel are findable
export PATH="$PATH:/global/home/hpc4763/miniconda3/envs/chai1_env/bin"

# numpy 1.26.4 override (chai1_env has 2.2.2 which needs GLIBC 2.29)
NUMPY_OVERRIDE=/tmp/numpy_fix_vina_${SLURM_JOB_ID}
mkdir -p "$NUMPY_OVERRIDE"
python3 -m pip install --quiet --target="$NUMPY_OVERRIDE" "numpy==1.26.4" 2>&1 | tail -2
export PYTHONPATH="${NUMPY_OVERRIDE}:${PYTHONPATH}"
python3 -c "import numpy; print('numpy:', numpy.__version__)"

echo "vina:   $(which vina 2>/dev/null || echo NOT FOUND)"
echo "obabel: $(which obabel 2>/dev/null || echo NOT FOUND)"

python3 /global/home/hpc4763/RFdiffusion2/RFdiffusion3/step6_run_vina.py

echo "Job finished: $(date)"
