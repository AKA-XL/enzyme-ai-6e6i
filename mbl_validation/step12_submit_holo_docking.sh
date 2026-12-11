#!/bin/bash
#SBATCH --job-name=mbl_holo_dock
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/mbl_validation/logs/holo_dock_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/mbl_validation/logs/holo_dock_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --account=def-hpcg1830
#SBATCH --time=01:30:00

echo "Job started: $(date)"
echo "Running on: $(hostname)"

module load StdEnv/2023
module load python/3.10
export PYTHONPATH=/global/home/hpc4763/miniconda3/envs/chai1_env/lib/python3.10/site-packages:$PYTHONPATH

NUMPY_OVERRIDE=/tmp/numpy_fix_holo_${SLURM_JOB_ID}
mkdir -p "$NUMPY_OVERRIDE"
python3 -m pip install --quiet --target="$NUMPY_OVERRIDE" "numpy==1.26.4" 2>&1 | tail -3
export PYTHONPATH="${NUMPY_OVERRIDE}:${PYTHONPATH}"

python3 -c "import numpy; print('numpy:', numpy.__version__)"
echo "Vina:   $(/global/home/hpc4763/bin/vina_1.2.7 --version 2>&1 | head -1)"
echo "Autogrid: $(/global/home/hpc4763/bin/autogrid_install/bin/autogrid4 2>&1 | head -1)"

cd /global/home/hpc4763/RFdiffusion2/mbl_validation
echo ""
echo "--- Step 12: Holo Vina + AD4Zn docking (6 original variants) ---"
python3 step12_holo_vina_ad4zn.py

echo ""
echo "Job finished: $(date)"
