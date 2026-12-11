#!/bin/bash
#SBATCH --job-name=mbl_mock_filter
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/mbl_validation/logs/mock_filter_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/mbl_validation/logs/mock_filter_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --account=def-hpcg1830
#SBATCH --time=01:00:00

echo "Job started: $(date)"
echo "Running on: $(hostname)"

module load StdEnv/2023
module load python/3.10
export PYTHONPATH=/global/home/hpc4763/miniconda3/envs/chai1_env/lib/python3.10/site-packages:$PYTHONPATH

# numpy 1.26.4 override (login node GLIBC workaround, applied for consistency)
NUMPY_OVERRIDE=/tmp/numpy_fix_mock_${SLURM_JOB_ID}
mkdir -p "$NUMPY_OVERRIDE"
python3 -m pip install --quiet --target="$NUMPY_OVERRIDE" "numpy==1.26.4" 2>&1 | tail -3
export PYTHONPATH="${NUMPY_OVERRIDE}:${PYTHONPATH}"

python3 -c "import numpy; print('numpy:', numpy.__version__)"

# Verify Vina and obabel
echo "Vina:   $(/global/home/hpc4763/bin/vina_1.2.7 --version 2>&1 | head -1)"
/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/openbabel/3.1.1/bin/obabel --version 2>&1 | head -1

cd /global/home/hpc4763/RFdiffusion2/mbl_validation
echo ""
echo "--- Step 11: Mock filtering pipeline ---"
python3 step11_mock_filtering.py

echo ""
echo "Job finished: $(date)"
