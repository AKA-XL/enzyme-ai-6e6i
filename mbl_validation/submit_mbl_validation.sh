#!/bin/bash
#SBATCH --job-name=mbl_validation
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/mbl_validation/logs/mbl_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/mbl_validation/logs/mbl_%j.err

set -e

MBL_DIR="/global/home/hpc4763/RFdiffusion2/mbl_validation"
cd "$MBL_DIR"

module load StdEnv/2023 python/3.10
export PYTHONPATH=/global/home/hpc4763/miniconda3/envs/chai1_env/lib/python3.10/site-packages:$PYTHONPATH
export LD_LIBRARY_PATH=/global/home/hpc4763/RFdiffusion2/lib_stubs:$LD_LIBRARY_PATH
export PATH="$PATH:/global/home/hpc4763/miniconda3/envs/chai1_env/bin"

echo "====== MBL Docking Validation Pipeline ======"
echo "Start: $(date)"
echo "Host:  $(hostname)"
echo ""

echo "--- Step 1: Fetch PDB structures (skips existing) ---"
python3 step1_fetch_pdbs.py

echo ""
echo "--- Step 2: Prepare receptors (skips already-prepared) ---"
python3 step2_prepare_receptors.py --skip-existing

echo ""
echo "--- Step 3: Prepare nitrocefin ---"
python3 step3_prepare_nitrocefin.py

echo ""
echo "--- Step 4: Run docking (Vina + AD4Zn, all variants) ---"
python3 step4_run_docking.py --mode both

echo ""
echo "--- Step 5: Spearman correlation ---"
pip install --user scipy matplotlib --quiet
python3 step5_spearman.py --min-confidence LOW

echo ""
echo "====== Done: $(date) ======"
echo "Results: $MBL_DIR/results/spearman_report.md"
