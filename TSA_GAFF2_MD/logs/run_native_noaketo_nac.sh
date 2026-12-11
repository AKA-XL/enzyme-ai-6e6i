#!/bin/bash
#SBATCH --job-name=noak_nac
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/noak_nac_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/noak_nac_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --account=def-hpcg1830
#SBATCH --time=01:00:00

# Final analysis for the native no-aketo control. Runs only after all three
# replicates finish cleanly (--dependency=afterok). CPU-only post-processing.
set -euo pipefail
AN=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/6E6I_native_noaketo/analysis
PYTHON=/global/software/python/anaconda3-2024.06-1/bin/python3
cd "$AN"
echo "=== NAC fractions (control) ==="
$PYTHON nac_analysis_noaketo.py
echo
echo "=== Curl diagnostic: control vs restrained native vs cp_d1_s3 ==="
$PYTHON curl_diagnostic.py
