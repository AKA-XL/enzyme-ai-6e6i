#!/bin/bash
#SBATCH --job-name=nac_analysis
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/nac_analysis_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/nac_analysis_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --account=def-hpcg1830
#SBATCH --time=02:00:00

set -euo pipefail
PYTHON=/global/software/python/anaconda3-2024.06-1/bin/python3
$PYTHON /global/home/hpc4763/RFdiffusion2/namd_md/scripts/10_nac_analysis.py
