#!/bin/bash
#SBATCH --job-name=s3h10_nac
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/s3h10_nac_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/s3h10_nac_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --account=def-hpcg1830
#SBATCH --time=01:00:00

# Final NAC analysis for T100_d0_s3 His10/141/188 variant.
# Submitted with --dependency=afterok:<rep2>:<rep3> so it only runs once both
# replicates finish their full 50 ns successfully. rep1 (12508143) already done.
# No GPU needed: this is MDAnalysis trajectory post-processing.

set -euo pipefail
ANALYSIS=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3_keto_h10/analysis
PYTHON=/global/software/python/anaconda3-2024.06-1/bin/python3

echo "NAC analysis started: $(date)"
for r in 1 2 3; do
    echo "rep$r final TIMING: $(grep 'TIMING:' $ANALYSIS/../rep$r/prod.log | tail -1)"
done

echo "--- NAC analysis (all 3 reps, full 50 ns) ---"
cd "$ANALYSIS"
$PYTHON nac_analysis_s3_h10.py
echo "NAC analysis finished: $(date)"
