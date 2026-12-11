#!/bin/bash
#SBATCH --job-name=rep_frame_tsa
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/TSA_MD/logs/rep_frame_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/TSA_MD/logs/rep_frame_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --account=def-hpcg1830
#SBATCH --time=01:00:00

SCRIPT=/global/home/hpc4763/RFdiffusion2/TSA_MD/scripts/extract_rep_frame.py
PYTHON=/global/software/python/anaconda3-2024.06-1/bin/python3

echo "Job started: $(date)"
echo "Node: $(hostname)"
echo "Python: $($PYTHON --version)"
echo ""

$PYTHON "$SCRIPT"

echo ""
echo "Job finished: $(date)"
echo "Output files:"
ls -lh /global/home/hpc4763/RFdiffusion2/TSA_MD/systems/T100_d0_s3/rep_frame*
