#!/bin/bash
#SBATCH --job-name=repframe_T100
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/repframe_T100_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/repframe_T100_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --account=def-hpcg1830
#SBATCH --time=01:00:00

PYTHON=/global/software/python/anaconda3-2024.06-1/bin/python3
SCRIPT=/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/extract_rep_frame.py

echo "Job started: $(date)"
echo "Node: $(hostname)"

$PYTHON $SCRIPT

echo ""
echo "Job finished: $(date)"
cat /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/rep_frame_info.txt
