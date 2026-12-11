#!/bin/bash
#SBATCH --job-name=gaff2_cluster
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/gaff2_cluster_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/gaff2_cluster_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --account=def-hpcg1830
#SBATCH --time=02:00:00

PYTHON=/global/software/python/anaconda3-2024.06-1/bin/python3
SCRIPT=/global/home/hpc4763/RFdiffusion2/namd_md/scripts/05_cluster_protein_conformations.py

echo "Job started: $(date)"
echo "Node: $(hostname)"

$PYTHON "$SCRIPT"

echo "Job finished: $(date)"
