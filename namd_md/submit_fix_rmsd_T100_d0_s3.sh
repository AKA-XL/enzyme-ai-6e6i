#!/bin/bash
#SBATCH --job-name=fix_rmsd_T100
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/fix_rmsd_T100_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/fix_rmsd_T100_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --account=def-hpcg1830
#SBATCH --time=00:30:00

PYTHON=/global/software/python/anaconda3-2024.06-1/bin/python3
echo "Job started: $(date)"
echo "Node: $(hostname)"
$PYTHON /global/home/hpc4763/RFdiffusion2/namd_md/fix_rmsd_T100_d0_s3.py
echo "Job finished: $(date)"
