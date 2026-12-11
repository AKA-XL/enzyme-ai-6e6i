#!/bin/bash
#SBATCH --job-name=rmsd_rmsf_cp
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/analysis_cp_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/analysis_cp_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --account=def-hpcg1830
#SBATCH --time=02:00:00

DESIGN="6E6I_cp_d0_s3"
NAMD_MD=/global/home/hpc4763/RFdiffusion2/namd_md
SYSDIR=$NAMD_MD/systems/$DESIGN
OUTDIR=$SYSDIR/analysis

mkdir -p "$OUTDIR"

echo "Job started: $(date)"
echo "Node: $(hostname)"
echo "Design: $DESIGN"

PYTHON=/global/software/python/anaconda3-2024.06-1/bin/python3
echo "Python: $($PYTHON --version)"
echo ""

$PYTHON $NAMD_MD/analyze_rmsd_rmsf.py \
    $SYSDIR/ionized.psf \
    $SYSDIR/prod.dcd \
    $OUTDIR \
    50

echo ""
echo "Job finished: $(date)"
echo "Output files:"
ls -lh "$OUTDIR/"
