#!/bin/bash
#SBATCH --job-name=namd_test2
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/test2_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/test2_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --account=def-hpcg1830
#SBATCH --time=06:00:00
# NAMD-only: system already built (ionized.psf/pdb exist). Runs min->heat->equil->5ns prod.

TEST_DESIGN="6E6I_T100_d0_s0"
NAMD_MD=/global/home/hpc4763/RFdiffusion2/namd_md
SYSDIR=$NAMD_MD/systems/$TEST_DESIGN

echo "Job started: $(date)"
echo "Node: $(hostname)"

module purge
module load StdEnv/2023 gcc/12.3 namd-multicore/3.0.2
NAMD_BIN=/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/namd-multicore/3.0.2/namd3
NAMD_OPTS="+p ${SLURM_CPUS_PER_TASK:-8}"
echo "NAMD: $NAMD_BIN $NAMD_OPTS"

echo ""
echo "=== Minimization ==="
$NAMD_BIN $NAMD_OPTS "$SYSDIR/min.conf" 2>&1 | tee "$SYSDIR/min.log"
grep "FATAL\|ERROR" "$SYSDIR/min.log" | head -5
grep "ENERGY:" "$SYSDIR/min.log" | tail -3

echo ""
echo "=== Heating ==="
$NAMD_BIN $NAMD_OPTS "$SYSDIR/heat.conf" 2>&1 | tee "$SYSDIR/heat.log"
grep "FATAL\|ERROR" "$SYSDIR/heat.log" | head -5

echo ""
echo "=== Equilibration ==="
$NAMD_BIN $NAMD_OPTS "$SYSDIR/equil.conf" 2>&1 | tee "$SYSDIR/equil.log"
grep "FATAL\|ERROR" "$SYSDIR/equil.log" | head -5

echo ""
echo "=== Production (5 ns test) ==="
$NAMD_BIN $NAMD_OPTS "$SYSDIR/prod.conf" 2>&1 | tee "$SYSDIR/prod.log"
grep "FATAL\|ERROR" "$SYSDIR/prod.log" | head -5
grep "ENERGY:" "$SYSDIR/prod.log" | tail -5

echo ""
echo "=== DONE: $(date) ==="
