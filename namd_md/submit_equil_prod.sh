#!/bin/bash
#SBATCH --job-name=namd_equil_prod
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/equil_prod_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/equil_prod_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --account=def-hpcg1830
#SBATCH --time=2-00:00:00
# Continues test design from heat.coor -> equil (2 ns) -> prod (5 ns test).
# Submit after heating job completes:
#   sbatch --dependency=afterok:<heat_jobid> submit_equil_prod.sh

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

# Check heat restart files exist
for f in "$SYSDIR/heat.coor" "$SYSDIR/heat.vel" "$SYSDIR/heat.xsc"; do
    if [[ ! -f "$f" ]]; then
        echo "ERROR: Required restart file missing: $f"
        exit 1
    fi
done

echo ""
echo "=== Equilibration (NPT 298K 1atm, 2 ns) ==="
$NAMD_BIN $NAMD_OPTS "$SYSDIR/equil.conf" 2>&1 | tee "$SYSDIR/equil.log"
if grep -q "FATAL ERROR" "$SYSDIR/equil.log"; then
    echo "FATAL ERROR in equil — aborting"
    exit 1
fi

echo ""
echo "=== Production (NPT 298K 1atm, 5 ns TEST) ==="
$NAMD_BIN $NAMD_OPTS "$SYSDIR/prod.conf" 2>&1 | tee "$SYSDIR/prod.log"
if grep -q "FATAL ERROR" "$SYSDIR/prod.log"; then
    echo "FATAL ERROR in prod — aborting"
    exit 1
fi

echo ""
echo "=== TEST COMPLETE: $(date) ==="
echo "Equil performance:"
grep "^PERFORMANCE:" "$SYSDIR/equil.log" | tail -1
echo "Prod performance:"
grep "^PERFORMANCE:" "$SYSDIR/prod.log" | tail -1
echo ""
echo "Prod last energy:"
grep "^ENERGY:" "$SYSDIR/prod.log" | tail -1
echo ""
echo "If stable, run: bash 04_submit_md_array.sh"
