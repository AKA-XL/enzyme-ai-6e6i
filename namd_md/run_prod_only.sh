#!/bin/bash
#SBATCH --job-name=namd_prod
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/prod_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/prod_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --account=def-hpcg1830
#SBATCH --time=9-00:00:00
# 50 ns at ~6 ns/day on 8 CPUs = ~8.5 days. 9-day limit fits cpubase_14days.

DESIGN_NAME=$1
NAMD_MD=/global/home/hpc4763/RFdiffusion2/namd_md
SYSDIR=$NAMD_MD/systems/$DESIGN_NAME
CONF_DIR=$NAMD_MD/namd_configs

echo "Job started: $(date)"
echo "Design: $DESIGN_NAME  [prod-only, using existing equil.coor]"
echo "Node: $(hostname)"

module purge
module load StdEnv/2023 gcc/12.3 namd-multicore/3.0.2
NAMD_BIN=/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/namd-multicore/3.0.2/namd3
NAMD_OPTS="+p ${SLURM_CPUS_PER_TASK:-8}"

for f in "$SYSDIR/equil.coor" "$SYSDIR/equil.vel" "$SYSDIR/equil.xsc"; do
    if [[ ! -f "$f" ]]; then
        echo "ERROR: $f missing — equil not complete"
        exit 1
    fi
done

# Generate fresh prod.conf from template (50 ns = 25,000,000 steps)
sed "s|SYSTEM_DIR_PLACEHOLDER|$SYSDIR|g; s|DESIGN_NAME_PLACEHOLDER|$DESIGN_NAME|g" \
    "$CONF_DIR/prod.conf" > "$SYSDIR/prod.conf"

echo ""
echo "=== Production (NPT 298K 1atm, 50 ns) ==="
$NAMD_BIN $NAMD_OPTS "$SYSDIR/prod.conf" 2>&1 | tee "$SYSDIR/prod.log"

echo ""
echo "Job finished: $(date)"
grep "^PERFORMANCE:" "$SYSDIR/prod.log" | tail -1
