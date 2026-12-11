#!/bin/bash
# Submit one analysis SLURM job per design (all 31 except cp_d0_s3).
# Each job runs analyze_design.py for a single design on a CPU node.
# Runtime estimate: ~15-25 min per design (DSSP is the slow step).

NAMD_MD="/global/home/hpc4763/RFdiffusion2/namd_md"
PYTHON="/global/software/python/anaconda3-2024.06-1/bin/python3"
SCRIPT="$NAMD_MD/analyze_design.py"
LOGDIR="$NAMD_MD/analysis_logs"
mkdir -p "$LOGDIR"

DESIGNS=(
    cp_d0_s0  cp_d0_s1  cp_d0_s2
    cp_d0_s4  cp_d0_s5  cp_d0_s6  cp_d0_s7
    cp_d1_s0  cp_d1_s1  cp_d1_s2  cp_d1_s3
    cp_d1_s4  cp_d1_s5  cp_d1_s6  cp_d1_s7
    T100_d0_s0  T100_d0_s1  T100_d0_s2  T100_d0_s3
    T100_d0_s4  T100_d0_s5  T100_d0_s6  T100_d0_s7
    T100_d1_s0  T100_d1_s1  T100_d1_s2  T100_d1_s3
    T100_d1_s4  T100_d1_s5  T100_d1_s6  T100_d1_s7
)

for DESIGN in "${DESIGNS[@]}"; do
    SYSDIR="$NAMD_MD/systems/6E6I_$DESIGN"
    if [ ! -d "$SYSDIR" ]; then
        echo "SKIP: $SYSDIR not found"
        continue
    fi

    sbatch <<EOF
#!/bin/bash
#SBATCH --job-name=ana_${DESIGN}
#SBATCH --output=${LOGDIR}/ana_${DESIGN}_%j.out
#SBATCH --error=${LOGDIR}/ana_${DESIGN}_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:30:00

$PYTHON $SCRIPT $DESIGN
EOF
    echo "Submitted: $DESIGN"
done
echo "Done submitting ${#DESIGNS[@]} analysis jobs."
