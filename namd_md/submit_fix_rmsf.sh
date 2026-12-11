#!/bin/bash
# Resubmit RMSF-fix jobs for all 32 designs.
NAMD_MD="/global/home/hpc4763/RFdiffusion2/namd_md"
PYTHON="/global/software/python/anaconda3-2024.06-1/bin/python3"
SCRIPT="$NAMD_MD/fix_rmsf.py"
LOGDIR="$NAMD_MD/analysis_logs"
mkdir -p "$LOGDIR"

DESIGNS=(
    cp_d0_s0  cp_d0_s1  cp_d0_s2  cp_d0_s3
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
        echo "SKIP: $SYSDIR not found"; continue
    fi
    sbatch <<EOF
#!/bin/bash
#SBATCH --job-name=rmsf_${DESIGN}
#SBATCH --output=${LOGDIR}/rmsf_${DESIGN}_%j.out
#SBATCH --error=${LOGDIR}/rmsf_${DESIGN}_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:30:00

$PYTHON $SCRIPT $DESIGN
EOF
    echo "Submitted: $DESIGN"
done
echo "Done submitting ${#DESIGNS[@]} RMSF-fix jobs."
