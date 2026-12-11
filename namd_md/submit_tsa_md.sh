#!/bin/bash
# submit_tsa_md.sh — Submit TSA MD for one design on A100 GPU.
# Reuses NAMD configs from the HVS system with TSA-specific colvars.
#
# Usage: bash submit_tsa_md.sh <design_name>
#   e.g.: bash submit_tsa_md.sh T100_d0_s3

DESIGN=${1:?Usage: bash submit_tsa_md.sh <design_name>}

NAMD_MD="/global/home/hpc4763/RFdiffusion2/namd_md"
SYSDIR="${NAMD_MD}/systems/6E6I_${DESIGN}_tsa"
HVS_SYSDIR="${NAMD_MD}/systems/6E6I_${DESIGN}"
LOGDIR="${NAMD_MD}/tsa_logs"
NAMD3="/global/home/hpc4763/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3"
mkdir -p "$LOGDIR"

# Validate
if [ ! -f "${SYSDIR}/ionized.psf" ]; then
    echo "ERROR: ${SYSDIR}/ionized.psf not found."
    exit 1
fi
if [ ! -f "${SYSDIR}/tsa_colvars.conf" ]; then
    echo "ERROR: tsa_colvars.conf not found. Run write_tsa_colvars.py first."
    exit 1
fi

# Copy and adapt NAMD configs from the existing HVS system
for stage in min heat equil prod; do
    SRC="${HVS_SYSDIR}/${stage}.conf"
    DST="${SYSDIR}/${stage}.conf"
    if [ -f "$SRC" ] && [ ! -f "$DST" ]; then
        sed \
            -e "s|6E6I_${DESIGN}/|6E6I_${DESIGN}_tsa/|g" \
            -e "s|6E6I_${DESIGN}$|6E6I_${DESIGN}_tsa|" \
            -e "s|zn_colvars.conf|tsa_colvars.conf|g" \
            -e "s|par_hvs.prm|par_tsa.prm|g" \
            "$SRC" > "$DST"
        echo "  Adapted: ${stage}.conf"
    fi
done

# Add GPUresident to prod conf if not present
if ! grep -q "GPUresident" "${SYSDIR}/prod.conf" 2>/dev/null; then
    echo "GPUresident        on" >> "${SYSDIR}/prod.conf"
    echo "  Added GPUresident to prod.conf"
fi

sbatch <<EOF
#!/bin/bash
#SBATCH --job-name=tsa_${DESIGN}
#SBATCH --output=${LOGDIR}/tsa_${DESIGN}_%j.out
#SBATCH --error=${LOGDIR}/tsa_${DESIGN}_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --gres=gpu:1
#SBATCH --account=def-hpcg1830

module purge
module load cuda/12.2 2>/dev/null || module load cuda/11.0

NAMD3=${NAMD3}
SYSDIR=${SYSDIR}

echo "Job started: \$(date)"
echo "Node: \$(hostname)"
echo "GPU: \$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null)"

echo "=== Minimization ==="
\$NAMD3 +p8 +setcpuaffinity +devices 0 \$SYSDIR/min.conf  > \$SYSDIR/min.log

echo "=== Heating ==="
\$NAMD3 +p8 +setcpuaffinity +devices 0 \$SYSDIR/heat.conf > \$SYSDIR/heat.log

echo "=== Equilibration ==="
\$NAMD3 +p8 +setcpuaffinity +devices 0 \$SYSDIR/equil.conf > \$SYSDIR/equil.log

echo "=== Production 50 ns ==="
\$NAMD3 +p8 +setcpuaffinity +devices 0 \$SYSDIR/prod.conf  > \$SYSDIR/prod.log

echo "TSA MD complete: \$(date)"
grep '^PERFORMANCE:' \$SYSDIR/prod.log | tail -1
EOF

echo "Submitted TSA MD job for: $DESIGN"
