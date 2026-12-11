#!/bin/bash
# run_tsa_pipeline.sh — Full TSA MD pipeline for one design.
#
# Steps:
#   1. Generate chain_B_tsa.pdb + tsa_cgenff.mol2  (Python)
#   2. [MANUAL] Submit tsa_cgenff.mol2 to paramchem.org → save as toppar/tsa_hvs/tsa.str
#   3. Build TSA system: ionized.psf/pdb  (VMD/psfgen)
#   4. Generate tsa_colvars.conf  (Python)
#   5. Submit NAMD MD job  (SLURM)
#   6. [POST-MD] Run analysis  (MDAnalysis)
#
# Usage: bash run_tsa_pipeline.sh <design_name> [--skip-gen] [--skip-build] [--no-submit]
#   e.g.: bash run_tsa_pipeline.sh T100_d0_s3

DESIGN=${1:?Usage: bash run_tsa_pipeline.sh <design_name>}
SKIP_GEN=0; SKIP_BUILD=0; NO_SUBMIT=0
for arg in "$@"; do
    [[ "$arg" == "--skip-gen"   ]] && SKIP_GEN=1
    [[ "$arg" == "--skip-build" ]] && SKIP_BUILD=1
    [[ "$arg" == "--no-submit"  ]] && NO_SUBMIT=1
done

NAMD_MD="/global/home/hpc4763/RFdiffusion2/namd_md"
SYSDIR="${NAMD_MD}/systems/6E6I_${DESIGN}"
TSASYS="${NAMD_MD}/systems/6E6I_${DESIGN}_tsa"

echo "==========================================="
echo "  TSA MD Pipeline: ${DESIGN}"
echo "==========================================="

# ── Step 1: Generate chain_B_tsa.pdb + tsa_cgenff.mol2 ──────────────────────
if [[ $SKIP_GEN -eq 0 ]]; then
    echo ""
    echo "[Step 1] Generating TSA structure from HVS..."
    conda run -n base python3 \
        "${NAMD_MD}/toppar/tsa_hvs/build_tsa_from_hvs.py" \
        "${SYSDIR}/chain_B.pdb" \
        "${SYSDIR}"
    echo ""
    echo "  chain_B_tsa.pdb generated: ${SYSDIR}/chain_B_tsa.pdb"
    echo "  tsa_cgenff.mol2 generated: ${NAMD_MD}/toppar/tsa_hvs/tsa_cgenff.mol2"
else
    echo "[Step 1] SKIPPED (--skip-gen)"
fi

# ── Step 2: CGenFF submission gate ────────────────────────────────────────────
echo ""
if [[ ! -f "${NAMD_MD}/toppar/tsa_hvs/tsa.str" ]]; then
    echo "========================================================"
    echo "  ACTION REQUIRED (Step 2):"
    echo "  Submit tsa_cgenff.mol2 to paramchem.org"
    echo ""
    echo "  1. Go to: https://cgenff.paramchem.org"
    echo "  2. Upload: ${NAMD_MD}/toppar/tsa_hvs/tsa_cgenff.mol2"
    echo "  3. Save the output stream file as:"
    echo "       ${NAMD_MD}/toppar/tsa_hvs/tsa.str"
    echo "  4. Re-run: bash run_tsa_pipeline.sh ${DESIGN} --skip-gen"
    echo "========================================================"
    exit 0
else
    echo "[Step 2] tsa.str found: ${NAMD_MD}/toppar/tsa_hvs/tsa.str  ✓"
fi

# ── Step 3: Build TSA system ──────────────────────────────────────────────────
if [[ $SKIP_BUILD -eq 0 ]]; then
    echo ""
    echo "[Step 3] Building TSA system with VMD/psfgen..."
    module load vmd 2>/dev/null || true
    vmd -dispdev text -e "${NAMD_MD}/build_tsa_system.tcl" -args "${DESIGN}"
    if [[ ! -f "${TSASYS}/ionized.psf" ]]; then
        echo "ERROR: ${TSASYS}/ionized.psf not created. Check VMD output above."
        exit 1
    fi
    echo "  ionized.psf/pdb created  ✓"
else
    echo "[Step 3] SKIPPED (--skip-build)"
fi

# ── Step 4: Generate tsa_colvars.conf ─────────────────────────────────────────
echo ""
echo "[Step 4] Generating tsa_colvars.conf..."
conda run -n base python3 "${NAMD_MD}/write_tsa_colvars.py" "${DESIGN}"
echo ""
echo "  IMPORTANT: Check the atom numbers printed above."
echo "  Verify Zn–O05 and Zn–O07 are the bidentate arms in ionized.pdb."

# ── Step 5: Submit MD ─────────────────────────────────────────────────────────
echo ""
if [[ $NO_SUBMIT -eq 0 ]]; then
    echo "[Step 5] Submitting TSA MD job..."
    bash "${NAMD_MD}/submit_tsa_md.sh" "${DESIGN}"
else
    echo "[Step 5] SKIPPED (--no-submit)"
    echo "  To submit manually: bash submit_tsa_md.sh ${DESIGN}"
fi

echo ""
echo "  After MD completes:"
echo "  conda run -n base python3 ${NAMD_MD}/analyze_tsa.py ${DESIGN}"
