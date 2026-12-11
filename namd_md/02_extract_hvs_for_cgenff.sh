#!/bin/bash
# Extract HVS from 6E6I reference PDB and convert to mol2 for CGenFF parameterization.
#
# USAGE: bash 02_extract_hvs_for_cgenff.sh
#
# This is a ONE-TIME step. After running this script:
#   1. Upload toppar/hvs.mol2 to https://cgenff.paramchem.org/
#   2. Download the resulting .str file
#   3. Save it as toppar/hvs.str
#
# The resulting hvs.str is needed by step 03_build_systems.tcl

set -e
OBABEL=/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/openbabel/3.1.1/bin/obabel
REF=/global/home/hpc4763/RFdiffusion2/pipeline_outputs/6E6I_chainC_AD4Zn.pdb
OUTDIR=/global/home/hpc4763/RFdiffusion2/namd_md/toppar

mkdir -p "$OUTDIR"

# Extract HVS HETATM records from reference PDB
echo "Extracting HVS atoms from 6E6I_chainC_AD4Zn.pdb ..."
grep "^HETATM" "$REF" | grep " HVS " > "$OUTDIR/hvs_raw.pdb"
echo "  $(wc -l < "$OUTDIR/hvs_raw.pdb") HVS HETATM records extracted"

# Convert to mol2 (needed by Paramchem / CGenFF)
echo "Converting to mol2 via obabel ..."
$OBABEL "$OUTDIR/hvs_raw.pdb" -O "$OUTDIR/hvs.mol2" -h 2>&1
echo "  mol2 written to: $OUTDIR/hvs.mol2"

# Also export SMILES for reference
echo "HVS SMILES:"
$OBABEL "$OUTDIR/hvs_raw.pdb" -osmi 2>/dev/null

echo ""
echo "==================================================================="
echo "NEXT STEP (manual):"
echo "  1. Upload $OUTDIR/hvs.mol2 to https://cgenff.paramchem.org/"
echo "  2. Download the generated .str file"
echo "  3. Save it as $OUTDIR/hvs.str"
echo "  4. Check penalty scores in hvs.str (< 10 = good, 10-50 = moderate,"
echo "     > 50 = review needed)"
echo "==================================================================="
