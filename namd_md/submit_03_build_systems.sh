#!/bin/bash
#SBATCH --job-name=build_systems
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/build_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/build_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --account=def-hpcg1830
#SBATCH --time=06:00:00
# Builds all 32 solvated+ionized NAMD systems via VMD psfgen.
# Each design: split PDB -> psfgen -> solvate -> autoionize -> write XSC.
# ~5-10 min per design; 32 designs total -> ~4h.
#
# USAGE: sbatch submit_03_build_systems.sh

NAMD_MD=/global/home/hpc4763/RFdiffusion2/namd_md

echo "Build started: $(date)"
echo "Node: $(hostname)"

module purge
module load StdEnv/2023 gcc/12.3
module load vmd/1.9.4a57 2>/dev/null || true

VMDLIBDIR=/cvmfs/restricted.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/vmd/1.9.4a57/lib
export VMDDIR=$VMDLIBDIR
export TCL_LIBRARY=$VMDLIBDIR/scripts/tcl
export PYTHONPATH=$VMDLIBDIR/scripts/python${PYTHONPATH:+:$PYTHONPATH}
export LD_LIBRARY_PATH=$VMDLIBDIR${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export STRIDE_BIN=$VMDLIBDIR/stride_LINUXAMD64
export SURF_BIN=$VMDLIBDIR/surf_LINUXAMD64
export VMDNOMPI=1
VMD_BIN=$VMDLIBDIR/vmd_LINUXAMD64
echo "VMD: $VMD_BIN"

mkdir -p "$NAMD_MD/logs" "$NAMD_MD/systems"

# 03_build_systems.tcl iterates all designs in structures/ and builds each system.
# Designs already having ionized.psf are not skipped automatically — to skip built
# designs, either remove them from structures/ or check per-design below.

echo "Starting VMD psfgen for all designs..."
$VMD_BIN -dispdev text -e "$NAMD_MD/03_build_systems.tcl" 2>&1

echo ""
echo "=== Build complete: $(date) ==="
echo "Systems ready:"
for d in "$NAMD_MD/systems"/*/; do
    name=$(basename "$d")
    if [[ -f "$d/ionized.psf" && -f "$d/ionized.pdb" && -f "$d/ionized.xsc" ]]; then
        echo "  OK  $name"
    elif [[ -d "$d" ]]; then
        echo "  MISSING  $name"
    fi
done
echo ""
echo "Next: sbatch 04_submit_md_array.sh"
