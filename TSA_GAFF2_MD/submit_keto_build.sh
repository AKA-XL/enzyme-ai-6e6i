#!/bin/bash
#SBATCH --job-name=keto_build
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/keto_build_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/logs/keto_build_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --account=def-hpcg1830
#SBATCH --time=01:00:00

set -euo pipefail

PYTHON=/global/software/python/anaconda3-2024.06-1/bin/python3
TOPDIR=/global/home/hpc4763/RFdiffusion2/namd_md/toppar/tsa_keto
SYSDIR=/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_keto
SCRIPTS=/global/home/hpc4763/RFdiffusion2/namd_md/scripts
NAMD_SYSDIR=/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3_keto

mkdir -p "$TOPDIR" "$SYSDIR" "$NAMD_SYSDIR"

echo "=== Step 1: Create keto mol2 from gem-diol ==="
$PYTHON $SCRIPTS/06_prepare_keto_tsa.py

echo ""
echo "=== Step 2: antechamber — GAFF2 types + AM1-BCC charges ==="
module load ambertools/25.0
cd $TOPDIR
antechamber \
  -i tsa_keto_raw.mol2 -fi mol2 \
  -o tsa_keto_gaff2.mol2 -fo mol2 \
  -c bcc -at gaff2 -nc -1 \
  -rn TSA -pf y
echo "antechamber done"

echo ""
echo "=== Step 3: parmchk2 — missing parameters ==="
parmchk2 \
  -i tsa_keto_gaff2.mol2 -f mol2 \
  -o tsa_keto_gaff2.frcmod
echo "parmchk2 done"

echo ""
echo "=== Step 4: Create binding-site keto mol2 ==="
$PYTHON $SCRIPTS/07_create_keto_site_mol2.py

echo ""
echo "=== Step 5: tleap — build solvated system ==="
cd $SYSDIR
tleap -f build_keto.tleap 2>&1 | tee tleap.log
echo "tleap done"
ls -lh system.prmtop system.inpcrd system.pdb

echo ""
echo "=== Step 5b: Patch min.conf cell vectors from tleap output ==="
$PYTHON - << 'PYEOF'
import re, sys
from pathlib import Path

pdb = Path("/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_keto/system.pdb")
conf = Path("/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3_keto/min.conf")

# Read box dimensions from CRYST1 record in system.pdb
cryst1 = None
for line in pdb.read_text().splitlines():
    if line.startswith("CRYST1"):
        cryst1 = line
        break

if cryst1 is None:
    print("ERROR: No CRYST1 found in system.pdb", file=sys.stderr)
    sys.exit(1)

# CRYST1 format: CRYST1  X.XXX  Y.YYY  Z.ZZZ  90.00  90.00  90.00 ...
parts = cryst1.split()
x, y, z = float(parts[1]), float(parts[2]), float(parts[3])
print(f"Box from CRYST1: {x:.4f} x {y:.4f} x {z:.4f} Angstrom")

text = conf.read_text()
text = re.sub(
    r'cellBasisVector1\s+[\d.]+\s+[\d.]+\s+[\d.]+',
    f'cellBasisVector1  {x:.7f}   0.0          0.0',
    text
)
text = re.sub(
    r'cellBasisVector2\s+[\d.]+\s+[\d.]+\s+[\d.]+',
    f'cellBasisVector2   0.0        {y:.7f}    0.0',
    text
)
text = re.sub(
    r'cellBasisVector3\s+[\d.]+\s+[\d.]+\s+[\d.]+',
    f'cellBasisVector3   0.0         0.0         {z:.7f}',
    text
)
conf.write_text(text)
print(f"Patched min.conf: {conf}")
PYEOF

echo ""
echo "=== Step 6: Write constraints.pdb ==="
$PYTHON $SCRIPTS/09_write_keto_constraints_pdb.py

echo ""
echo "=== Step 7: Write keto_colvars.conf ==="
$PYTHON $SCRIPTS/08_write_keto_colvars.py

echo ""
echo "=== All build steps complete ==="
echo "System files:  $SYSDIR"
echo "NAMD conf dir: $NAMD_SYSDIR"
echo ""
echo "Next: bash submit_keto_replicates.sh"
