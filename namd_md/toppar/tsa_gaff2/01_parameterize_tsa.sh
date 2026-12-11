#!/bin/bash
# 01_parameterize_tsa.sh
# Assign GAFF2 atom types + AM1-BCC charges to TSA using AmberTools 25.
# Input:  chain_B_tsa.pdb (18 heavy atoms, mol2 atom names, gem-diol geometry)
# Output: tsa_gaff2.mol2, tsa_gaff2.frcmod
#
# Run from: /global/home/hpc4763/RFdiffusion2/namd_md/toppar/tsa_gaff2/
# Usage:    bash 01_parameterize_tsa.sh

set -euo pipefail
module load ambertools/25.0

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC_PDB="/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_tsa/chain_B_tsa.pdb"
cd "$SCRIPT_DIR"

echo "=== Step 1: antechamber (GAFF2 atom types + AM1-BCC charges) ==="
echo "Input: $SRC_PDB"

# Use tsa_raw.mol2 as input: it already has all 31 atoms (18 heavy + 13 H)
# and the correct gem-diol topology (C10 is C.3 sp3, O11/O12 are O.3 OHs).
# Providing the full-H mol2 avoids the odd-electron-count error that occurs
# when antechamber reads only the 18-heavy-atom PDB with net charge -1.
#
# Charge annotation in tsa_raw.mol2 (@<TRIPOS>UNITY_ATOM_ATTR) sets the
# formal -1 on atom 1 (carboxylate O); antechamber honours this.
# We also pass -nc -1 explicitly as a cross-check.
#
# After antechamber, a Python script maps the GAFF2 types/charges back to
# the binding-site coordinates from chain_B_tsa.pdb.
SRC_MOL2="/global/home/hpc4763/RFdiffusion2/namd_md/toppar/tsa_hvs/tsa_raw.mol2"

antechamber \
    -i  "$SRC_MOL2"     -fi mol2 \
    -o  tsa_gaff2.mol2  -fo mol2 \
    -c  bcc  -at gaff2  \
    -nc -1   -rn TSA    \
    -j  5    -s  2

echo ""
echo "=== Step 2: parmchk2 (fill missing GAFF2 parameters) ==="
parmchk2 \
    -i tsa_gaff2.mol2 -f mol2 \
    -o tsa_gaff2.frcmod        \
    -s gaff2

echo ""
echo "=== Verification ==="
echo "--- GAFF2 atom types assigned ---"
grep "@<TRIPOS>ATOM" -A 50 tsa_gaff2.mol2 | grep -v BOND | grep -v MOLECULE | grep -v ATOM | head -35

echo ""
echo "--- Net charge check ---"
python3 - << 'PYEOF'
with open("tsa_gaff2.mol2") as f:
    lines = f.readlines()
in_atom = False
total = 0.0
for line in lines:
    if "@<TRIPOS>ATOM" in line:
        in_atom = True; continue
    if "@<TRIPOS>" in line and in_atom:
        break
    if in_atom:
        parts = line.split()
        if len(parts) >= 9:
            q = float(parts[8])
            total += q
            print(f"  {parts[1]:6s}  type={parts[5]:6s}  charge={q:+.4f}")
print(f"\n  NET CHARGE = {total:+.4f}  (expected -1.0000)")
PYEOF

echo ""
echo "--- Missing parameter check (frcmod) ---"
cat tsa_gaff2.frcmod

echo ""
echo "Done. Check output above before proceeding to tleap."
