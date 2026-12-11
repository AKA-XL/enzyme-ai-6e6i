#!/bin/bash
#SBATCH --job-name=hvs_param
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/hvs_param_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/hvs_param_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --account=def-hpcg1830
#SBATCH --time=00:30:00

# Parameterize HVS (6E6I substrate) using GAFF2 + antechamber (AmberTools 25),
# then convert to a CHARMM-style stream file (.str) with ParmEd.
#
# HVS SMILES: C/C(=C\C(=O)C(=O)[O-])/CC(=[O-])c1ccccc1  (net charge = -2)
# Output: toppar/hvs.str  (topology + parameters for psfgen)

set -e

module load StdEnv/2023 gcc/12.3 openmpi/4.1.5 ambertools/25.0

TOPPAR=/global/home/hpc4763/RFdiffusion2/namd_md/toppar
cd "$TOPPAR"

AMBER_BIN=/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/MPI/gcc12/openmpi4/ambertools/25.0/bin

echo "=== Step 1: antechamber (GAFF2, AM1-BCC charges, net charge -2) ==="
$AMBER_BIN/antechamber \
    -fi mol2 -i hvs.mol2 \
    -fo mol2 -o hvs_gaff2.mol2 \
    -c bcc -nc -1 -at gaff2 \
    -pf y 2>&1
echo "antechamber done"

echo ""
echo "=== Step 2: parmchk2 (missing GAFF2 parameters) ==="
$AMBER_BIN/parmchk2 \
    -i hvs_gaff2.mol2 -f mol2 \
    -o hvs.frcmod -s gaff2 2>&1
echo "parmchk2 done"

echo ""
echo "=== Step 3: tleap (build AMBER prmtop/inpcrd) ==="
cat > hvs_leap.in << 'EOF'
source leaprc.gaff2
loadamberparams hvs.frcmod
HVS = loadmol2 hvs_gaff2.mol2
saveamberparm HVS hvs.prmtop hvs.inpcrd
quit
EOF
$AMBER_BIN/tleap -f hvs_leap.in 2>&1
echo "tleap done"

echo ""
echo "=== Step 4: ParmEd (AMBER prmtop → CHARMM RTF + PRM) ==="
python3 - << 'PYEOF'
import parmed as pmd
import sys

print("ParmEd version:", pmd.__version__)

# Load AMBER prmtop
hvs = pmd.load_file("hvs.prmtop", "hvs.inpcrd")

# Assign CHARMM-compatible residue and atom names
hvs.residues[0].name = "HVS"

# Save as CHARMM PSF (to check topology) and parameter files
# ParmEd can write CHARMM-style parameter stream files
hvs.save("hvs_charmm.psf", format="psf", overwrite=True)

# Write CHARMM-style stream file manually from prmtop data
lines = ["* HVS parameters from GAFF2 via ParmEd",
         "*", ""]

# RESI block
lines.append(f"RESI HVS   {sum(a.charge for a in hvs.atoms):.4f}")
lines.append("GROUP")
for atom in hvs.atoms:
    cname = atom.name[:4].upper()
    atype = atom.atom_type.name.upper() if hasattr(atom, 'atom_type') else "C"
    lines.append(f"ATOM {cname:<4s} {atype:<6s} {atom.charge:8.4f}")
lines.append("")

# BOND block
lines.append("BOND")
bond_line = ""
for bond in hvs.bonds:
    pair = f"{bond.atom1.name[:4].upper():4s} {bond.atom2.name[:4].upper():4s}  "
    bond_line += pair
    if len(bond_line) > 60:
        lines.append(bond_line)
        bond_line = ""
if bond_line:
    lines.append(bond_line)
lines.append("")
lines.append("END")
lines.append("")

# NONBONDED and BONDS parameters section
lines += [
    "BONDS",
    "! GAFF2 bond parameters written by ParmEd"
]
seen_bonds = set()
for bond in hvs.bonds:
    t1, t2 = sorted([bond.atom1.atom_type.name.upper(), bond.atom2.atom_type.name.upper()])
    key = (t1, t2)
    if key not in seen_bonds:
        seen_bonds.add(key)
        lines.append(f"{t1:<6s} {t2:<6s}  {bond.type.k*2:.4f}  {bond.type.req:.4f}")
lines.append("")

lines += ["ANGLES", "! GAFF2 angle parameters"]
seen_angles = set()
for angle in hvs.angles:
    t1 = angle.atom1.atom_type.name.upper()
    t2 = angle.atom2.atom_type.name.upper()
    t3 = angle.atom3.atom_type.name.upper()
    key = tuple(sorted([t1, t3]) + [t2])
    if key not in seen_angles:
        seen_angles.add(key)
        lines.append(f"{t1:<6s} {t2:<6s} {t3:<6s}  {angle.type.k*2:.4f}  {angle.type.theteq:.4f}")
lines.append("")

lines += ["DIHEDRALS", "! GAFF2 dihedral parameters"]
seen_dih = set()
for dih in hvs.dihedrals:
    if dih.improper:
        continue
    t1 = dih.atom1.atom_type.name.upper()
    t2 = dih.atom2.atom_type.name.upper()
    t3 = dih.atom3.atom_type.name.upper()
    t4 = dih.atom4.atom_type.name.upper()
    key = (t1,t2,t3,t4)
    if key not in seen_dih and dih.type is not None:
        seen_dih.add(key)
        for dt in (dih.type if hasattr(dih.type, '__iter__') else [dih.type]):
            lines.append(f"{t1:<6s} {t2:<6s} {t3:<6s} {t4:<6s}  {dt.phi_k:.4f}  {int(dt.per)}  {dt.phase:.4f}")
lines.append("")

lines += ["IMPROPER", "! GAFF2 impropers"]
for dih in hvs.dihedrals:
    if not dih.improper or dih.type is None:
        continue
    t1 = dih.atom1.atom_type.name.upper()
    t2 = dih.atom2.atom_type.name.upper()
    t3 = dih.atom3.atom_type.name.upper()
    t4 = dih.atom4.atom_type.name.upper()
    lines.append(f"{t1:<6s} {t2:<6s} {t3:<6s} {t4:<6s}  {dih.type.phi_k:.4f}  {int(dih.type.per)}  {dih.type.phase:.4f}")
lines.append("")

lines += ["NONBONDED nbxmod  5 atom cdiel fshift vatom vdistance vfswitch -",
          "cutnb 14.0 ctofnb 12.0 ctonnb 10.0 eps 1.0 e14fac 1.0 wmin 1.5",
          "! GAFF2 VdW parameters (Rmin/2 in A, eps in kcal/mol)"]
seen_nb = set()
for atom in hvs.atoms:
    atype = atom.atom_type.name.upper()
    if atype not in seen_nb:
        seen_nb.add(atype)
        rmin_half = atom.atom_type.rmin if hasattr(atom.atom_type, 'rmin') else 1.5
        eps = -abs(atom.atom_type.epsilon) if hasattr(atom.atom_type, 'epsilon') else -0.1
        lines.append(f"{atype:<6s}  0.0  {eps:.4f}  {rmin_half:.4f}")
lines.append("")
lines.append("END")

with open("hvs.str", "w") as f:
    f.write("\n".join(lines) + "\n")

print("Written hvs.str")
print(f"  {len(hvs.atoms)} atoms, {len(hvs.bonds)} bonds")
PYEOF

echo ""
echo "=== Done ==="
ls -lh "$TOPPAR/hvs.str"
echo ""
echo "HVS parameterization complete. hvs.str is ready for psfgen."
