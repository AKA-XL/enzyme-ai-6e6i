#!/usr/bin/env python3
"""
Prepare 6E6I Chain C receptor for AutoDock4 with five-coordinate Zn2+ dummy atoms.

Dummy atom positions derived from HVS substrate coordination in crystal structure:
  - HVS_O08 direction (carboxylate O, equatorial):  Zn–O = 2.05 Å
  - HVS_O05 direction (carbonyl O,    axial):        Zn–O = 2.05 Å
Both projected to ideal Zn–O bond length; directions taken from crystal geometry.

Output: 6E6I_chainC_AD4Zn.pdb  — chain C protein + ZN + 2 dummy atoms (DUM)
        6E6I_chainC_AD4Zn.pdbqt — AutoDock4-ready PDBQT (if obabel available)

Usage:
    python add_zn_dummy_atoms.py
"""

import subprocess
import sys
import numpy as np
from pathlib import Path

REPO      = Path(__file__).resolve().parent
INPUT_PDB = REPO / "6E6I.pdb"
OUT_PDB   = REPO / "6E6I_chainC_AD4Zn.pdb"
OUT_PDBQT = REPO / "6E6I_chainC_AD4Zn.pdbqt"

# ── Zn2+ and dummy atom geometry (Chain C) ────────────────────────────────────
ZN_C      = np.array([60.819, 82.950, -29.158])
BOND_LEN  = 2.05   # Å — ideal Zn–O coordination bond length

# Unit vectors from Zn toward the two open substrate-binding positions
# Derived from crystal HVS oxygen positions, then normalised
O08_UNIT  = np.array([-0.6707, -0.4310, -0.6036])  # carboxylate O (equatorial)
O05_UNIT  = np.array([-0.7078,  0.7058, -0.0280])  # carbonyl    O (axial)

DUM1 = ZN_C + BOND_LEN * O08_UNIT   # [59.444, 82.066, -30.395]
DUM2 = ZN_C + BOND_LEN * O05_UNIT   # [59.368, 84.397, -29.215]

# ── PDB helpers ───────────────────────────────────────────────────────────────
def _hetatm(serial, name, resname, chain, resseq, xyz, element="D"):
    x, y, z = xyz
    return (f"HETATM{serial:5d} {name:<4s} {resname:<3s} {chain}{resseq:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2s}  ")

# ── Read chain C from 6E6I ────────────────────────────────────────────────────
protein_lines = []
zn_line       = None

with open(INPUT_PDB) as fh:
    for raw in fh:
        rec = raw[:6].strip()
        if rec not in ("ATOM", "HETATM"):
            continue
        chain   = raw[21]
        resname = raw[17:20].strip()
        if chain != "C":
            continue
        if rec == "ATOM":
            protein_lines.append(raw.rstrip())
        elif rec == "HETATM" and resname == "ZN":
            zn_line = raw.rstrip()
        # Skip HVS — it becomes the docking ligand, not part of receptor

if zn_line is None:
    sys.exit("ERROR: ZN not found in chain C")

n_protein = len(protein_lines)
print(f"Chain C protein ATOM records : {n_protein}")
print(f"Zn2+ HETATM record           : found")

# ── Build dummy atom HETATM lines ─────────────────────────────────────────────
# Atom type "D" in element column; AutoDock4 atom type "Zd" set in PDBQT
dum1_line = _hetatm(n_protein + 2, " DU1", "DUM", "C", 998, DUM1, element="D")
dum2_line = _hetatm(n_protein + 3, " DU2", "DUM", "C", 999, DUM2, element="D")

print(f"\nDummy atom 1 (carboxylate, equatorial): {DUM1.round(3)}")
print(f"Dummy atom 2 (carbonyl,    axial):       {DUM2.round(3)}")

# ── Write modified PDB ────────────────────────────────────────────────────────
with open(OUT_PDB, "w") as fh:
    fh.write("REMARK  6E6I Chain C receptor with AD4Zn dummy atoms\n")
    fh.write("REMARK  DUM residues = Zn2+ open coordination positions (five-coord TBP)\n")
    fh.write("REMARK  Dum1 (DU1): carboxylate O site (equatorial, Zn-O direction of HVS O08)\n")
    fh.write("REMARK  Dum2 (DU2): carbonyl    O site (axial,      Zn-O direction of HVS O05)\n")
    for line in protein_lines:
        fh.write(line + "\n")
    fh.write(zn_line + "\n")
    fh.write(dum1_line + "\n")
    fh.write(dum2_line + "\n")
    fh.write("END\n")

print(f"\nWritten: {OUT_PDB}")

# ── Convert to PDBQT via obabel if available ──────────────────────────────────
try:
    result = subprocess.run(
        ["obabel", str(OUT_PDB), "-O", str(OUT_PDBQT), "-xr"],
        capture_output=True, text=True
    )
    if OUT_PDBQT.exists():
        # Post-process: set dummy atoms to AutoDock4 type "Zd" (zero charge, attractive)
        lines = OUT_PDBQT.read_text().splitlines()
        fixed = []
        for line in lines:
            if "DU1" in line or "DU2" in line:
                # Replace obabel-assigned type with Zd; zero the charge
                parts = line.split()
                # PDBQT charge is column 70-76, atom type is last field
                line = line[:70] + "  0.000" + " Zd\n"
                fixed.append(line.rstrip())
            else:
                fixed.append(line)
        OUT_PDBQT.write_text("\n".join(fixed) + "\n")
        print(f"Written: {OUT_PDBQT}")
        print("  NOTE: dummy atom type set to 'Zd' — add Zd parameters to AD4.1_bound.dat")
    else:
        print(f"obabel ran but no PDBQT produced: {result.stderr.strip()}")
except FileNotFoundError:
    print("obabel not found — skipping PDBQT conversion")
    print("To convert manually:  obabel 6E6I_chainC_AD4Zn.pdb -O 6E6I_chainC_AD4Zn.pdbqt -xr")

# ── Print AutoDock4 force field parameters needed ─────────────────────────────
print("""
─────────────────────────────────────────────────────────────────
AD4 force field additions needed in AD4.1_bound.dat:
─────────────────────────────────────────────────────────────────
# Zd  — Zinc dummy atom (attractive well for O/N coordination)
atom_par Zd   0.00  0.00  0.00   0.00   0   0   0   0  -1  -1    0.00
# Zd–OA  attractive interaction (mimics Zn–O coordination bond)
# Parameters from Santos-Martins et al. 2014 J.Chem.Theory.Comput.
pair_par Zd OA  0.0  2.05  12  6   0.0
pair_par Zd OD  0.0  2.05  12  6   0.0
pair_par Zd N   0.0  2.10  12  6   0.0
pair_par Zd NA  0.0  2.10  12  6   0.0
─────────────────────────────────────────────────────────────────
""")
