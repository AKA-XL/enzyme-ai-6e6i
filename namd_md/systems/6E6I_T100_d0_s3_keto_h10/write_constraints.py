#!/usr/bin/env python3
"""
09_write_keto_constraints_pdb.py
Generate two constraints PDB files for the keto-TSA NAMD system.

constraints.pdb         — used in equil/prod: backbone B=1.0, TSA/ZN/water B=0.0
min_heat_constraints.pdb — used in min/heat:   backbone B=1.0, TSA heavy B=2.0
                           (keeps TSA from flying away during clash resolution)
"""
from pathlib import Path

SYSTEM_PDB     = Path("/global/home/hpc4763/RFdiffusion2/namd_md/systems/"
                      "6E6I_T100_d0_s3_keto_h10/system.pdb")
CONS_PDB       = Path("/global/home/hpc4763/RFdiffusion2/namd_md/systems/"
                      "6E6I_T100_d0_s3_keto_h10/constraints.pdb")
MINHEAT_PDB    = Path("/global/home/hpc4763/RFdiffusion2/namd_md/systems/"
                      "6E6I_T100_d0_s3_keto_h10/min_heat_constraints.pdb")

BACKBONE_NAMES = {"N", "CA", "C", "O"}
AA_RESNAMES = {
    "ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","HID","HIE","HIP",
    "ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL",
    "NALA","NARG","NASN","NASP","NCYS","NGLN","NGLU","NGLY","NHID","NHIE",
    "NHIP","NILE","NLEU","NLYS","NMET","NPHE","NPRO","NSER","NTHR","NTRP",
    "NTYR","NVAL",
    "CALA","CARG","CASN","CASP","CCYS","CGLN","CGLU","CGLY","CHID","CHIE",
    "CHIP","CILE","CLEU","CLYS","CMET","CPHE","CPRO","CSER","CTHR","CTRP",
    "CTYR","CVAL",
}

def set_bfactor(line, bfac):
    if len(line) >= 66:
        return line[:60] + f"{bfac:6.2f}" + line[66:]
    return line[:60] + f"{bfac:6.2f}\n"

lines_equil   = []  # backbone only
lines_minheat = []  # backbone + TSA heavy atoms

n_bb = 0; n_tsa_heavy = 0; total = 0

with open(SYSTEM_PDB) as f:
    for line in f:
        if not line.startswith(("ATOM", "HETATM")):
            lines_equil.append(line)
            lines_minheat.append(line)
            continue

        total += 1
        atom_name = line[12:16].strip()
        res_name  = line[17:21].strip()

        is_backbone = (atom_name in BACKBONE_NAMES and res_name in AA_RESNAMES)
        is_tsa_heavy = (res_name == "TSA" and not atom_name.startswith("H"))

        # equil/prod: only backbone restrained
        b_equil = 1.0 if is_backbone else 0.0
        # min/heat: backbone + TSA heavy atoms
        if is_backbone:
            b_minheat = 1.0
        elif is_tsa_heavy:
            b_minheat = 2.0
        else:
            b_minheat = 0.0

        lines_equil.append(set_bfactor(line, b_equil))
        lines_minheat.append(set_bfactor(line, b_minheat))

        if is_backbone:    n_bb += 1
        if is_tsa_heavy:   n_tsa_heavy += 1

CONS_PDB.parent.mkdir(parents=True, exist_ok=True)
CONS_PDB.write_text("".join(lines_equil))
MINHEAT_PDB.write_text("".join(lines_minheat))

print(f"Wrote {CONS_PDB}")
print(f"  backbone constrained: {n_bb} atoms (B=1.0)")

print(f"Wrote {MINHEAT_PDB}")
print(f"  backbone constrained:   {n_bb} atoms (B=1.0)")
print(f"  TSA heavy constrained: {n_tsa_heavy} atoms (B=2.0)")
print(f"  Total atoms: {total}")
