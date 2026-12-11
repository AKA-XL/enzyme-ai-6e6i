#!/usr/bin/env python3
"""
03_write_constraints_pdb.py
Generate constraints.pdb from system.pdb for NAMD AMBER-mode minimization
and heating.  Protein backbone heavy atoms (N, CA, C, O) are assigned B=1.0;
all other atoms (sidechains, TSA, ZN, water) get B=0.0.
NAMD reads the B-factor column (conskcol B) and multiplies by constraintScaling
to obtain the spring constant in kcal/mol/Å².
"""
from pathlib import Path

SYSTEM_PDB  = Path("/global/home/hpc4763/RFdiffusion2/namd_md/systems/"
                   "6E6I_T100_d0_s3_gaff2/system.pdb")
CONS_PDB    = Path("/global/home/hpc4763/RFdiffusion2/namd_md/systems/"
                   "6E6I_T100_d0_s3_gaff2/constraints.pdb")

BACKBONE_NAMES = {"N", "CA", "C", "O"}
# Standard amino-acid residue names (ff14SB 3-letter, including HID/HIE/HIP)
AA_RESNAMES = {
    "ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","HID","HIE","HIP",
    "ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL",
    # N/C-terminal variants
    "NALA","NARG","NASN","NASP","NCYS","NGLN","NGLU","NGLY","NHID","NHIE",
    "NHIP","NILE","NLEU","NLYS","NMET","NPHE","NPRO","NSER","NTHR","NTRP",
    "NTYR","NVAL",
    "CALA","CARG","CASN","CASP","CCYS","CGLN","CGLU","CGLY","CHID","CHIE",
    "CHIP","CILE","CLEU","CLYS","CMET","CPHE","CPRO","CSER","CTHR","CTRP",
    "CTYR","CVAL",
}

constrained = 0
total = 0
out_lines = []

with open(SYSTEM_PDB) as f:
    for line in f:
        if line.startswith(("ATOM", "HETATM")):
            total += 1
            atom_name = line[12:16].strip()
            res_name  = line[17:21].strip()
            is_protein_backbone = (
                res_name in AA_RESNAMES and atom_name in BACKBONE_NAMES
            )
            bfactor = 1.00 if is_protein_backbone else 0.00
            if is_protein_backbone:
                constrained += 1
            # Rewrite B-factor field (columns 61-66, 1-based)
            new_line = line[:60] + f"{bfactor:6.2f}" + line[66:]
            out_lines.append(new_line)
        else:
            out_lines.append(line)

CONS_PDB.write_text("".join(out_lines))

print(f"Written: {CONS_PDB}")
print(f"  Total atoms:       {total:6d}")
print(f"  Constrained (B=1): {constrained:6d}  (backbone N/CA/C/O)")
print(f"  Free        (B=0): {total - constrained:6d}")
