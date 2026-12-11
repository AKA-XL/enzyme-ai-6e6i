#!/usr/bin/env python3
"""
02_prepare_amber_pdbs.py
Convert CHARMM-format PDBs to AMBER-compatible PDBs for tleap.

Changes:
  chain_A.pdb  ->  chain_A_amber.pdb   : HIS -> HID (all 8 are HSD in CHARMM)
  chain_C.pdb  ->  chain_C_zn.pdb      : rename ZN residue to ZN2 for AMBER ion lib

Writes to: /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_gaff2/
"""
from pathlib import Path

SRC  = Path("/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3")
OUT  = Path("/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_gaff2")
OUT.mkdir(parents=True, exist_ok=True)

# ── chain_A.pdb: HIS -> HID ──────────────────────────────────────────────────
src_a = SRC / "chain_A.pdb"
dst_a = OUT / "chain_A_amber.pdb"

changed = 0
out_lines = []
with open(src_a) as f:
    for line in f:
        if (line.startswith("ATOM") or line.startswith("HETATM")) and \
           line[17:20].strip() == "HIS":
            line = line[:17] + "HID" + line[20:]
            changed += 1
        out_lines.append(line)

with open(dst_a, "w") as f:
    f.writelines(out_lines)

print(f"chain_A_amber.pdb: {changed} atoms renamed HIS->HID")

# Verify HID residue numbers
hid_resids = sorted(set(
    line[22:26].strip()
    for line in out_lines
    if (line.startswith("ATOM") or line.startswith("HETATM"))
    and line[17:20].strip() == "HID"
))
print(f"  HID residues: {hid_resids}")
print(f"  (Expected Zn-coordinating: 36, 141, 188; others: 8, 10, 29, 159, 209)")

# ── chain_C.pdb: ZN -> ZN2 residue name for AMBER atomic_ions.off ───────────
src_c = SRC / "chain_C.pdb"
dst_c = OUT / "chain_C_zn.pdb"

# AMBER atomic_ions.off uses residue name "ZN" for Zn2+
# tleap maps "ZN" in PDB to ZN2+ if atomic_ions.off is loaded
# Keep atom name ZN, residue name ZN, chain removed (tleap prefers no chain for ions)
out_zn = []
with open(src_c) as f:
    for line in f:
        if line.startswith("HETATM") or line.startswith("ATOM"):
            # cols: 0-5 record, 6-10 serial, 12-15 name, 16 alt, 17-19 resname,
            #       20 chain, 22-25 resseq
            # Normalize: atom name ZN, residue name ZN, chain " "
            serial  = line[6:11]
            name    = " ZN "          # cols 12-15
            resname = "ZN  "          # cols 17-20 (residue + chain)
            resseq  = "   1"          # cols 22-25
            coords  = line[30:54]
            rest    = line[54:]
            newline = (f"HETATM{serial} {name} {resname} {resseq}    "
                       f"{coords}{rest}")
            out_zn.append(newline)
        elif line.startswith("END"):
            out_zn.append("END\n")

with open(dst_c, "w") as f:
    f.writelines(out_zn)

print(f"\nchain_C_zn.pdb written:")
for line in out_zn:
    if line.strip():
        print(f"  {line.rstrip()}")

print("\nDone. Ready for tleap.")
