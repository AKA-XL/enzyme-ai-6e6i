#!/usr/bin/env python3
"""
04_write_gaff2_colvars.py
Parse the tleap-built system.pdb and write a NAMD colvars config
for the GAFF2 TSA-MD system.

Zn-His harmonic restraints (k=20, r0=2.1 Å) + Zn-O05/O07 bidentate restraints.
All atom numbers are 1-indexed as in the AMBER prmtop / NAMD numbering.

Usage: python3 04_write_gaff2_colvars.py
"""
from pathlib import Path

SYSDIR = Path("/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_gaff2")
OUTDIR = Path("/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3")
OUTDIR.mkdir(parents=True, exist_ok=True)

PDB = SYSDIR / "system.pdb"
OUT = OUTDIR / "gaff2_colvars.conf"

if not PDB.exists():
    print(f"ERROR: {PDB} not found. Run tleap (build.tleap) first.")
    raise SystemExit(1)

# ── Parse system.pdb for atom numbers ────────────────────────────────────────
atoms = {}   # (resname, resid, atomname) -> 1-based index

with open(PDB) as f:
    idx = 0
    for line in f:
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            continue
        idx += 1
        aname   = line[12:16].strip()
        resname = line[17:20].strip()
        resid   = line[22:26].strip()
        atoms[(resname, resid, aname)] = idx

print(f"Parsed {idx} atoms from {PDB}")

# ── Find key atoms ────────────────────────────────────────────────────────────
def find(resname_pat, aname_pat, resid_pat=None):
    """Return (atom_index, resid) for first match."""
    import re
    for (rn, ri, an), i in atoms.items():
        if re.fullmatch(resname_pat, rn) and re.fullmatch(aname_pat, an):
            if resid_pat is None or re.fullmatch(resid_pat, ri):
                return i, ri
    return None, None

zn_idx,  _ = find("ZN",  "ZN")
# tleap renames TSA oxygens to sequential AMBER names:
#   O07 (carboxylate O)  → O
#   O08 (carboxylate O') → O1
#   O05 (alpha-keto O)   → O2
#   O11 (gem-diol OH1)   → O3
#   O12 (gem-diol OH2)   → O4
o05_idx, _ = find("TSA", "O2")   # alpha-keto oxygen
o07_idx, _ = find("TSA", "O")    # carboxylate oxygen (first)
o08_idx, _ = find("TSA", "O1")   # carboxylate oxygen (second)
o11_idx, _ = find("TSA", "O3")   # gem-diol OH1
o12_idx, _ = find("TSA", "O4")   # gem-diol OH2

# Zn-coordinating His NE2: residues 36, 141, 188 (all HID in AMBER)
his36_idx,  _ = find("HID", "NE2", "36")
his141_idx, _ = find("HID", "NE2", "141")
his188_idx, _ = find("HID", "NE2", "188")

print(f"\nKey atom indices (1-based, AMBER/NAMD order):")
print(f"  Zn               : {zn_idx}")
print(f"  TSA O05/O2 (α-keto) : {o05_idx}")
print(f"  TSA O07/O  (COO-)   : {o07_idx}")
print(f"  TSA O08/O1 (COO-)   : {o08_idx}")
print(f"  TSA O11/O3 (gem-OH1): {o11_idx}")
print(f"  TSA O12/O4 (gem-OH2): {o12_idx}")
print(f"  His36  NE2       : {his36_idx}")
print(f"  His141 NE2       : {his141_idx}")
print(f"  His188 NE2       : {his188_idx}")

missing = [k for k, v in {
    "ZN": zn_idx, "O05(O2)": o05_idx, "O07(O)": o07_idx,
    "His36-NE2": his36_idx, "His141-NE2": his141_idx, "His188-NE2": his188_idx,
}.items() if v is None]
if missing:
    print(f"\nERROR: Could not find: {missing}")
    raise SystemExit(1)

# Determine carboxylate arm (use O07/O)
Ocoo_idx  = o07_idx
Ocoo_name = "O07"

# ── Write colvars config ──────────────────────────────────────────────────────
lines = [
    "# GAFF2 TSA-MD colvars — T100_d0_s3",
    "# Zn-His harmonic restraints + Zn-TSA bidentate monitoring + restraints",
    f"# Zn: atom {zn_idx}  |  TSA O05: {o05_idx}  O07: {o07_idx}",
    f"# His36 NE2: {his36_idx}  His141 NE2: {his141_idx}  His188 NE2: {his188_idx}",
    "",
    "# ── Zn–His distance colvars ────────────────────────────────────────────",
    "",
    "colvar {",
    "  name Zn_HID36_NE2",
    "  distance {",
    f"    group1 {{ atomNumbers {zn_idx} }}",
    f"    group2 {{ atomNumbers {his36_idx} }}",
    "  }",
    "}",
    "",
    "colvar {",
    "  name Zn_HID141_NE2",
    "  distance {",
    f"    group1 {{ atomNumbers {zn_idx} }}",
    f"    group2 {{ atomNumbers {his141_idx} }}",
    "  }",
    "}",
    "",
    "colvar {",
    "  name Zn_HID188_NE2",
    "  distance {",
    f"    group1 {{ atomNumbers {zn_idx} }}",
    f"    group2 {{ atomNumbers {his188_idx} }}",
    "  }",
    "}",
    "",
    "harmonic {",
    "  colvars Zn_HID36_NE2 Zn_HID141_NE2 Zn_HID188_NE2",
    "  forceConstant 20.0",
    "  centers 2.1 2.1 2.1",
    "}",
    "",
    "# ── Zn–TSA bidentate monitoring ────────────────────────────────────────",
    "",
    "colvar {",
    "  name Zn_TSA_Oketo",
    "  distance {",
    f"    group1 {{ atomNumbers {zn_idx} }}",
    f"    group2 {{ atomNumbers {o05_idx} }}",
    "  }",
    "}",
    "",
    "colvar {",
    f"  name Zn_TSA_{Ocoo_name}",
    "  distance {",
    f"    group1 {{ atomNumbers {zn_idx} }}",
    f"    group2 {{ atomNumbers {Ocoo_idx} }}",
    "  }",
    "}",
    "",
    "# ── Zn–TSA bidentate harmonic restraints (k=20 kcal/mol/Å²) ───────────",
    "",
    "harmonic {",
    f"  colvars Zn_TSA_Oketo Zn_TSA_{Ocoo_name}",
    "  forceConstant 20.0",
    "  centers 2.1 2.1",
    "}",
    "",
]

if o11_idx:
    lines += [
        "# ── Gem-diol Zn distances (monitoring only) ─────────────────────────",
        "",
        "colvar {",
        "  name Zn_TSA_O11_gemdiol",
        "  distance {",
        f"    group1 {{ atomNumbers {zn_idx} }}",
        f"    group2 {{ atomNumbers {o11_idx} }}",
        "  }",
        "}",
        "",
    ]
if o12_idx:
    lines += [
        "colvar {",
        "  name Zn_TSA_O12_gemdiol",
        "  distance {",
        f"    group1 {{ atomNumbers {zn_idx} }}",
        f"    group2 {{ atomNumbers {o12_idx} }}",
        "  }",
        "}",
        "",
    ]

with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")

print(f"\nWritten: {OUT}")
