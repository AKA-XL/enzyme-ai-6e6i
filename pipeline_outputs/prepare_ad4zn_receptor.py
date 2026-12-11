#!/usr/bin/env python3
"""
Convert 6E6I_chainC_AD4Zn.pdb → 6E6I_chainC_AD4Zn.pdbqt with Gasteiger charges.

Strategy:
  1. Write protein ATOM records to a temp PDB
  2. Run obabel --partialcharge gasteiger to assign partial charges
  3. Map charges back via (chain, resid, atom_name) key (obabel renumbers serials)
  4. Re-write PDBQT with our AD4 atom types + obabel charges
  5. Append ZN (Zn, q=0) and DUM (Zd, q=0) HETATM records

AutoDockTools canonical PDBQT line format:
  cols  1-66:  standard PDB ATOM record
  cols 67-70:  4 spaces
  cols 71-76:  %6.3f partial charge (signed, e.g. -0.278 or +0.386)
  col  77:     1 space
  cols 78-79:  %-2s AD4 atom type
Total: 79 chars per ATOM/HETATM line.
"""

import subprocess
import tempfile
from pathlib import Path

IN_PDB    = Path(__file__).parent / "6E6I_chainC_AD4Zn.pdb"
OUT_PDBQT = Path(__file__).parent / "6E6I_chainC_AD4Zn.pdbqt"
OBABEL    = "/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/openbabel/3.1.1/bin/obabel"

# Element → AutoDock4 atom type
ELEM_TO_AD4 = {
    "C":  "C",  "N":  "NA", "O":  "OA", "S":  "SA",
    "H":  "HD", "P":  "P",  "F":  "F",  "Cl": "Cl",
    "CL": "Cl", "Br": "Br", "BR": "Br", "I":  "I",
    "Zn": "Zn", "ZN": "Zn",
    "Fe": "Fe", "FE": "Fe",
    "Ca": "Ca", "CA": "Ca",
    "Mg": "Mg", "MG": "Mg",
    "Mn": "Mn", "MN": "Mn",
    "D":  "Zd",
}

def parse_element(line):
    elem = line[76:78].strip() if len(line) >= 78 else ""
    if not elem:
        name = line[12:16].strip().lstrip("0123456789")
        elem = name[:1] if name else "C"
    return elem.capitalize()

def atom_key(line):
    """(chain, resid, atom_name) — stable across serial renumbering."""
    chain     = line[21:22]
    resid     = line[22:26].strip()
    atom_name = line[12:16].strip()
    return (chain, resid, atom_name)

def pdbqt_line(raw, charge, ad4_type):
    base = raw[:66].ljust(66)
    return f"{base}    {charge:6.3f} {ad4_type:<2s}"

# ── Step 1: read input PDB ────────────────────────────────────────────────────
pdb_lines   = IN_PDB.read_text().splitlines()
protein_pdb = [l for l in pdb_lines if l.startswith("ATOM")]
zn_hetatm   = [l for l in pdb_lines if l.startswith("HETATM") and l[17:20].strip() == "ZN"]
dum_hetatm  = [l for l in pdb_lines if l.startswith("HETATM") and l[17:20].strip() == "DUM"]

# ── Step 2: obabel Gasteiger charges ─────────────────────────────────────────
with tempfile.NamedTemporaryFile(suffix=".pdb", mode="w", delete=False) as fp:
    fp.write("\n".join(protein_pdb) + "\nEND\n")
    tmp_pdb = fp.name
with tempfile.NamedTemporaryFile(suffix=".pdbqt", delete=False) as fp:
    tmp_pdbqt = fp.name

result = subprocess.run(
    [OBABEL, tmp_pdb, "-opdbqt", "-xr", "--partialcharge", "gasteiger", "-O", tmp_pdbqt],
    capture_output=True, text=True
)
if result.returncode != 0:
    raise RuntimeError(f"obabel failed:\n{result.stderr[:400]}")

# ── Step 3: map charges by (chain, resid, atom_name) ─────────────────────────
charge_map = {}
for raw in Path(tmp_pdbqt).read_text().splitlines():
    if not raw.startswith(("ATOM", "HETATM")):
        continue
    try:
        charge = float(raw[66:76])
    except (ValueError, IndexError):
        continue
    charge_map[atom_key(raw)] = charge

n_matched = sum(1 for l in protein_pdb if atom_key(l) in charge_map)
n_zero    = len(protein_pdb) - n_matched
print(f"  Charges matched: {n_matched}/{len(protein_pdb)} protein atoms "
      f"({n_zero} unmatched → q=0.000)")

# ── Step 4: write final PDBQT ─────────────────────────────────────────────────
records_out = [
    "REMARK  6E6I Chain C receptor with AD4Zn dummy atoms + Gasteiger charges",
    "REMARK  DUM residues = Zn2+ open coordination sites (five-coord TBP)",
]
for raw in protein_pdb:
    elem     = parse_element(raw)
    ad4_type = ELEM_TO_AD4.get(elem, elem[:2])
    charge   = charge_map.get(atom_key(raw), 0.0)
    records_out.append(pdbqt_line(raw, charge, ad4_type))
for raw in zn_hetatm:
    records_out.append(pdbqt_line(raw, 0.0, "Zn"))
for raw in dum_hetatm:
    records_out.append(pdbqt_line(raw, 0.0, "Zd"))

OUT_PDBQT.write_text("\n".join(records_out) + "\n")
print(f"Written: {OUT_PDBQT}")
print(f"  ATOM records : {sum(1 for l in records_out if l.startswith('ATOM'))}")
print(f"  ZN HETATM   : {len(zn_hetatm)}")
print(f"  Zd dummies  : {len(dum_hetatm)}")
# Verify line lengths
lengths = set(len(l) for l in records_out if l.startswith(("ATOM","HETATM")))
print(f"  ATOM/HETATM line lengths: {sorted(lengths)}")
print(f"  Sample N-term: {records_out[2]}")
