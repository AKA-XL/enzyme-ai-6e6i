#!/usr/bin/env python3
"""
Step 3: Prepare nitrocefin PDBQT for Vina and AD4Zn docking.

Nitrocefin: universal chromogenic MBL substrate (PubChem CID 6436140, MW ~516)
SMILES: C1C(=C(N2[C@H](S1)[C@@H](C2=O)NC(=O)CC3=CC=CS3)C(=O)O)/C=C/C4=C(C=C(C=C4)[N+](=O)[O-])[N+](=O)[O-]

Steps:
  1. SMILES → 3D SDF (obabel --gen3d, MMFF94 force field)
  2. SDF → PDBQT with Gasteiger charges (for Vina)
  3. Report atom types found in the PDBQT (needed for AD4Zn GPF)

Outputs:
  data/ligand/nitrocefin.sdf
  data/ligand/nitrocefin.pdbqt
  data/ligand/nitrocefin_atom_types.txt

Usage:
    conda run -p ~/miniconda3/envs/chai1_env python3 step3_prepare_nitrocefin.py
"""
import subprocess
import sys
from pathlib import Path

MBL_DIR = Path(__file__).resolve().parent
LIG_DIR = MBL_DIR / "data" / "ligand"
LIG_DIR.mkdir(parents=True, exist_ok=True)

OBABEL = "/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/openbabel/3.1.1/bin/obabel"

NITROCEFIN_SMILES = (
    "C1C(=C(N2[C@H](S1)[C@@H](C2=O)NC(=O)CC3=CC=CS3)C(=O)O)"
    "/C=C/C4=C(C=C(C=C4)[N+](=O)[O-])[N+](=O)[O-]"
)

SDF_OUT   = LIG_DIR / "nitrocefin.sdf"
PDBQT_OUT = LIG_DIR / "nitrocefin.pdbqt"
TYPES_OUT = LIG_DIR / "nitrocefin_atom_types.txt"


def run(cmd, label=""):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(f"  [ERROR] {label}: {r.stderr[:300]}")
        sys.exit(1)
    return r


def extract_ad4_types(pdbqt_path: Path) -> list[str]:
    types = set()
    for line in pdbqt_path.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")) and len(line) >= 79:
            t = line[77:79].strip()
            if t:
                types.add(t)
    types.add("Zd")   # always include Zd for zinc interaction maps
    return sorted(types)


def main():
    # ── 1. SMILES → 3D SDF (generate 3D coordinates)
    print("Generating 3D coordinates (MMFF94) ...")
    run(
        [OBABEL, f"-:{NITROCEFIN_SMILES}", "--gen3d", "--ff", "MMFF94",
         "-O", str(SDF_OUT)],
        "3D generation",
    )
    if not SDF_OUT.exists() or SDF_OUT.stat().st_size < 100:
        print(f"  [ERROR] SDF not generated or empty: {SDF_OUT}")
        sys.exit(1)
    print(f"  SDF written: {SDF_OUT}")

    # ── 2. SDF → PDBQT with Gasteiger partial charges
    print("Converting to PDBQT (Gasteiger charges) ...")
    run(
        [OBABEL, str(SDF_OUT), "-O", str(PDBQT_OUT),
         "--partialcharge", "gasteiger"],
        "PDBQT conversion",
    )
    if not PDBQT_OUT.exists():
        print(f"  [ERROR] PDBQT not generated: {PDBQT_OUT}")
        sys.exit(1)
    print(f"  PDBQT written: {PDBQT_OUT}")

    # ── 3. Extract AD4 atom types for GPF generation in step4
    types = extract_ad4_types(PDBQT_OUT)
    TYPES_OUT.write_text(" ".join(types) + "\n")
    print(f"  AD4 atom types: {' '.join(types)}")
    print(f"  Types file: {TYPES_OUT}")

    # Sanity-check
    pdbqt_text = PDBQT_OUT.read_text()
    atom_count = sum(1 for l in pdbqt_text.splitlines() if l.startswith(("ATOM", "HETATM")))
    print(f"\nNitrocefin PDBQT: {atom_count} heavy atoms — ready for docking")


if __name__ == "__main__":
    main()
