#!/usr/bin/env python3
"""
Convert 4 RFD3 backbone CIF.gz files to PDB format using gemmi.

Input CIF.gz files:
  rfd3_T100/...model_0.cif.gz  → backbones/rfd3_T100_m0.pdb
  rfd3_T100/...model_1.cif.gz  → backbones/rfd3_T100_m1.pdb
  rfd3_crossprotomer/...model_0.cif.gz → backbones/rfd3_cp_m0.pdb
  rfd3_crossprotomer/...model_1.cif.gz → backbones/rfd3_cp_m1.pdb

Run with chai1_env (gemmi is available there):
    conda run -p ~/miniconda3/envs/chai1_env python3 step1_convert_cif_to_pdb.py
"""
import gzip
import os
import tempfile
from pathlib import Path

import gemmi

RFD3_DIR = Path(__file__).resolve().parent
OUT_DIR  = RFD3_DIR / "backbones"
OUT_DIR.mkdir(exist_ok=True)

INPUTS = [
    (
        RFD3_DIR / "rfd3_T100" / "6E6I_T100_rfd3_6E6I_active_site_rfd3_0_model_0.cif.gz",
        OUT_DIR / "rfd3_T100_m0.pdb",
        "T100 model_0",
    ),
    (
        RFD3_DIR / "rfd3_T100" / "6E6I_T100_rfd3_6E6I_active_site_rfd3_0_model_1.cif.gz",
        OUT_DIR / "rfd3_T100_m1.pdb",
        "T100 model_1",
    ),
    (
        RFD3_DIR / "rfd3_crossprotomer" / "6E6I_cp_rfd3_6E6I_crossprotomer_rfd3_0_model_0.cif.gz",
        OUT_DIR / "rfd3_cp_m0.pdb",
        "CP model_0",
    ),
    (
        RFD3_DIR / "rfd3_crossprotomer" / "6E6I_cp_rfd3_6E6I_crossprotomer_rfd3_0_model_1.cif.gz",
        OUT_DIR / "rfd3_cp_m1.pdb",
        "CP model_1",
    ),
]


def cif_gz_to_pdb(cif_gz: Path, pdb_out: Path, label: str) -> None:
    print(f"\n[{label}] {cif_gz.name}")
    with gzip.open(cif_gz, "rt") as fh:
        content = fh.read()
    with tempfile.NamedTemporaryFile(suffix=".cif", mode="w", delete=False) as tmp:
        tmp.write(content)
        tmp_path = tmp.name
    try:
        structure = gemmi.read_structure(tmp_path)
    finally:
        os.unlink(tmp_path)

    # Report chain structure
    for model in structure:
        model_name = getattr(model, 'name', str(model))
        print(f"  Chains in model {model_name!r}:")
        for chain in model:
            residues = list(chain)
            atom_types = set(r.entity_type.name for r in residues)
            res_count  = len(residues)
            resnums    = [str(r.seqid) for r in residues[:3]] + (["..."] if res_count > 3 else [])
            print(f"    Chain {chain.name!r}: {res_count} residues "
                  f"(types={atom_types}) — first resnums: {', '.join(resnums)}")

    options = gemmi.PdbWriteOptions()
    options.minimal_file = False
    structure.write_pdb(str(pdb_out), options)

    # Verify residue numbering after conversion
    ca_count = 0
    resnums_seen = []
    for line in pdb_out.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            resnums_seen.append(int(line[22:26]))
            ca_count += 1
    if resnums_seen:
        print(f"  → PDB written: {pdb_out.name}")
        print(f"    CA atoms: {ca_count}, resnum range: {min(resnums_seen)}–{max(resnums_seen)}")
        # Check if residue numbers are contiguous
        gaps = [resnums_seen[i+1] - resnums_seen[i] for i in range(len(resnums_seen)-1)]
        non_consecutive = [(resnums_seen[i], resnums_seen[i+1])
                           for i, g in enumerate(gaps) if g > 1]
        if non_consecutive:
            print(f"    WARNING: numbering gaps at: {non_consecutive[:5]}")
        else:
            print(f"    Numbering: contiguous 1–{max(resnums_seen)}")
    else:
        print(f"  WARNING: no CA atoms found in {pdb_out.name}")

    # Count HETATM records
    hetatm_lines = [l for l in pdb_out.read_text().splitlines() if l.startswith("HETATM")]
    resnames = {}
    for l in hetatm_lines:
        rn = l[17:20].strip()
        resnames[rn] = resnames.get(rn, 0) + 1
    if resnames:
        print(f"    HETATM: {dict(resnames)}")
    else:
        print(f"    HETATM: none (ligands missing — check CIF)")


def main():
    for cif_gz, pdb_out, label in INPUTS:
        if not cif_gz.exists():
            print(f"\n[{label}] MISSING: {cif_gz}")
            continue
        cif_gz_to_pdb(cif_gz, pdb_out, label)
    print("\nDone. Check chain structure and HETATM counts above before proceeding to LigandMPNN.")


if __name__ == "__main__":
    main()
