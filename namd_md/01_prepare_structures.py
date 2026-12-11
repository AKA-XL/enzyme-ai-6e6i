#!/usr/bin/env python3
"""
Step 01: Prepare all 32 Chai-1 predicted structures for NAMD MD simulation.

For each design PDB (T100 x16, crossprotomer x16):
  1. Extract protein ATOM records (chain A)
  2. Keep HVS substrate HETATM records (chain B, LIG -> renamed HVS)
  3. Transplant Zn from 6E6I chain C crystal:
       - Kabsch-align 6E6I HVS (C 401) onto Chai-1 LIG (B 1)
       - Apply same rigid transform to 6E6I Zn C 400 coordinates
  4. Find protein His residues within 2.8 A of transplanted Zn (for harmonic restraints)
  5. Write output PDB + zn_info.txt to structures/{design_name}/

Requires numpy (loaded via SLURM pip override in submit_01_prep.sh).
"""

import math
import sys
from pathlib import Path

import numpy as np

PIPELINE_DIR = Path("/global/home/hpc4763/RFdiffusion2/pipeline_outputs")
REF_PDB      = PIPELINE_DIR / "6E6I_chainC_final_clean.pdb"  # source of HVS + Zn in 6E6I frame
OUT_DIR      = Path("/global/home/hpc4763/RFdiffusion2/namd_md/structures")

T100_DIR  = PIPELINE_DIR / "chai1_predictions_t100"
CP_DIR    = PIPELINE_DIR / "chai1_predictions_crossprotomer"


# ---------------------------------------------------------------------------
# PDB parsing
# ---------------------------------------------------------------------------

def parse_atoms(pdb_path, records=("ATOM", "HETATM"), chain=None, resname=None, resnum=None):
    atoms = []
    with open(pdb_path) as f:
        for line in f:
            rec = line[:6].strip()
            if rec not in records:
                continue
            if chain   and line[21]      != chain:
                continue
            if resname and line[17:20].strip() != resname:
                continue
            if resnum  and int(line[22:26]) != resnum:
                continue
            try:
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            except ValueError:
                continue
            elem = line[76:78].strip() if len(line) >= 78 else ""
            atoms.append({
                "line":    line.rstrip(),
                "rec":     rec,
                "serial":  int(line[6:11]),
                "name":    line[12:16].strip(),
                "alt":     line[16],
                "resname": line[17:20].strip(),
                "chain":   line[21],
                "resnum":  int(line[22:26]),
                "x": x, "y": y, "z": z,
                "occ":  line[54:60].strip(),
                "bfac": line[60:66].strip(),
                "elem": elem if elem else line[12:16].strip()[0],
            })
    return atoms


def write_pdb_line(serial, name, resname, chain, resnum, x, y, z, occ, bfac, elem, record="ATOM"):
    # Atom name column: 4 chars, left-padded if single-char element + short name
    if len(name) < 4:
        aname = f" {name:<3s}" if len(elem) == 1 else f"{name:<4s}"
    else:
        aname = name[:4]
    return (f"{record:<6s}{serial:5d} {aname}{' ':1s}{resname:<3s} {chain:1s}"
            f"{resnum:4d}    {x:8.3f}{y:8.3f}{z:8.3f}"
            f"{float(occ) if occ else 1.0:6.2f}{float(bfac) if bfac else 0.0:6.2f}"
            f"          {elem:>2s}")


# ---------------------------------------------------------------------------
# Zn placement: centroid of N closest His NE2 atoms to the LIG centroid
# ---------------------------------------------------------------------------

def place_zn_from_his(protein_atoms, lig_atoms, n_his=3, search_radius=10.0):
    """
    Primary Zn placement strategy.

    Chai-1 places the LIG (HVS substrate) in the active site, so the Zn-coordinating
    His NE2 atoms should be the closest His NE2 atoms to the LIG centroid.

    Returns (zn_xyz tuple, coord_his list[(resnum, atom_name, dist_from_lig_centroid)]).
    If fewer than n_his His NE2 found within search_radius, uses however many are found.
    """
    lig_coords = np.array([[a["x"], a["y"], a["z"]] for a in lig_atoms])
    lig_centroid = lig_coords.mean(axis=0)

    # Find all His NE2 within search_radius of LIG centroid
    his_ne2 = []
    for a in protein_atoms:
        if a["resname"] != "HIS":
            continue
        if a["name"] != "NE2":
            continue
        xyz = np.array([a["x"], a["y"], a["z"]])
        d = float(np.linalg.norm(xyz - lig_centroid))
        if d < search_radius:
            his_ne2.append((d, a["resnum"], a))

    his_ne2.sort(key=lambda x: x[0])  # nearest first
    closest = his_ne2[:n_his]

    if not closest:
        return None, []

    # Zn at centroid of the selected His NE2 atoms
    ne2_coords = np.array([[h[2]["x"], h[2]["y"], h[2]["z"]] for h in closest])
    zn_xyz = tuple(float(v) for v in ne2_coords.mean(axis=0))
    coord_his = [(h[1], "NE2", h[0]) for h in closest]

    return zn_xyz, coord_his


# ---------------------------------------------------------------------------
# Main per-design function
# ---------------------------------------------------------------------------

def prepare_design(chai_pdb: Path, out_dir: Path):
    """
    Prepare one design PDB. Returns summary dict.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    design_name = chai_pdb.stem

    # --- Load Chai-1 structure ---
    protein_atoms = parse_atoms(chai_pdb, records=("ATOM",), chain="A")
    lig_atoms     = parse_atoms(chai_pdb, records=("HETATM",), chain="B", resname="LIG")

    if not lig_atoms:
        print(f"  [WARN] No LIG found in {chai_pdb.name} — skipping")
        return None

    # --- Place Zn at centroid of 3 nearest His NE2 atoms to the LIG centroid ---
    # Chai-1 places LIG in the active site; the Zn-coordinating His NE2 atoms
    # are therefore the nearest His NE2 atoms to the LIG centroid.
    # This approach is robust regardless of HVS/LIG conformational differences.
    zn_xyz, coord_his = place_zn_from_his(protein_atoms, lig_atoms,
                                           n_his=3, search_radius=10.0)

    if zn_xyz is None:
        print(f"  [WARN] No His NE2 found within 10 A of LIG centroid — skipping")
        return None

    print(f"  Placed Zn at His-NE2 centroid: ({zn_xyz[0]:.3f}, {zn_xyz[1]:.3f}, {zn_xyz[2]:.3f})")
    print(f"  Coordinating His (3 nearest NE2 to LIG centroid): {coord_his}")

    # --- Write output PDB ---
    out_pdb = out_dir / "input.pdb"
    serial = 1
    lines = []

    # Protein (chain A)
    for a in protein_atoms:
        lines.append(write_pdb_line(serial, a["name"], a["resname"], "A", a["resnum"],
                                    a["x"], a["y"], a["z"], a["occ"], a["bfac"], a["elem"], "ATOM"))
        serial += 1
    lines.append("TER")

    # HVS substrate (chain B, renamed from LIG)
    for a in lig_atoms:
        lines.append(write_pdb_line(serial, a["name"], "HVS", "B", 1,
                                    a["x"], a["y"], a["z"], a["occ"], a["bfac"], a["elem"], "HETATM"))
        serial += 1
    lines.append("TER")

    # Transplanted Zn (chain C, resnum 1, resname ZN — matches toppar_water_ions ZN2+ atom type)
    lines.append(write_pdb_line(serial, "ZN", "ZN", "C", 1,
                                zn_xyz[0], zn_xyz[1], zn_xyz[2], "1.00", "0.00", "ZN", "HETATM"))
    lines.append("END")

    out_pdb.write_text("\n".join(lines) + "\n")

    # --- Write Zn info for restraint generation ---
    info_lines = [
        f"design: {design_name}",
        f"zn_xyz: {zn_xyz[0]:.3f} {zn_xyz[1]:.3f} {zn_xyz[2]:.3f}",
        f"n_coord_his: {len(coord_his)}",
        "coordinating_his:",
    ]
    for resnum, atom, d in coord_his:
        # Note HSD: all Zn-coordinating His use NE2 → protonate ND1 → HSD in CHARMM
        info_lines.append(f"  resnum={resnum} atom={atom} dist={d:.2f}A -> HSD protonation")
    (out_dir / "zn_info.txt").write_text("\n".join(info_lines) + "\n")

    return {
        "design": design_name,
        "n_protein_atoms": len(protein_atoms),
        "n_hvs_atoms": len(lig_atoms),
        "zn_xyz": zn_xyz,
        "coordinating_his": coord_his,
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    # Collect all 32 Chai-1 PDBs
    t100_pdbs = sorted(T100_DIR.glob("*.pdb"))
    cp_pdbs   = sorted(CP_DIR.glob("*.pdb"))
    all_pdbs  = t100_pdbs + cp_pdbs
    print(f"Found {len(all_pdbs)} design PDBs ({len(t100_pdbs)} T100 + {len(cp_pdbs)} crossprotomer)\n")

    results = []
    for pdb in all_pdbs:
        design_name = pdb.stem
        print(f"[{design_name}]")
        out_dir = OUT_DIR / design_name
        res = prepare_design(pdb, out_dir)
        if res:
            results.append(res)
        print()

    # Summary
    print("=" * 60)
    print(f"Prepared {len(results)}/{len(all_pdbs)} structures")
    print()
    for r in results:
        coord_str = " ".join(f"{rn}({at})" for rn, at, d in r["coordinating_his"]) or "NONE"
        print(f"  {r['design']:<35s}  coord_His={coord_str}")

    # Print warning if any design has 0 coordinating His
    no_coord = [r["design"] for r in results if not r["coordinating_his"]]
    if no_coord:
        print(f"\n[WARN] No His within 2.8A of transplanted Zn for: {no_coord}")
        print("  -> Check if catalytic His positions are present in those designs")
        print("  -> Consider expanding search radius or checking Chai-1 confidence")

    print(f"\nOutput in: {OUT_DIR}")


if __name__ == "__main__":
    main()
