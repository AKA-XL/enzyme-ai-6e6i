#!/usr/bin/env python3
"""
Step 2: Prepare receptor PDBQTs for Vina and AD4Zn docking.

For each MBL structure:
  1. Keep ATOM records (protein) + ZN HETATM records only (strips waters, other HETATMs)
  2. Find ZN coordination partners within 2.8 Å → place Zd dummy atoms (for AD4Zn)
  3. Build receptor_vina.pdbqt  — standard Vina receptor (no Zd)
  4. Build receptor_ad4zn.pdbqt — AD4Zn receptor (protein + ZN + Zd atoms)
  5. Record ZN centroid (box center for docking)

Writes:
  data/docking/{variant}/receptor_vina.pdbqt
  data/docking/{variant}/receptor_ad4zn.pdbqt
  data/docking/{variant}/zn_center.txt   (x y z)

Usage:
    conda run -p ~/miniconda3/envs/chai1_env python3 step2_prepare_receptors.py
"""
import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

MBL_DIR    = Path(__file__).resolve().parent
KINETICS   = MBL_DIR / "mbl_kinetics.csv"
STRUCT_DIR = MBL_DIR / "data" / "structures"
DOCK_DIR   = MBL_DIR / "data" / "docking"

OBABEL = "/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/openbabel/3.1.1/bin/obabel"

ZN_NAMES   = {"ZN", "ZN1", "ZN2"}
COORD_ELEM = {"N", "O", "S"}
ZD_DIST    = 2.8   # Å cutoff for coordination partners
ZD_PLACE   = 2.0   # Å from Zn to Zd position (along coordination vector)
ZN_PAIR_CUTOFF = 5.0  # Å: Zn-Zn within this distance → binuclear active site


def parse_pdb(pdb_path: Path):
    protein_lines, zn_records = [], []
    for line in pdb_path.read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        name = line[12:16].strip()
        if line.startswith("ATOM"):
            protein_lines.append(line)
        elif line.startswith("HETATM") and name in ZN_NAMES:
            try:
                xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                zn_records.append({"line": line, "xyz": xyz, "name": name})
            except ValueError:
                pass
    return protein_lines, zn_records


def parse_protein_xyzs(protein_lines: list) -> list[tuple[str, np.ndarray]]:
    """Return (element, xyz) for protein atoms with N/O/S elements."""
    coords = []
    for line in protein_lines:
        name = line[12:16].strip()
        elem = (line[76:78].strip() if len(line) >= 78 else name[0])
        if elem not in COORD_ELEM:
            continue
        try:
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            coords.append((elem, xyz))
        except ValueError:
            pass
    return coords


def find_active_site_zn(zn_records: list) -> list:
    """
    Return the representative active-site Zn atoms:
    - If a binuclear pair (Zn-Zn < ZN_PAIR_CUTOFF Å) exists, return that pair.
    - Otherwise return just the first Zn (mononuclear).
    For multi-monomer ASUs, this selects the first active site found.
    """
    for i in range(len(zn_records)):
        for j in range(i + 1, len(zn_records)):
            dist = np.linalg.norm(zn_records[i]["xyz"] - zn_records[j]["xyz"])
            if dist < ZN_PAIR_CUTOFF:
                return [zn_records[i], zn_records[j]]
    return [zn_records[0]]


def make_zd_atoms(zn_records: list, protein_coords: list) -> list[str]:
    """Return HETATM lines for Zd dummy atoms (2 per Zn, along coordination vectors).
    Only places Zd for the representative active-site Zn atoms."""
    zd_lines = []
    serial = 9900
    active_zn = find_active_site_zn(zn_records)
    for zn in active_zn:
        zn_xyz = zn["xyz"]
        nearby = [
            (np.linalg.norm(xyz - zn_xyz), xyz)
            for _, xyz in protein_coords
            if np.linalg.norm(xyz - zn_xyz) < ZD_DIST
        ]
        nearby.sort(key=lambda t: t[0])
        for i, (_, coord_xyz) in enumerate(nearby[:2]):
            vec  = coord_xyz - zn_xyz
            norm = np.linalg.norm(vec)
            if norm < 0.01:
                continue
            zd_xyz = zn_xyz + (vec / norm) * ZD_PLACE
            x, y, z = zd_xyz
            serial += 1
            zd_lines.append(
                f"HETATM{serial:5d}  DU{i+1} DUM  Z{serial:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           D  "
            )
    return zd_lines


def hetatm_pdbqt(hetatm_line: str, charge: float, ad4_type: str) -> str:
    return f"{hetatm_line[:66].ljust(66)}  {charge:6.3f} {ad4_type:<2s}"


def obabel_to_pdbqt(pdb_lines: list, out_pdbqt: Path) -> bool:
    with tempfile.NamedTemporaryFile(suffix=".pdb", mode="w", delete=False) as fp:
        fp.write("\n".join(pdb_lines) + "\nEND\n")
        tmp = fp.name
    r = subprocess.run(
        [OBABEL, tmp, "-opdbqt", "-xr", "-h", "--partialcharge", "gasteiger", "-O", str(out_pdbqt)],
        capture_output=True, text=True,
    )
    Path(tmp).unlink(missing_ok=True)
    if r.returncode != 0:
        print(f"    [obabel warn] {r.stderr[:200]}")
        return out_pdbqt.exists()
    return True


def prepare_one(variant: str, pdb_id: str) -> dict:
    pdb_path = STRUCT_DIR / f"{pdb_id}.pdb"
    if not pdb_path.exists():
        return {"status": "pdb_missing"}

    protein_lines, zn_records = parse_pdb(pdb_path)
    if not zn_records:
        return {"status": "no_zinc"}

    out_dir = DOCK_DIR / variant
    out_dir.mkdir(parents=True, exist_ok=True)

    # Box center = centroid of first active-site Zn pair (not mean of all Zn in ASU)
    active_zn = find_active_site_zn(zn_records)
    zn_mean   = np.mean([z["xyz"] for z in active_zn], axis=0).tolist()

    # ── Vina receptor (protein ATOM records only — box is centered on ZN)
    vina_pdbqt = out_dir / "receptor_vina.pdbqt"
    ok = obabel_to_pdbqt(protein_lines, vina_pdbqt)
    if not ok:
        return {"status": "vina_prep_failed"}

    # ── AD4Zn receptor (protein + Zn + Zd)
    protein_coords = parse_protein_xyzs(protein_lines)
    zd_lines       = make_zd_atoms(zn_records, protein_coords)

    # obabel converts only the protein (no ZN or Zd — these are added manually)
    protein_pdbqt_path = out_dir / "_protein_only.pdbqt"
    obabel_to_pdbqt(protein_lines, protein_pdbqt_path)
    protein_pdbqt_lines = [
        l for l in protein_pdbqt_path.read_text().splitlines()
        if l.startswith(("ATOM", "HETATM", "REMARK", "TER"))
        and not l.startswith(("ROOT", "BRANCH", "ENDBRANCH", "ENDROOT", "TORSDOF"))
    ]

    ad4_records = (
        [f"REMARK AD4Zn receptor — {variant} ({pdb_id})"]
        + protein_pdbqt_lines
        + [hetatm_pdbqt(z["line"], 2.0, "Zn") for z in zn_records]
        + [hetatm_pdbqt(d, 0.0, "Zd") for d in zd_lines]
    )
    ad4_pdbqt = out_dir / "receptor_ad4zn.pdbqt"
    ad4_pdbqt.write_text("\n".join(ad4_records) + "\n")

    # Save box center
    (out_dir / "zn_center.txt").write_text(
        f"{zn_mean[0]:.3f} {zn_mean[1]:.3f} {zn_mean[2]:.3f}\n"
    )

    protein_pdbqt_path.unlink(missing_ok=True)
    print(f"  ZN center: ({zn_mean[0]:.2f}, {zn_mean[1]:.2f}, {zn_mean[2]:.2f})"
          f"  |  ASU Zn total={len(zn_records)}, active site={len(active_zn)}, Zd={len(zd_lines)}")
    return {"status": "ok", "zn_center": zn_mean,
            "n_zn_asu": len(zn_records), "n_zn_active": len(active_zn)}


def is_done(variant: str) -> bool:
    d = DOCK_DIR / variant
    return (
        (d / "receptor_vina.pdbqt").exists()
        and (d / "receptor_ad4zn.pdbqt").exists()
        and (d / "zn_center.txt").exists()
    )


def main():
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--skip-existing", action="store_true",
                        help="Skip variants where receptors are already prepared")
    parser.add_argument("--only", nargs="+", metavar="VARIANT")
    args = parser.parse_args()

    rows = list(csv.DictReader(open(KINETICS)))
    if args.only:
        rows = [r for r in rows if r["variant"] in args.only]

    results = {}
    for row in rows:
        variant = row["variant"]
        pdb_id  = row["pdb_id"].upper()
        if args.skip_existing and is_done(variant):
            print(f"\n[{variant}] ({pdb_id}) — already prepared, skipping")
            results[variant] = {"status": "skipped_existing"}
            continue
        print(f"\n[{variant}] ({pdb_id})")
        results[variant] = prepare_one(variant, pdb_id)
        print(f"  Status: {results[variant]['status']}")

    summary_path = DOCK_DIR / "prep_summary.json"
    summary_path.write_text(json.dumps(results, indent=2))
    ok = sum(1 for v in results.values() if v["status"] == "ok")
    print(f"\nPrepared: {ok}/{len(rows)} receptors → {summary_path}")


if __name__ == "__main__":
    main()
