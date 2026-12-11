#!/usr/bin/env python3
"""
Step 1: Download MBL PDB structures from RCSB.

Reads mbl_kinetics.csv and downloads each PDB to data/structures/.
Validates that each downloaded structure has ZN HETATM records.

Usage:
    module load StdEnv/2023 python/3.10
    python3 step1_fetch_pdbs.py
"""
import csv
import sys
import urllib.request
import urllib.error
from pathlib import Path

MBL_DIR    = Path(__file__).resolve().parent
KINETICS   = MBL_DIR / "mbl_kinetics.csv"
STRUCT_DIR = MBL_DIR / "data" / "structures"
RCSB_URL   = "https://files.rcsb.org/download/{pdb_id}.pdb"


def has_zinc(pdb_path: Path) -> int:
    count = sum(
        1 for line in pdb_path.read_text().splitlines()
        if line.startswith("HETATM") and line[12:16].strip() in ("ZN", "ZN1", "ZN2")
    )
    return count


def fetch_pdb(pdb_id: str, out_dir: Path) -> Path | None:
    out_path = out_dir / f"{pdb_id}.pdb"
    if out_path.exists():
        print(f"  Already exists: {pdb_id}.pdb")
        return out_path
    url = RCSB_URL.format(pdb_id=pdb_id)
    try:
        urllib.request.urlretrieve(url, out_path)
        return out_path
    except urllib.error.HTTPError as e:
        print(f"  [ERROR] {pdb_id}: HTTP {e.code} — {url}")
        return None
    except Exception as e:
        print(f"  [ERROR] {pdb_id}: {e}")
        return None


def main():
    STRUCT_DIR.mkdir(parents=True, exist_ok=True)

    rows = list(csv.DictReader(open(KINETICS)))
    print(f"Fetching {len(rows)} structures from RCSB\n")

    ok, failed, no_zn = [], [], []
    for row in rows:
        variant = row["variant"]
        pdb_id  = row["pdb_id"].upper()
        print(f"[{variant}] ({pdb_id})")

        pdb_path = fetch_pdb(pdb_id, STRUCT_DIR)
        if pdb_path is None:
            failed.append(variant)
            continue

        zn_count = has_zinc(pdb_path)
        if zn_count == 0:
            print(f"  [WARN] No ZN HETATM found in {pdb_id} — skipping")
            no_zn.append(variant)
        else:
            print(f"  OK  — {zn_count} ZN atom(s) found")
            ok.append(variant)

    print(f"\n{'='*60}")
    print(f"Downloaded and validated: {len(ok)}/{len(rows)}")
    if failed:
        print(f"Download failed:  {failed}")
    if no_zn:
        print(f"No Zn found:      {no_zn}")
    if ok:
        print(f"Ready for docking: {ok}")


if __name__ == "__main__":
    main()
