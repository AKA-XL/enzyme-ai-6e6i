#!/usr/bin/env python3
"""
Active-site Cα RMSD + ligand heavy-atom RMSD for RFD3 Chai-1 predictions.
Adapted from /global/home/hpc4763/RFdiffusion2/compute_rmsd_chai1.py.

For each Chai-1 PDB:
  1. Kabsch-superpose 9 catalytic Cα atoms onto the reference.
  2. Report active-site Cα RMSD.
  3. Apply the same rotation to the predicted ligand (Chain B LIG).
  4. Report ligand heavy-atom RMSD vs reference HVS.

Scaffold-to-reference mapping:
  rfd3_T100_m0, rfd3_T100_m1 → 6E6I_chainC_final_clean.pdb (Chain C)
  rfd3_cp_m0, rfd3_cp_m1     → 6E6I_chainC_crossprotomer.pdb (Chain C, 9 pairs only)

Outputs:
  RFdiffusion3/pipeline_outputs/rmsd_results.json
  RFdiffusion3/pipeline_outputs/rmsd_results.csv
"""
import csv
import json
import sys
import numpy as np
from pathlib import Path

RFD3_DIR = Path(__file__).resolve().parent
REPO     = RFD3_DIR.parent
PRED_DIR = RFD3_DIR / "chai1_predictions"
OUT_DIR  = RFD3_DIR / "pipeline_outputs"
OUT_DIR.mkdir(exist_ok=True)

REF_T100 = REPO / "6E6I_chainC_final_clean.pdb"
REF_CP   = REPO / "pipeline_outputs" / "6E6I_chainC_crossprotomer.pdb"

# Catalytic Cα maps derived from diffused_index_map.
# Format: (design_chain, design_resnum) → (ref_chain, ref_resnum)
# CP designs: only 9 Chain C pairs used (same as RFD2 convention for comparability).
RFD3_T100_MAP = {
    "rfd3_T100_m0": [
        (("A", 52),  ("C", 6)),   (("A", 92),  ("C", 8)),   (("A", 169), ("C", 72)),
        (("A", 161), ("C", 179)), (("A", 184), ("C", 190)), (("A", 116), ("C", 223)),
        (("A", 109), ("C", 282)), (("A", 108), ("C", 285)), (("A", 110), ("C", 286)),
    ],
    "rfd3_T100_m1": [
        (("A", 62),  ("C", 6)),   (("A", 27),  ("C", 8)),   (("A", 30),  ("C", 72)),
        (("A", 63),  ("C", 179)), (("A", 170), ("C", 190)), (("A", 66),  ("C", 223)),
        (("A", 137), ("C", 282)), (("A", 142), ("C", 285)), (("A", 143), ("C", 286)),
    ],
}
RFD3_CP_MAP = {
    "rfd3_cp_m0": [
        (("A", 110), ("C", 6)),   (("A", 109), ("C", 8)),   (("A", 52),  ("C", 72)),
        (("A", 86),  ("C", 179)), (("A", 40),  ("C", 190)), (("A", 84),  ("C", 223)),
        (("A", 114), ("C", 282)), (("A", 113), ("C", 285)), (("A", 115), ("C", 286)),
    ],
    "rfd3_cp_m1": [
        (("A", 145), ("C", 6)),   (("A", 141), ("C", 8)),   (("A", 119), ("C", 72)),
        (("A", 142), ("C", 179)), (("A", 100), ("C", 190)), (("A", 20),  ("C", 223)),
        (("A", 74),  ("C", 282)), (("A", 73),  ("C", 285)), (("A", 75),  ("C", 286)),
    ],
}


def get_scaffold(seq_id: str) -> str:
    if "_T100_m0_" in seq_id: return "rfd3_T100_m0"
    if "_T100_m1_" in seq_id: return "rfd3_T100_m1"
    if "_cp_m0_"  in seq_id: return "rfd3_cp_m0"
    if "_cp_m1_"  in seq_id: return "rfd3_cp_m1"
    return ""


def parse_ca(pdb_path: Path) -> dict:
    coords = {}
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            ch  = line[21]
            res = int(line[22:26])
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            coords[(ch, res)] = xyz
    return coords


def parse_hetatm(pdb_path: Path, resname: str, chain: str = None,
                 heavy_only: bool = True) -> list:
    atoms = []
    for line in pdb_path.read_text().splitlines():
        if not line.startswith("HETATM"):
            continue
        if line[17:20].strip() != resname:
            continue
        if chain is not None and line[21] != chain:
            continue
        element = line[76:78].strip() if len(line) >= 78 else ""
        if heavy_only and element.upper() == "H":
            continue
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        atoms.append((element, xyz))
    return atoms


def ligand_rmsd_matched(pred_atoms: list, ref_atoms: list):
    from collections import defaultdict
    pred_by = defaultdict(list)
    ref_by  = defaultdict(list)
    for elem, xyz in pred_atoms:
        pred_by[elem.upper()].append(xyz)
    for elem, xyz in ref_atoms:
        ref_by[elem.upper()].append(xyz)
    sq_diffs = []
    for elem, pts in pred_by.items():
        if not ref_by.get(elem):
            continue
        ref_arr = np.array(ref_by[elem])
        for p in pts:
            sq_diffs.append(float(np.linalg.norm(ref_arr - p, axis=1).min() ** 2))
    if not sq_diffs:
        return float("nan"), "no element matches"
    return float(np.sqrt(sum(sq_diffs) / len(sq_diffs))), \
           f"n={len(pred_atoms)} pred / {len(ref_atoms)} ref heavy"


def kabsch(P: np.ndarray, Q: np.ndarray):
    p0, q0 = P.mean(0), Q.mean(0)
    P_, Q_ = P - p0, Q - q0
    H = P_.T @ Q_
    U, S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = q0 - R @ p0
    diff = (P_ @ R.T) - Q_
    rmsd = float(np.sqrt((diff ** 2).sum() / len(P)))
    return R, t, rmsd


def apply_transform(coords, R, t):
    return (R @ coords.T).T + t


def analyse(seq_id: str, chai_pdb: Path, ref_pdb: Path, cat_map: list) -> dict:
    ref_ca  = parse_ca(ref_pdb)
    pred_ca = parse_ca(chai_pdb)

    pred_pts, ref_pts, missing = [], [], []
    for (dc, dr), (rc, rr) in cat_map:
        if (dc, dr) in pred_ca and (rc, rr) in ref_ca:
            pred_pts.append(pred_ca[(dc, dr)])
            ref_pts.append(ref_ca[(rc, rr)])
        else:
            missing.append(f"{dc}{dr}")

    if len(pred_pts) < 4:
        return {"seq_id": seq_id, "ca_rmsd": None, "lig_rmsd": None,
                "n_ca": len(pred_pts), "note": "insufficient Cα: " + ",".join(missing)}

    R, t, ca_rmsd = kabsch(np.array(pred_pts), np.array(ref_pts))

    pred_lig = parse_hetatm(chai_pdb, "LIG", "B")
    ref_lig  = parse_hetatm(ref_pdb,  "HVS", "C")

    if not pred_lig or not ref_lig:
        lig_rmsd, lig_note = None, "ligand atoms not found"
    else:
        pred_lig_t = [(e, apply_transform(xyz.reshape(1, 3), R, t).squeeze())
                      for e, xyz in pred_lig]
        lig_rmsd, lig_note = ligand_rmsd_matched(pred_lig_t, ref_lig)

    return {
        "seq_id":   seq_id,
        "ca_rmsd":  round(ca_rmsd, 2),
        "lig_rmsd": round(lig_rmsd, 2) if lig_rmsd is not None else None,
        "n_ca":     len(pred_pts),
        "note":     lig_note,
        "missing":  missing,
    }


def main():
    pdb_files = sorted(PRED_DIR.glob("*.pdb"))
    if not pdb_files:
        print(f"No PDB files in {PRED_DIR}. Run Chai-1 first.")
        sys.exit(1)

    results = []
    for pdb in pdb_files:
        seq_id   = pdb.stem
        scaffold = get_scaffold(seq_id)

        if scaffold in RFD3_T100_MAP:
            ref_pdb = REF_T100
            cat_map = RFD3_T100_MAP[scaffold]
        elif scaffold in RFD3_CP_MAP:
            ref_pdb = REF_CP
            cat_map = RFD3_CP_MAP[scaffold]
        else:
            print(f"  [SKIP] {seq_id}: unknown scaffold '{scaffold}'")
            continue

        r = analyse(seq_id, pdb, ref_pdb, cat_map)
        results.append(r)
        ca  = r["ca_rmsd"]
        lig = r["lig_rmsd"]
        ok_ca  = "✓" if ca  is not None and ca  < 2.0 else ""
        ok_lig = "✓" if lig is not None and lig < 2.0 else ""
        print(f"  {seq_id}: Cα={ca} Å{ok_ca}  Lig={lig} Å{ok_lig}")

    (OUT_DIR / "rmsd_results.json").write_text(json.dumps(results, indent=2))
    fieldnames = ["seq_id", "ca_rmsd", "lig_rmsd", "n_ca", "note", "missing"]
    with open(OUT_DIR / "rmsd_results.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        w.writerows(results)

    print(f"\nRMSD results → {OUT_DIR}/rmsd_results.json + rmsd_results.csv")
    print(f"Total: {len(results)} designs processed")


if __name__ == "__main__":
    main()
