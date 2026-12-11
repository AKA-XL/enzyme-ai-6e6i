#!/usr/bin/env python3
"""
Active-site Cα RMSD + ligand heavy-atom RMSD for Chai-1 holo predictions.

For each Chai-1 PDB:
  1. Kabsch-superpose the 9 catalytic Cα atoms (Chain A) onto the reference.
  2. Report the active-site Cα RMSD.
  3. Apply the same rotation/translation to the Chai-1 ligand (Chain B LIG).
  4. Report the ligand heavy-atom RMSD vs. reference HVS.

Reference files
---------------
T100 (d0, d1):
    6E6I_chainC_final_clean.pdb  — Chain C protein + HVS C:401 (17 atoms)
    Already on the cluster; covers all T100 catalytic residue mappings.

Crossprotomer (cp_d0, cp_d1):
    Requires the FULL 6E6I PDB (all chains) because the cp binding site
    spans Chain C AND another chain (B or D).
    *** Transfer the full PDB and fill in CP_MAP below before running. ***

Usage
-----
    python compute_rmsd_chai1.py [t100|crossprotomer|all]
"""
import sys
import numpy as np
from pathlib import Path

# ── Paths ──────────────────────────────────────────────────────────────────
REPO     = Path(__file__).resolve().parent
REF_T100 = REPO / "6E6I_chainC_final_clean.pdb"

# Crossprotomer reference: Chain C (6-286) + Chain B residue 234 + Chain D residue 29.
# HVS ligand is at C:401. This is the file used during the RFdiffusion2 cp run.
REF_CP = REPO / "pipeline_outputs/6E6I_chainC_crossprotomer.pdb"

PRED_DIRS = {
    "t100":          REPO / "pipeline_outputs/chai1_predictions_t100",
    "crossprotomer": REPO / "pipeline_outputs/chai1_predictions_crossprotomer",
}

# ── Catalytic Cα residue mappings ─────────────────────────────────────────
# Each entry: (design_chain, design_resnum) → (ref_chain, ref_resnum)
# Derived from TRB con_hal_pdb_idx / con_ref_pdb_idx (same as ESMFold run).

# T100 designs — reference is Chain C of 6E6I_chainC_final_clean.pdb
T100_MAP = {
    "d0": [
        (("A", 10),  ("C", 6)),   (("A", 36),  ("C", 8)),   (("A", 69),  ("C", 72)),
        (("A", 141), ("C", 179)), (("A", 62),  ("C", 190)), (("A", 188), ("C", 223)),
        (("A", 11),  ("C", 282)), (("A", 214), ("C", 285)), (("A", 215), ("C", 286)),
    ],
    "d1": [
        (("A", 55),  ("C", 6)),   (("A", 236), ("C", 8)),   (("A", 122), ("C", 72)),
        (("A", 28),  ("C", 179)), (("A", 226), ("C", 190)), (("A", 58),  ("C", 223)),
        (("A", 21),  ("C", 282)), (("A", 82),  ("C", 285)), (("A", 83),  ("C", 286)),
    ],
}

# Cross-protomer designs — derived by Kabsch-optimal assignment of LigandMPNN-fixed
# catalytic residues to the 11-position reference (Chain C 9-residues + B:234 + D:29).
# The crossprotomer binding site spans two 6E6I protomers, adding ARG(B:234) and HIS(D:29)
# to the 9 Chain C active-site residues. Only the 9 Chain C pairs are used for Cα RMSD
# to keep cp results comparable to T100.
#
# cp_d0 extra crossprotomer contacts (excluded here): A:135(ARG)→B:234, A:140(HIS)→D:29
# cp_d1 extra crossprotomer contacts (excluded here): A:128(ARG)→B:234, A:164(HIS)→D:29
CP_MAP = {
    "cp_d0": [
        (("A", 6),   ("C", 6)),   (("A", 10),  ("C", 8)),   (("A", 11),  ("C", 72)),
        (("A", 69),  ("C", 179)), (("A", 103), ("C", 190)), (("A", 133), ("C", 223)),
        (("A", 199), ("C", 286)), (("A", 201), ("C", 285)), (("A", 219), ("C", 282)),
    ],
    "cp_d1": [
        (("A", 6),   ("C", 223)), (("A", 7),   ("C", 6)),   (("A", 8),   ("C", 282)),
        (("A", 11),  ("C", 8)),   (("A", 36),  ("C", 179)), (("A", 106), ("C", 72)),
        (("A", 124), ("C", 190)), (("A", 156), ("C", 285)), (("A", 157), ("C", 286)),
    ],
}


# ── PDB parsers ────────────────────────────────────────────────────────────

def parse_ca(pdb_path: Path) -> dict:
    """Return {(chain, resnum): np.array(xyz)} for all Cα atoms."""
    coords = {}
    for line in Path(pdb_path).read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            ch  = line[21]
            res = int(line[22:26])
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            coords[(ch, res)] = xyz
    return coords


def parse_hetatm(pdb_path: Path, resname: str, chain: str = None,
                 heavy_only: bool = True) -> list[tuple[str, np.ndarray]]:
    """
    Return list of (element, xyz) for HETATM atoms matching resname.
    heavy_only=True skips hydrogen atoms (element column == 'H').
    Optionally filter by chain.
    """
    atoms = []
    for line in Path(pdb_path).read_text().splitlines():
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


def ligand_rmsd_matched(pred_atoms: list, ref_atoms: list) -> tuple[float, str]:
    """
    Compute ligand RMSD by matching atoms of the same element via nearest-neighbour.
    pred_atoms and ref_atoms are lists of (element, xyz).
    Returns (rmsd_value, note_string).
    """
    # Group by element
    from collections import defaultdict
    pred_by_elem: dict[str, list] = defaultdict(list)
    ref_by_elem:  dict[str, list] = defaultdict(list)
    for elem, xyz in pred_atoms:
        pred_by_elem[elem.upper()].append(xyz)
    for elem, xyz in ref_atoms:
        ref_by_elem[elem.upper()].append(xyz)

    sq_diffs = []
    for elem in pred_by_elem:
        pred_pts = pred_by_elem[elem]
        ref_pts  = ref_by_elem.get(elem, [])
        if not ref_pts:
            continue
        ref_arr = np.array(ref_pts)
        for p in pred_pts:
            # Nearest-neighbour in reference for this element type
            dists = np.linalg.norm(ref_arr - p, axis=1)
            sq_diffs.append(float(dists.min() ** 2))

    if not sq_diffs:
        return float("nan"), "no element matches found"
    rms = float(np.sqrt(sum(sq_diffs) / len(sq_diffs)))
    n_pred = len(pred_atoms)
    n_ref  = len(ref_atoms)
    note = f"n={n_pred} pred / {n_ref} ref heavy atoms (element-matched NN)"
    return rms, note


# ── Kabsch superposition ───────────────────────────────────────────────────

def kabsch(P: np.ndarray, Q: np.ndarray):
    """
    Optimal rotation R and translation t that maps P onto Q.
    Returns R, t, rmsd.
    P and Q are (N, 3) arrays.
    """
    p0, q0 = P.mean(0), Q.mean(0)
    P_, Q_ = P - p0, Q - q0
    H  = P_.T @ Q_
    U, S, Vt = np.linalg.svd(H)
    d  = np.linalg.det(Vt.T @ U.T)
    D  = np.diag([1.0, 1.0, d])
    R  = Vt.T @ D @ U.T
    t  = q0 - R @ p0
    diff = (P_ @ R.T) - Q_
    rmsd = float(np.sqrt((diff ** 2).sum() / len(P)))
    return R, t, rmsd


def apply_transform(coords: np.ndarray, R: np.ndarray, t: np.ndarray) -> np.ndarray:
    """Apply rotation R and translation t to a set of coordinates."""
    return (R @ coords.T).T + t


def rmsd(A: np.ndarray, B: np.ndarray) -> float:
    diff = A - B
    return float(np.sqrt((diff ** 2).sum() / len(A)))


# ── Per-structure analysis ─────────────────────────────────────────────────

def analyse(seq_id: str, chai_pdb: Path, ref_pdb: Path, cat_map: list,
            ref_lig_resname: str = "HVS", ref_lig_chain: str = "C",
            pred_lig_resname: str = "LIG", pred_lig_chain: str = "B") -> dict:
    """
    Compute active-site Cα RMSD and ligand RMSD for one Chai-1 prediction.
    """
    ref_ca   = parse_ca(ref_pdb)
    pred_ca  = parse_ca(chai_pdb)

    # ── Build paired Cα point sets ─────────────────────────────────────────
    pred_pts, ref_pts, missing = [], [], []
    for (dc, dr), (rc, rr) in cat_map:
        if (dc, dr) in pred_ca and (rc, rr) in ref_ca:
            pred_pts.append(pred_ca[(dc, dr)])
            ref_pts.append(ref_ca[(rc, rr)])
        else:
            missing.append(f"{dc}{dr}")

    if len(pred_pts) < 4:
        return {"seq_id": seq_id, "ca_rmsd": float("nan"),
                "lig_rmsd": float("nan"),
                "note": "insufficient catalytic Cα: missing " + ",".join(missing)}

    P = np.array(pred_pts)
    Q = np.array(ref_pts)

    R, t, ca_rmsd = kabsch(P, Q)

    # ── Ligand RMSD ────────────────────────────────────────────────────────
    pred_lig = parse_hetatm(chai_pdb, pred_lig_resname, pred_lig_chain)
    ref_lig  = parse_hetatm(ref_pdb,  ref_lig_resname,  ref_lig_chain)

    if not pred_lig or not ref_lig:
        lig_rmsd_val = float("nan")
        lig_note = "ligand atoms not found"
    else:
        # Apply protein superposition to predicted ligand, then element-matched RMSD
        pred_lig_t = [(e, apply_transform(xyz.reshape(1, 3), R, t).squeeze())
                      for e, xyz in pred_lig]
        lig_rmsd_val, lig_note = ligand_rmsd_matched(pred_lig_t, ref_lig)

    return {
        "seq_id":   seq_id,
        "ca_rmsd":  round(ca_rmsd,  2),
        "lig_rmsd": round(lig_rmsd_val, 2),
        "n_ca":     len(pred_pts),
        "note":     lig_note,
        "missing":  missing,
    }


# ── Main ───────────────────────────────────────────────────────────────────

def run_set(run_key: str):
    pred_dir = PRED_DIRS[run_key]
    pdb_files = sorted(pred_dir.glob("*.pdb"))

    if run_key == "t100":
        ref_pdb = REF_T100
        name_map = T100_MAP
    else:
        if not REF_CP.exists():
            print(f"\n[crossprotomer] SKIPPED — {REF_CP} not found.")
            return []
        if not any(CP_MAP.values()):
            print("\n[crossprotomer] SKIPPED — CP_MAP is not populated yet.")
            print("  Reference file is ready: 6E6I_chainC_crossprotomer.pdb")
            print("  Still needed: TRB files from local RFdiffusion2 cp run to")
            print("  determine which design residues map to Chain B:234 and D:29.")
            return []
        ref_pdb  = REF_CP
        name_map = CP_MAP

    results = []
    for pdb in pdb_files:
        seq_id = pdb.stem
        if run_key == "t100":
            scaffold = "d0" if "_d0_" in seq_id else "d1"
        else:
            scaffold = "cp_d0" if "_cp_d0_" in seq_id else "cp_d1"

        cat_map = name_map.get(scaffold, [])
        if not cat_map:
            results.append({"seq_id": seq_id, "ca_rmsd": float("nan"),
                            "lig_rmsd": float("nan"),
                            "note": f"no MAP entry for scaffold '{scaffold}'"})
            continue

        result = analyse(seq_id, pdb, ref_pdb, cat_map)
        results.append(result)

    return results


def print_table(results: list, title: str):
    print(f"\n{'═'*72}")
    print(f" {title}")
    print(f" Reference: active-site Cα + ligand heavy-atom RMSD after Kabsch superposition")
    print(f"{'═'*72}")
    print(f"{'Seq ID':<26} {'Cα RMSD (Å)':<14} {'Lig RMSD (Å)':<14} {'Note'}")
    print(f"{'─'*72}")
    for r in sorted(results, key=lambda x: x.get("ca_rmsd") or 999):
        ca   = r.get("ca_rmsd",  float("nan"))
        lig  = r.get("lig_rmsd", float("nan"))
        note = r.get("note", "")
        ca_flag  = "  ✓" if not np.isnan(ca)  and ca  < 2.0 else ""
        lig_flag = "  ✓" if not np.isnan(lig) and lig < 2.0 else ""
        ca_str  = f"{ca:.2f}{ca_flag}"  if not np.isnan(ca)  else "n/a"
        lig_str = f"{lig:.2f}{lig_flag}" if not np.isnan(lig) else "n/a"
        print(f"{r['seq_id']:<26} {ca_str:<14} {lig_str:<14} {note}")


def main():
    run_key = sys.argv[1] if len(sys.argv) > 1 else "t100"
    keys = ["t100", "crossprotomer"] if run_key == "all" else [run_key]

    all_results = {}
    for k in keys:
        results = run_set(k)
        if results:
            all_results[k] = results
            print_table(results, f"Chai-1 {k.upper()} — active-site Cα + ligand RMSD")

    print()


if __name__ == "__main__":
    main()
