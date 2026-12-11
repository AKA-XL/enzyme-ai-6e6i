#!/usr/bin/env python3
"""
AD4Zn batch pipeline for 32 RFD3 designs.
Adapted from /global/home/hpc4763/RFdiffusion2/run_ad4zn_batch.py.

Same parameters as RFD2 run:
  BOX_NPTS=40, BOX_SPACE=0.600 Å
  Kabsch superposition of 9 catalytic Cα (Chain C reference pairs)
  Inverse-transform reference Zn + 2 Zd dummy atoms into design frame

Outputs:
  RFdiffusion3/pipeline_outputs/vina_docking_ad4zn/{seq_id}/
      receptor_ad4zn.pdb, receptor_ad4zn.pdbqt, *.map, *.gpf, *.glg

Usage:
    python3 step7_run_ad4zn.py [--dock] [--exhaustiveness 32]
    python3 step7_run_ad4zn.py --dock
"""
import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

RFD3_DIR  = Path(__file__).resolve().parent
REPO      = RFD3_DIR.parent
PRED_DIR  = RFD3_DIR / "chai1_predictions"
OUT_BASE  = RFD3_DIR / "pipeline_outputs" / "vina_docking_ad4zn"
REF_T100  = REPO / "6E6I_chainC_final_clean.pdb"
REF_CP    = REPO / "pipeline_outputs" / "6E6I_chainC_crossprotomer.pdb"
LIGAND_PDBQT = REPO / "pipeline_outputs" / "hvs_chainC_crystal.pdbqt"
PARAMDAT  = REPO / "pipeline_outputs" / "AD4.1_bound_Zd.dat"

OBABEL   = "/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/openbabel/3.1.1/bin/obabel"
AUTOGRID = "/global/home/hpc4763/bin/autogrid_install/bin/autogrid4"
VINA_BIN = "/global/home/hpc4763/bin/vina_1.2.7"

# Reference Zn + dummy atom positions (6E6I Chain C crystal)
ZN_REF  = np.array([60.819, 82.950, -29.158])
ZD1_REF = np.array([59.444, 82.066, -30.395])
ZD2_REF = np.array([59.368, 84.397, -29.215])

BOX_NPTS  = 40
BOX_SPACE = 0.600

# Catalytic maps (same 9 Chain C pairs as RMSD script for Kabsch superposition)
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


def get_scaffold(seq_id):
    if "_T100_m0_" in seq_id: return "rfd3_T100_m0"
    if "_T100_m1_" in seq_id: return "rfd3_T100_m1"
    if "_cp_m0_"  in seq_id: return "rfd3_cp_m0"
    if "_cp_m1_"  in seq_id: return "rfd3_cp_m1"
    return ""


def parse_ca(pdb_path):
    coords = {}
    for line in Path(pdb_path).read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            ch  = line[21]
            res = int(line[22:26])
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            coords[(ch, res)] = xyz
    return coords


def kabsch(P, Q):
    p0, q0 = P.mean(0), Q.mean(0)
    H = (P - p0).T @ (Q - q0)
    U, S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = q0 - R @ p0
    return R, t


def inverse_transform(xyz_ref, R, t):
    return R.T @ (xyz_ref - t)


def hetatm_line(serial, atom_name, resname, chain, resseq, x, y, z, elem):
    return (f"HETATM{serial:5d} {atom_name:<4s} {resname:<3s} {chain}{resseq:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2s}  ")


def pdbqt_line(raw, charge, ad4_type):
    return f"{raw[:66].ljust(66)}    {charge:6.3f} {ad4_type:<2s}"


def obabel_receptor(protein_lines, out_pdbqt):
    with tempfile.NamedTemporaryFile(suffix=".pdb", mode="w", delete=False) as fp:
        fp.write("\n".join(protein_lines) + "\nEND\n")
        tmp_in = fp.name
    r = subprocess.run(
        [OBABEL, tmp_in, "-opdbqt", "-xr", "-h",
         "--partialcharge", "gasteiger", "-O", out_pdbqt],
        capture_output=True, text=True,
    )
    if r.returncode != 0:
        print(f"  [obabel WARNING] {r.stderr[:200]}")
        return False
    return True


def prepare_receptor(design_id, chai_pdb, ref_pdb, cat_map, out_dir):
    out_dir.mkdir(parents=True, exist_ok=True)
    pdb_path = Path(chai_pdb)

    ref_ca  = parse_ca(ref_pdb)
    pred_ca = parse_ca(pdb_path)
    pred_pts, ref_pts = [], []
    for (dc, dr), (rc, rr) in cat_map:
        if (dc, dr) in pred_ca and (rc, rr) in ref_ca:
            pred_pts.append(pred_ca[(dc, dr)])
            ref_pts.append(ref_ca[(rc, rr)])

    if len(pred_pts) < 4:
        print(f"  [SKIP] {design_id}: only {len(pred_pts)} Cα matched")
        return None, False

    R, t = kabsch(np.array(pred_pts), np.array(ref_pts))
    Zn_pred  = inverse_transform(ZN_REF,  R, t)
    Zd1_pred = inverse_transform(ZD1_REF, R, t)
    Zd2_pred = inverse_transform(ZD2_REF, R, t)

    pdb_lines = pdb_path.read_text().splitlines()
    protein_lines = [l for l in pdb_lines if l.startswith("ATOM")]
    serials = [int(l[6:11]) for l in protein_lines if l[6:11].strip().isdigit()]
    next_ser = max(serials) + 1 if serials else 9999

    zn_line  = hetatm_line(next_ser,     "ZN  ", "ZN ", "C", 400, *Zn_pred,  "ZN")
    zd1_line = hetatm_line(next_ser + 1, "DU1 ", "DUM", "C", 998, *Zd1_pred, "D ")
    zd2_line = hetatm_line(next_ser + 2, "DU2 ", "DUM", "C", 999, *Zd2_pred, "D ")

    rec_pdb = out_dir / "receptor_ad4zn.pdb"
    rec_pdb.write_text("\n".join(protein_lines + [zn_line, zd1_line, zd2_line]) + "\n")

    tmp_protein_pdbqt = str(out_dir / "_protein_obabel.pdbqt")
    ok = obabel_receptor(protein_lines, tmp_protein_pdbqt)
    if not ok:
        return Zn_pred, False

    protein_pdbqt_lines = [
        l for l in Path(tmp_protein_pdbqt).read_text().splitlines()
        if l.startswith(("ATOM", "HETATM", "REMARK", "TER"))
        and not l.startswith(("ROOT", "BRANCH", "ENDBRANCH", "ENDROOT", "TORSDOF"))
    ]

    records = [
        f"REMARK  AD4Zn receptor for {design_id}",
        f"REMARK  Zn at ({Zn_pred[0]:.3f}, {Zn_pred[1]:.3f}, {Zn_pred[2]:.3f})",
    ] + protein_pdbqt_lines
    records.append(pdbqt_line(zn_line,  2.0, "Zn"))
    records.append(pdbqt_line(zd1_line, 0.0, "Zd"))
    records.append(pdbqt_line(zd2_line, 0.0, "Zd"))

    rec_pdbqt = out_dir / "receptor_ad4zn.pdbqt"
    rec_pdbqt.write_text("\n".join(records) + "\n")

    # Read receptor atom types for GPF
    rec_types = set()
    for l in records:
        if l.startswith(("ATOM", "HETATM")) and len(l) >= 79:
            t = l[77:79].strip()
            if t:
                rec_types.add(t)

    LIG_TYPES = ["C", "A", "OA", "HD", "Zd"]
    cx, cy, cz = Zn_pred
    prefix = "receptor_ad4zn"
    gpf_lines = [
        f"npts {BOX_NPTS} {BOX_NPTS} {BOX_NPTS}",
        f"parameter_file {PARAMDAT}",
        f"gridfld {prefix}.maps.fld",
        f"spacing {BOX_SPACE:.3f}",
        f"receptor_types {' '.join(sorted(rec_types))}",
        f"ligand_types {' '.join(LIG_TYPES)}",
        f"receptor {rec_pdbqt}",
        f"gridcenter {cx:.3f} {cy:.3f} {cz:.3f}",
        "smooth 0.5",
    ]
    for lt in LIG_TYPES:
        gpf_lines.append(f"map {prefix}.{lt}.map")
    gpf_lines += [
        f"elecmap {prefix}.e.map",
        f"dsolvmap {prefix}.d.map",
        "dielectric -0.1465",
    ]
    gpf_path = out_dir / f"{prefix}.gpf"
    gpf_path.write_text("\n".join(gpf_lines) + "\n")

    glg_path = out_dir / f"{prefix}.glg"
    r = subprocess.run(
        [AUTOGRID, "-p", str(gpf_path), "-l", str(glg_path)],
        cwd=str(out_dir), capture_output=True, text=True,
    )
    if r.returncode != 0:
        print(f"  [autogrid4 ERROR] {(r.stdout + r.stderr)[-300:]}")
        return Zn_pred, False

    n_maps = len(list(out_dir.glob(f"{prefix}.*.map")))
    print(f"  ✓ {design_id}: Zn=({cx:.2f},{cy:.2f},{cz:.2f}), {n_maps} maps")
    return Zn_pred, True


def run_vina_ad4(design_id, out_dir, exhaustiveness=32):
    maps_prefix = str(out_dir / "receptor_ad4zn")
    out_pdbqt   = out_dir / "docked_ad4zn.pdbqt"
    r = subprocess.run(
        [VINA_BIN, "--maps", maps_prefix, "--ligand", str(LIGAND_PDBQT),
         "--scoring", "ad4", "--exhaustiveness", str(exhaustiveness),
         "--num_modes", "9", "--out", str(out_pdbqt)],
        capture_output=True, text=True,
    )
    score = None
    for line in r.stdout.splitlines():
        if line.strip().startswith("1 "):
            try:
                score = float(line.split()[1])
            except (IndexError, ValueError):
                pass
            break
    if r.returncode != 0:
        print(f"  [Vina ERROR] {r.stderr[-200:]}")
        return None
    print(f"  ✓ AD4Zn Vina {design_id}: {score} kcal/mol")
    return score


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dock", action="store_true")
    parser.add_argument("--exhaustiveness", type=int, default=32)
    parser.add_argument("--only", nargs="+", metavar="ID")
    args = parser.parse_args()

    pdb_files = sorted(PRED_DIR.glob("*.pdb"))
    if not pdb_files:
        print(f"No PDB files in {PRED_DIR}")
        sys.exit(1)

    if args.only:
        pdb_files = [p for p in pdb_files if any(s in p.stem for s in args.only)]

    OUT_BASE.mkdir(parents=True, exist_ok=True)
    print(f"Processing {len(pdb_files)} designs → {OUT_BASE}")

    results = {}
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
            print(f"\n[{seq_id}] SKIP — unknown scaffold")
            continue

        out_dir = OUT_BASE / seq_id
        print(f"\n[{seq_id}]")
        Zn_pred, ok = prepare_receptor(seq_id, pdb, ref_pdb, cat_map, out_dir)

        if not ok:
            results[seq_id] = {"status": "grid_failed"}
            continue

        vina_score = None
        if args.dock:
            vina_score = run_vina_ad4(seq_id, out_dir, args.exhaustiveness)

        results[seq_id] = {
            "status": "ok",
            "Zn_pred": Zn_pred.tolist() if Zn_pred is not None else None,
            "vina_ad4zn": vina_score,
        }

    summary_path = OUT_BASE / "ad4zn_summary.json"
    summary_path.write_text(json.dumps(results, indent=2))
    print(f"\nSummary → {summary_path}")


if __name__ == "__main__":
    main()
