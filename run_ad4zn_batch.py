#!/usr/bin/env python3
"""
AD4Zn batch pipeline for 32 6E6I designs (16 T100 + 16 cp).

For each Chai-1 predicted structure:
  1. Kabsch-superpose the 9 catalytic Cα atoms onto the reference (same as compute_rmsd_chai1.py).
  2. Inverse-transform reference Zn + 2 Zd dummy atoms into the design's coordinate frame.
  3. Prepare receptor PDBQT with Gasteiger charges (obabel) + Zn/Zd atoms.
  4. Run autogrid4 to generate AD4 grid maps centred on the transformed Zn position.
  5. (Optional) Run Vina --scoring ad4.

Output layout:
  pipeline_outputs/vina_docking_ad4zn/<design_id>/
      receptor_ad4zn.pdb      protein ATOM + ZN + DUM HETATM
      receptor_ad4zn.pdbqt    PDBQT with Gasteiger charges
      receptor_ad4zn.gpf      AutoGrid4 parameter file
      receptor_ad4zn.glg      AutoGrid4 log
      receptor_ad4zn.*.map    7 grid maps
      docked_ad4zn.pdbqt      Vina docked poses  (only with --dock flag)

Usage:
    python run_ad4zn_batch.py           # prep + autogrid4 only
    python run_ad4zn_batch.py --dock    # prep + autogrid4 + Vina
    python run_ad4zn_batch.py --dock --exhaustiveness 8  # faster for testing
"""

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

# ── Paths ─────────────────────────────────────────────────────────────────────
REPO       = Path(__file__).resolve().parent
OUT_BASE   = REPO / "pipeline_outputs" / "vina_docking_ad4zn"
REF_T100   = REPO / "6E6I_chainC_final_clean.pdb"
REF_CP     = REPO / "pipeline_outputs" / "6E6I_chainC_crossprotomer.pdb"
PRED_T100  = REPO / "pipeline_outputs" / "chai1_predictions_t100"
PRED_CP    = REPO / "pipeline_outputs" / "chai1_predictions_crossprotomer"
LIGAND_PDBQT = REPO / "pipeline_outputs" / "hvs_chainC_crystal.pdbqt"
PARAMDAT   = REPO / "pipeline_outputs" / "AD4.1_bound_Zd.dat"

OBABEL   = "/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/openbabel/3.1.1/bin/obabel"
AUTOGRID = "/global/home/hpc4763/bin/autogrid_install/bin/autogrid4"
VINA     = "/global/home/hpc4763/bin/vina_1.2.7"

# ── Reference Zn + Zd positions (6E6I Chain C crystal) ────────────────────────
ZN_REF  = np.array([60.819, 82.950, -29.158])
ZD1_REF = np.array([59.444, 82.066, -30.395])   # carboxylate O direction (equatorial)
ZD2_REF = np.array([59.368, 84.397, -29.215])   # carbonyl    O direction (axial)

# ── Grid parameters ────────────────────────────────────────────────────────────
BOX_NPTS  = 40
BOX_SPACE = 0.600   # Å → 24 Å side

# ── Catalytic residue maps (same as compute_rmsd_chai1.py) ────────────────────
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

# ── AD4 atom-type mapping ──────────────────────────────────────────────────────
ELEM_TO_AD4 = {
    "C": "C",  "N": "NA", "O": "OA", "S": "SA",
    "H": "HD", "P": "P",  "F": "F",  "Cl": "Cl",
    "Zn": "Zn", "ZN": "Zn", "D": "Zd",
}


# ── PDB helpers ───────────────────────────────────────────────────────────────

def parse_ca(pdb_path):
    coords = {}
    for line in Path(pdb_path).read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            ch  = line[21]
            res = int(line[22:26])
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            coords[(ch, res)] = xyz
    return coords


# ── Kabsch ────────────────────────────────────────────────────────────────────

def kabsch(P, Q):
    """R, t that maps P → Q:  R @ P + t ≈ Q"""
    p0, q0 = P.mean(0), Q.mean(0)
    H = (P - p0).T @ (Q - q0)
    U, S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = q0 - R @ p0
    return R, t


def inverse_transform(xyz_ref, R, t):
    """Map a reference-frame coordinate back to predicted frame."""
    # Forward: R @ x_pred + t = x_ref  →  x_pred = R.T @ (x_ref - t)
    return R.T @ (xyz_ref - t)


# ── PDBQT helpers ─────────────────────────────────────────────────────────────

def parse_element(line):
    elem = line[76:78].strip() if len(line) >= 78 else ""
    if not elem:
        name = line[12:16].strip().lstrip("0123456789")
        elem = name[:1] if name else "C"
    return elem.capitalize()


def atom_key(line):
    return (line[21:22], line[22:26].strip(), line[12:16].strip())


def pdbqt_line(raw, charge, ad4_type):
    base = raw[:66].ljust(66)
    return f"{base}    {charge:6.3f} {ad4_type:<2s}"


def obabel_receptor_pdbqt(protein_pdb_lines, tmp_pdbqt_path):
    """
    Run obabel with -h (add H) and Gasteiger charges on protein ATOM lines.
    Writes a full receptor PDBQT to tmp_pdbqt_path.
    Returns True on success.
    """
    with tempfile.NamedTemporaryFile(suffix=".pdb", mode="w", delete=False) as fp:
        fp.write("\n".join(protein_pdb_lines) + "\nEND\n")
        tmp_in = fp.name

    r = subprocess.run(
        [OBABEL, tmp_in, "-opdbqt", "-xr", "-h",
         "--partialcharge", "gasteiger", "-O", tmp_pdbqt_path],
        capture_output=True, text=True,
    )
    if r.returncode != 0:
        print(f"  [obabel WARNING] {r.stderr[:200]}")
        return False
    return True


# ── Per-design receptor preparation ───────────────────────────────────────────

def hetatm_line(serial, atom_name, resname, chain, resseq, x, y, z, elem):
    """Write a minimal HETATM line (standard PDB format, 80 cols)."""
    return (
        f"HETATM{serial:5d} {atom_name:<4s} {resname:<3s} {chain}{resseq:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2s}  "
    )


def prepare_receptor(design_id, chai_pdb, ref_pdb, cat_map, out_dir):
    """
    Build receptor PDBQT + autogrid4 maps for one design.
    Returns (Zn_pred, success: bool).
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    pdb_path = Path(chai_pdb)

    # ── 1. Kabsch to get R, t (predicted → reference) ─────────────────────────
    ref_ca  = parse_ca(ref_pdb)
    pred_ca = parse_ca(pdb_path)

    pred_pts, ref_pts = [], []
    for (dc, dr), (rc, rr) in cat_map:
        if (dc, dr) in pred_ca and (rc, rr) in ref_ca:
            pred_pts.append(pred_ca[(dc, dr)])
            ref_pts.append(ref_ca[(rc, rr)])

    if len(pred_pts) < 4:
        print(f"  [SKIP] {design_id}: only {len(pred_pts)} catalytic Cα matched")
        return None, False

    R, t = kabsch(np.array(pred_pts), np.array(ref_pts))

    # ── 2. Transform Zn + Zd into design frame ────────────────────────────────
    Zn_pred  = inverse_transform(ZN_REF,  R, t)
    Zd1_pred = inverse_transform(ZD1_REF, R, t)
    Zd2_pred = inverse_transform(ZD2_REF, R, t)

    # ── 3. Build receptor PDBQT (obabel protonates + Gasteiger charges) ───────
    pdb_lines = pdb_path.read_text().splitlines()
    protein_lines = [l for l in pdb_lines if l.startswith("ATOM")]

    # Find a safe starting serial for the new HETATM records
    serials = [int(l[6:11]) for l in protein_lines if l[6:11].strip().isdigit()]
    next_ser = max(serials) + 1 if serials else 9999

    zn_line  = hetatm_line(next_ser,     "ZN  ", "ZN ", "C", 400,
                            *Zn_pred,  "ZN")
    zd1_line = hetatm_line(next_ser + 1, "DU1 ", "DUM", "C", 998,
                            *Zd1_pred, "D ")
    zd2_line = hetatm_line(next_ser + 2, "DU2 ", "DUM", "C", 999,
                            *Zd2_pred, "D ")

    rec_pdb = out_dir / "receptor_ad4zn.pdb"
    rec_pdb.write_text(
        "\n".join(protein_lines + [zn_line, zd1_line, zd2_line]) + "\n"
    )

    # obabel: add H atoms + Gasteiger charges → protein PDBQT
    tmp_protein_pdbqt = str(out_dir / "_protein_obabel.pdbqt")
    ok = obabel_receptor_pdbqt(protein_lines, tmp_protein_pdbqt)
    if not ok:
        print(f"  [obabel FAILED] {design_id}")
        return Zn_pred, False

    protein_pdbqt_lines = [
        l for l in Path(tmp_protein_pdbqt).read_text().splitlines()
        if l.startswith(("ATOM", "HETATM", "REMARK", "TER", "ROOT", "BRANCH",
                          "ENDBRANCH", "ENDROOT", "TORSDOF"))
        and not l.startswith(("ROOT", "BRANCH", "ENDBRANCH", "ENDROOT", "TORSDOF"))
    ]

    # ── 5. Write final receptor PDBQT = obabel protein + Zn + Zd ─────────────
    records = [
        f"REMARK  AD4Zn receptor for {design_id}",
        f"REMARK  Zn at ({Zn_pred[0]:.3f}, {Zn_pred[1]:.3f}, {Zn_pred[2]:.3f}) [predicted frame]",
    ] + protein_pdbqt_lines
    # ZN (charge +2 formal, type Zn)
    records.append(pdbqt_line(zn_line,  2.0, "Zn"))
    # Zd dummies (charge 0, type Zd)
    records.append(pdbqt_line(zd1_line, 0.0, "Zd"))
    records.append(pdbqt_line(zd2_line, 0.0, "Zd"))

    rec_pdbqt = out_dir / "receptor_ad4zn.pdbqt"
    rec_pdbqt.write_text("\n".join(records) + "\n")

    # ── 6. Write GPF ──────────────────────────────────────────────────────────
    # Read receptor atom types dynamically from the PDBQT we just wrote
    rec_types_seen = set()
    for l in records:
        if l.startswith(("ATOM", "HETATM")) and len(l) >= 79:
            t = l[77:79].strip()
            if t:
                rec_types_seen.add(t)
    rec_types_str = " ".join(sorted(rec_types_seen))

    # Ligand types: determine which maps we can generate (must be subset of receptor types
    # for the interaction potential, plus OA/C/A/HD which use generic maps)
    LIG_TYPES = ["C", "A", "OA", "HD", "Zd"]
    # Only keep ligand types that are supported (OA always OK; Zd needs Zd in receptor)
    lig_types_str = " ".join(LIG_TYPES)

    cx, cy, cz = Zn_pred
    prefix = "receptor_ad4zn"
    gpf_lines = [
        f"npts {BOX_NPTS} {BOX_NPTS} {BOX_NPTS}",
        f"parameter_file {PARAMDAT}",
        f"gridfld {prefix}.maps.fld",
        f"spacing {BOX_SPACE:.3f}",
        f"receptor_types {rec_types_str}",
        f"ligand_types {lig_types_str}",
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

    # ── 7. Run autogrid4 ──────────────────────────────────────────────────────
    glg_path = out_dir / f"{prefix}.glg"
    r = subprocess.run(
        [AUTOGRID, "-p", str(gpf_path), "-l", str(glg_path)],
        cwd=str(out_dir), capture_output=True, text=True,
    )
    if r.returncode != 0:
        err = (r.stdout + r.stderr)[-300:]
        print(f"  [autogrid4 ERROR] {design_id}:\n  {err}")
        return Zn_pred, False

    n_maps = len(list(out_dir.glob(f"{prefix}.*.map")))
    n_atom_pdbqt = sum(1 for l in protein_pdbqt_lines if l.startswith("ATOM"))
    print(f"  ✓ {design_id}: Zn=({cx:.2f},{cy:.2f},{cz:.2f}), {n_maps} maps, "
          f"{n_atom_pdbqt} receptor atoms (with H)")
    return Zn_pred, True


# ── Vina docking ──────────────────────────────────────────────────────────────

def run_vina(design_id, out_dir, exhaustiveness=32):
    maps_prefix = str(out_dir / "receptor_ad4zn")
    out_pdbqt   = out_dir / "docked_ad4zn.pdbqt"

    r = subprocess.run(
        [VINA,
         "--maps", maps_prefix,
         "--ligand", str(LIGAND_PDBQT),
         "--scoring", "ad4",
         "--exhaustiveness", str(exhaustiveness),
         "--num_modes", "9",
         "--out", str(out_pdbqt)],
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
        print(f"  [Vina ERROR] {design_id}: {r.stderr[-200:]}")
        return None

    print(f"  ✓ Vina {design_id}: best mode = {score} kcal/mol")
    return score


# ── Main ──────────────────────────────────────────────────────────────────────

def build_design_list():
    designs = []
    # T100
    for pdb in sorted(PRED_T100.glob("*.pdb")):
        seq_id   = pdb.stem
        scaffold = "d0" if "_d0_" in seq_id else "d1"
        designs.append({
            "id": seq_id, "pdb": pdb,
            "ref": REF_T100, "cat_map": T100_MAP[scaffold],
        })
    # Crossprotomer
    for pdb in sorted(PRED_CP.glob("*.pdb")):
        seq_id   = pdb.stem
        scaffold = "cp_d0" if "_cp_d0_" in seq_id else "cp_d1"
        designs.append({
            "id": seq_id, "pdb": pdb,
            "ref": REF_CP, "cat_map": CP_MAP[scaffold],
        })
    return designs


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dock", action="store_true",
                        help="Also run Vina docking after grid map preparation")
    parser.add_argument("--exhaustiveness", type=int, default=32)
    parser.add_argument("--only", nargs="+", metavar="ID",
                        help="Process only these design IDs (substring match)")
    args = parser.parse_args()

    OUT_BASE.mkdir(parents=True, exist_ok=True)
    designs = build_design_list()
    if args.only:
        designs = [d for d in designs
                   if any(s in d["id"] for s in args.only)]

    print(f"Processing {len(designs)} designs → {OUT_BASE}")
    print(f"Dock: {args.dock} (exhaustiveness={args.exhaustiveness})\n")

    results = {}
    for d in designs:
        sid = d["id"]
        out_dir = OUT_BASE / sid
        print(f"[{sid}]")
        Zn_pred, ok = prepare_receptor(
            sid, d["pdb"], d["ref"], d["cat_map"], out_dir
        )
        if not ok:
            results[sid] = {"status": "grid_failed"}
            continue

        vina_score = None
        if args.dock:
            vina_score = run_vina(sid, out_dir, args.exhaustiveness)

        results[sid] = {
            "status":     "ok",
            "Zn_pred":    Zn_pred.tolist() if Zn_pred is not None else None,
            "vina_ad4zn": vina_score,
        }

    # Save summary
    summary_path = OUT_BASE / "ad4zn_summary.json"
    with open(summary_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSummary written → {summary_path}")


if __name__ == "__main__":
    main()
