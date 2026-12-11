#!/usr/bin/env python3
"""
Step 4: Vina and AD4Zn docking of nitrocefin against MBL crystal structures.

For each prepared receptor:
  - Standard Vina:  nitrocefin vs receptor_vina.pdbqt, box centered on ZN centroid
  - AD4Zn:          autogrid4 maps + vina --scoring ad4, box centered on ZN centroid

Box: 25 × 25 × 25 Å (accommodates nitrocefin MW~516)
exhaustiveness=16, num_modes=9

Outputs:
  data/docking/{variant}/vina_out.pdbqt       vina_log.txt
  data/docking/{variant}/ad4zn_maps/          (autogrid maps)
  data/docking/{variant}/docked_ad4zn.pdbqt
  data/docking/docking_summary.json

Usage:
    python3 step4_run_docking.py [--mode vina|ad4|both] [--only NDM-1 VIM-2 ...]
"""
import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

MBL_DIR  = Path(__file__).resolve().parent
KINETICS = MBL_DIR / "mbl_kinetics.csv"
DOCK_DIR = MBL_DIR / "data" / "docking"
LIG_DIR  = MBL_DIR / "data" / "ligand"

NITROCEFIN_PDBQT = LIG_DIR / "nitrocefin.pdbqt"
LIG_TYPES_FILE   = LIG_DIR / "nitrocefin_atom_types.txt"
PARAMDAT         = Path("/global/home/hpc4763/RFdiffusion2/pipeline_outputs/AD4.1_bound_Zd.dat")

OBABEL   = "/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/openbabel/3.1.1/bin/obabel"
VINA     = "/global/home/hpc4763/bin/vina_1.2.7"
AUTOGRID = "/global/home/hpc4763/bin/autogrid_install/bin/autogrid4"

BOX_SIZE       = 25
EXHAUSTIVENESS = 16
NUM_MODES      = 9


def load_zn_center(variant_dir: Path) -> list[float] | None:
    txt = variant_dir / "zn_center.txt"
    if not txt.exists():
        return None
    parts = txt.read_text().strip().split()
    return [float(p) for p in parts]


def parse_vina_score(vina_stdout: str) -> float | None:
    for line in vina_stdout.splitlines():
        if line.strip().startswith("1 "):
            try:
                return float(line.split()[1])
            except (IndexError, ValueError):
                pass
    return None


def run_vina(variant: str, variant_dir: Path) -> dict:
    receptor = variant_dir / "receptor_vina.pdbqt"
    if not receptor.exists():
        return {"vina_dg": None, "status": "no_receptor"}

    center = load_zn_center(variant_dir)
    if center is None:
        return {"vina_dg": None, "status": "no_zn_center"}

    cx, cy, cz = center
    out_pdbqt = variant_dir / "vina_out.pdbqt"
    log_path  = variant_dir / "vina_log.txt"

    r = subprocess.run(
        [VINA,
         "--receptor", str(receptor),
         "--ligand",   str(NITROCEFIN_PDBQT),
         "--center_x", f"{cx:.3f}",
         "--center_y", f"{cy:.3f}",
         "--center_z", f"{cz:.3f}",
         "--size_x",   str(BOX_SIZE),
         "--size_y",   str(BOX_SIZE),
         "--size_z",   str(BOX_SIZE),
         "--exhaustiveness", str(EXHAUSTIVENESS),
         "--num_modes", str(NUM_MODES),
         "--out", str(out_pdbqt)],
        capture_output=True, text=True,
    )
    log_path.write_text(r.stdout + r.stderr)
    score = parse_vina_score(r.stdout)
    if r.returncode != 0:
        print(f"    [Vina ERROR] {r.stderr[-200:]}")
        return {"vina_dg": score, "status": "vina_error"}
    print(f"    Vina best mode: {score} kcal/mol")
    return {"vina_dg": score, "status": "ok" if score else "parse_failed"}


def build_gpf(variant: str, variant_dir: Path, maps_dir: Path,
              center: list[float], lig_types: list[str]) -> Path | None:
    rec_pdbqt = variant_dir / "receptor_ad4zn.pdbqt"
    if not rec_pdbqt.exists():
        return None

    # Collect receptor atom types
    rec_types = set()
    for line in rec_pdbqt.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")) and len(line) >= 79:
            t = line[77:79].strip()
            if t:
                rec_types.add(t)

    prefix = "receptor_ad4zn"
    cx, cy, cz = center
    gpf_lines = [
        f"npts {BOX_SIZE*2} {BOX_SIZE*2} {BOX_SIZE*2}",  # 50 pts × 0.6 Å = 30 Å grid
        f"parameter_file {PARAMDAT}",
        f"gridfld {prefix}.maps.fld",
        "spacing 0.600",
        f"receptor_types {' '.join(sorted(rec_types))}",
        f"ligand_types {' '.join(lig_types)}",
        f"receptor {rec_pdbqt}",
        f"gridcenter {cx:.3f} {cy:.3f} {cz:.3f}",
        "smooth 0.5",
    ]
    for lt in lig_types:
        gpf_lines.append(f"map {prefix}.{lt}.map")
    gpf_lines += [
        f"elecmap {prefix}.e.map",
        f"dsolvmap {prefix}.d.map",
        "dielectric -0.1465",
    ]
    gpf_path = maps_dir / f"{prefix}.gpf"
    gpf_path.write_text("\n".join(gpf_lines) + "\n")
    return gpf_path


def run_ad4zn(variant: str, variant_dir: Path) -> dict:
    rec_pdbqt = variant_dir / "receptor_ad4zn.pdbqt"
    if not rec_pdbqt.exists():
        return {"ad4zn_dg": None, "status": "no_ad4_receptor"}
    if not PARAMDAT.exists():
        return {"ad4zn_dg": None, "status": "no_paramdat"}

    center = load_zn_center(variant_dir)
    if center is None:
        return {"ad4zn_dg": None, "status": "no_zn_center"}

    lig_types = (
        LIG_TYPES_FILE.read_text().strip().split()
        if LIG_TYPES_FILE.exists()
        else ["C", "A", "OA", "NA", "SA", "HD", "Zd"]
    )

    maps_dir = variant_dir / "ad4zn_maps"
    maps_dir.mkdir(exist_ok=True)

    gpf_path = build_gpf(variant, variant_dir, maps_dir, center, lig_types)
    if gpf_path is None:
        return {"ad4zn_dg": None, "status": "gpf_failed"}

    glg_path = maps_dir / "receptor_ad4zn.glg"
    r = subprocess.run(
        [AUTOGRID, "-p", str(gpf_path), "-l", str(glg_path)],
        cwd=str(maps_dir), capture_output=True, text=True,
    )
    if r.returncode != 0:
        print(f"    [autogrid ERROR] {(r.stdout + r.stderr)[-300:]}")
        return {"ad4zn_dg": None, "status": "autogrid_failed"}

    maps_prefix = str(maps_dir / "receptor_ad4zn")
    out_pdbqt   = variant_dir / "docked_ad4zn.pdbqt"
    r = subprocess.run(
        [VINA,
         "--maps",        maps_prefix,
         "--ligand",      str(NITROCEFIN_PDBQT),
         "--scoring",     "ad4",
         "--exhaustiveness", str(EXHAUSTIVENESS),
         "--num_modes",   str(NUM_MODES),
         "--out",         str(out_pdbqt)],
        capture_output=True, text=True,
    )
    (variant_dir / "ad4zn_log.txt").write_text(r.stdout + r.stderr)
    score = parse_vina_score(r.stdout)
    if r.returncode != 0:
        print(f"    [AD4Zn ERROR] {r.stderr[-200:]}")
        return {"ad4zn_dg": score, "status": "ad4zn_error"}
    print(f"    AD4Zn best mode: {score} kcal/mol")
    return {"ad4zn_dg": score, "status": "ok" if score else "parse_failed"}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["vina", "ad4", "both"], default="both")
    parser.add_argument("--only", nargs="+", metavar="VARIANT")
    args = parser.parse_args()

    if not NITROCEFIN_PDBQT.exists():
        sys.exit(f"Nitrocefin PDBQT not found. Run step3_prepare_nitrocefin.py first.")

    rows = list(csv.DictReader(open(KINETICS)))
    if args.only:
        rows = [r for r in rows if r["variant"] in args.only]

    summary = {}
    for row in rows:
        variant = row["variant"]
        print(f"\n[{variant}]")
        vdir = DOCK_DIR / variant
        result = {"km_nitrocefin_uM": float(row["km_nitrocefin_uM"]),
                  "confidence": row["confidence"]}

        if args.mode in ("vina", "both"):
            vina_res = run_vina(variant, vdir)
            result.update(vina_res)

        if args.mode in ("ad4", "both"):
            ad4_res = run_ad4zn(variant, vdir)
            for k, v in ad4_res.items():
                result[f"ad4_{k}" if k == "status" else k] = v

        summary[variant] = result

    out_json = DOCK_DIR / "docking_summary.json"
    out_json.write_text(json.dumps(summary, indent=2))
    print(f"\nDocking summary → {out_json}")

    ok_vina = sum(1 for v in summary.values() if v.get("vina_dg") is not None)
    ok_ad4  = sum(1 for v in summary.values() if v.get("ad4zn_dg") is not None)
    print(f"Vina successes: {ok_vina}/{len(summary)}")
    print(f"AD4Zn successes: {ok_ad4}/{len(summary)}")


if __name__ == "__main__":
    main()
