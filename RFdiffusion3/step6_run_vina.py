#!/usr/bin/env python3
"""
AutoDock Vina docking for 32 RFD3 Chai-1 predictions.
Adapted from /global/home/hpc4763/RFdiffusion2/pipeline_outputs/run_vina_chai1.py.

Parameters match RFD2 run for comparability:
  BOX_SIZE=22 Å, exhaustiveness=16, num_modes=9, energy_range=3

For each Chai-1 PDB:
  - Chain A ATOM records → rigid receptor PDBQT (obabel)
  - Chain B HETATM LIG centroid → docking box center
  - HVS flexible ligand PDBQT (reused from RFD2 run)
  - Vina docking

Outputs:
  RFdiffusion3/pipeline_outputs/vina_docking/{seq_id}/receptor.pdbqt
  RFdiffusion3/pipeline_outputs/vina_docking/{seq_id}/vina_out.pdbqt
  RFdiffusion3/pipeline_outputs/vina_docking/{seq_id}/vina_log.txt
  RFdiffusion3/pipeline_outputs/vina_docking/vina_summary.json

Usage (with chai1_env, which has vina and obabel):
    conda run -p ~/miniconda3/envs/chai1_env python3 step6_run_vina.py
"""
import json
import subprocess
import sys
from pathlib import Path

RFD3_DIR = Path(__file__).resolve().parent
REPO     = RFD3_DIR.parent

CHAI_DIR  = RFD3_DIR / "chai1_predictions"
VINA_DIR  = RFD3_DIR / "pipeline_outputs" / "vina_docking"
HVS_SDF   = REPO / "pipeline_outputs" / "vina_docking" / "ligand" / "HVS.sdf"
HVS_PDBQT = VINA_DIR / "ligand" / "HVS.pdbqt"

BOX_SIZE       = 22
EXHAUSTIVENESS = 16
NUM_MODES      = 9
ENERGY_RANGE   = 3

OBABEL = "obabel"
VINA   = "vina"


def run(cmd, label=""):
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(
            f"Command failed ({label}):\n  {' '.join(cmd)}\n"
            f"stderr: {result.stderr.strip()}"
        )
    return result


def prepare_ligand():
    HVS_PDBQT.parent.mkdir(parents=True, exist_ok=True)
    if HVS_PDBQT.exists():
        print(f"  Ligand PDBQT exists: {HVS_PDBQT}")
        return
    run([OBABEL, str(HVS_SDF), "-O", str(HVS_PDBQT),
         "--partialcharge", "gasteiger"], "ligand prep")
    print(f"  Ligand PDBQT written: {HVS_PDBQT}")


def extract_receptor_pdb(chai_pdb: Path, receptor_pdb: Path):
    lines = [l for l in chai_pdb.read_text().splitlines() if l.startswith("ATOM")]
    receptor_pdb.write_text("\n".join(lines) + "\n")


def prepare_receptor(receptor_pdb: Path, receptor_pdbqt: Path):
    run([OBABEL, str(receptor_pdb), "-O", str(receptor_pdbqt),
         "--partialcharge", "gasteiger", "-xr"], "receptor prep")


def get_ligand_centroid(chai_pdb: Path):
    """Return (x, y, z) centroid of Chain B HETATM LIG atoms."""
    pts = []
    for line in chai_pdb.read_text().splitlines():
        if line.startswith("HETATM") and line[21] == "B":
            try:
                pts.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            except ValueError:
                pass
    if not pts:
        return None
    import numpy as np
    a = np.array(pts)
    return a.mean(0).tolist()


def run_vina(design_dir: Path, center_xyz: list, log_path: Path) -> float | None:
    cx, cy, cz = center_xyz
    r = subprocess.run(
        [VINA,
         "--receptor", str(design_dir / "receptor.pdbqt"),
         "--ligand",   str(HVS_PDBQT),
         "--center_x", str(round(cx, 3)),
         "--center_y", str(round(cy, 3)),
         "--center_z", str(round(cz, 3)),
         "--size_x", str(BOX_SIZE),
         "--size_y", str(BOX_SIZE),
         "--size_z", str(BOX_SIZE),
         "--exhaustiveness", str(EXHAUSTIVENESS),
         "--num_modes",    str(NUM_MODES),
         "--energy_range", str(ENERGY_RANGE),
         "--out", str(design_dir / "vina_out.pdbqt")],
        capture_output=True, text=True,
    )
    log_path.write_text(r.stdout + r.stderr)
    score = None
    for line in r.stdout.splitlines():
        if line.strip().startswith("1 "):
            try:
                score = float(line.split()[1])
            except (IndexError, ValueError):
                pass
            break
    if r.returncode != 0:
        print(f"    [Vina ERROR] {r.stderr[-200:]}")
    return score


def main():
    pdb_files = sorted(CHAI_DIR.glob("*.pdb"))
    if not pdb_files:
        print(f"No PDB files in {CHAI_DIR}. Run Chai-1 first.")
        sys.exit(1)

    VINA_DIR.mkdir(parents=True, exist_ok=True)
    prepare_ligand()

    summary = {}
    for pdb in pdb_files:
        seq_id    = pdb.stem
        design_dir = VINA_DIR / seq_id
        design_dir.mkdir(exist_ok=True)

        receptor_pdb  = design_dir / "receptor.pdb"
        receptor_pdbqt = design_dir / "receptor.pdbqt"
        log_path      = design_dir / "vina_log.txt"

        print(f"\n[{seq_id}]")
        extract_receptor_pdb(pdb, receptor_pdb)

        try:
            prepare_receptor(receptor_pdb, receptor_pdbqt)
        except RuntimeError as e:
            print(f"  [obabel FAILED] {e}")
            summary[seq_id] = {"vina_dg": None, "status": "receptor_prep_failed"}
            continue

        center = get_ligand_centroid(pdb)
        if center is None:
            print(f"  [WARN] no Chain B ligand — using origin as box center")
            center = [0.0, 0.0, 0.0]
        else:
            print(f"  Box center: ({center[0]:.2f}, {center[1]:.2f}, {center[2]:.2f})")

        score = run_vina(design_dir, center, log_path)
        print(f"  Vina best mode: {score} kcal/mol")
        summary[seq_id] = {"vina_dg": score, "status": "ok" if score else "vina_failed"}

    out_json = VINA_DIR / "vina_summary.json"
    out_json.write_text(json.dumps(summary, indent=2))
    print(f"\nVina summary → {out_json}")

    ok = sum(1 for v in summary.values() if v["vina_dg"] is not None)
    print(f"Successfully docked: {ok}/{len(summary)}")


if __name__ == "__main__":
    main()
