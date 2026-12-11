#!/usr/bin/env python3
"""
Batch AutoDock Vina docking for all 32 Chai-1 holo predictions.

For each Chai-1 PDB:
  - Chain A (ATOM records) → rigid receptor PDBQT via obabel
  - Chain B (HETATM LIG) centroid → docking box center
  - HVS.sdf → flexible ligand PDBQT via obabel (prepared once)
  - Vina run: 22x22x22 A box, exhaustiveness=16, num_modes=9, energy_range=3

Outputs (under pipeline_outputs/vina_docking/):
  chai1_t100/<seq_id>/receptor.pdbqt
  chai1_t100/<seq_id>/vina_out.pdbqt
  chai1_t100/<seq_id>/vina_log.txt
  chai1_crossprotomer/<seq_id>/...
  chai1_vina_summary.json

Usage (from RFdiffusion2/ with chai1_env activated):
    python pipeline_outputs/run_vina_chai1.py [t100|crossprotomer|all]
"""
import json
import subprocess
import sys
from pathlib import Path

# ── Paths ──────────────────────────────────────────────────────────────────
REPO       = Path(__file__).resolve().parent.parent
CHAI_DIRS  = {
    "t100":          REPO / "pipeline_outputs/chai1_predictions_t100",
    "crossprotomer": REPO / "pipeline_outputs/chai1_predictions_crossprotomer",
}
VINA_OUT   = REPO / "pipeline_outputs/vina_docking"
HVS_SDF    = VINA_OUT / "ligand/HVS.sdf"
HVS_PDBQT  = VINA_OUT / "ligand/HVS.pdbqt"
PLDDT_JSON = {
    "t100":          CHAI_DIRS["t100"]          / "plddt_summary.json",
    "crossprotomer": CHAI_DIRS["crossprotomer"] / "plddt_summary.json",
}

# ── Vina parameters ────────────────────────────────────────────────────────
BOX_SIZE      = 22        # Angstroms (same as ESMFold run)
EXHAUSTIVENESS = 16
NUM_MODES     = 9
ENERGY_RANGE  = 3

OBABEL = "obabel"         # in PATH when chai1_env is activated
VINA   = "vina"


# ── Helpers ────────────────────────────────────────────────────────────────

def run(cmd: list[str], label: str = "") -> subprocess.CompletedProcess:
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(
            f"Command failed ({label}):\n  {' '.join(cmd)}\n"
            f"stderr: {result.stderr.strip()}"
        )
    return result


def prepare_ligand(sdf: Path, pdbqt: Path):
    """Convert HVS.sdf to PDBQT once (with Gasteiger charges, rotatable bonds)."""
    if pdbqt.exists():
        print(f"  Ligand PDBQT already exists: {pdbqt}")
        return
    run([OBABEL, str(sdf), "-O", str(pdbqt), "--partialcharge", "gasteiger"],
        "ligand prep")
    print(f"  Ligand PDBQT written: {pdbqt}")


def extract_receptor_pdb(chai_pdb: Path, receptor_pdb: Path):
    """Write only ATOM records (Chain A) to a clean PDB for obabel."""
    lines = [l for l in chai_pdb.read_text().splitlines() if l.startswith("ATOM")]
    receptor_pdb.write_text("\n".join(lines) + "\n")


def prepare_receptor(receptor_pdb: Path, receptor_pdbqt: Path):
    """Convert protein PDB to rigid receptor PDBQT (no torsion tree)."""
    run([OBABEL, str(receptor_pdb), "-O", str(receptor_pdbqt),
         "--partialcharge", "gasteiger", "-xr"],
        "receptor prep")


def lig_centroid(chai_pdb: Path) -> tuple[float, float, float]:
    """Compute centroid of HETATM (Chain B LIG) atoms."""
    xs, ys, zs = [], [], []
    for line in chai_pdb.read_text().splitlines():
        if line.startswith("HETATM"):
            xs.append(float(line[30:38]))
            ys.append(float(line[38:46]))
            zs.append(float(line[46:54]))
    if not xs:
        raise ValueError(f"No HETATM atoms found in {chai_pdb}")
    n = len(xs)
    return sum(xs)/n, sum(ys)/n, sum(zs)/n


def parse_vina_log(log_path: Path) -> list[float]:
    """Extract all binding affinities (kcal/mol) from Vina log."""
    affinities = []
    in_table = False
    for line in log_path.read_text().splitlines():
        if line.strip().startswith("mode"):
            in_table = True
            continue
        if in_table and line.strip().startswith("---"):
            continue
        if in_table and line.strip() == "":
            break
        if in_table:
            parts = line.split()
            if parts and parts[0].isdigit():
                affinities.append(float(parts[1]))
    return affinities


def dock_one(seq_id: str, chai_pdb: Path, outdir: Path) -> dict:
    """Prepare receptor and run Vina for a single design. Returns result dict."""
    outdir.mkdir(parents=True, exist_ok=True)
    receptor_pdb  = outdir / "receptor.pdb"
    receptor_pdbqt = outdir / "receptor.pdbqt"
    vina_out      = outdir / "vina_out.pdbqt"
    vina_log      = outdir / "vina_log.txt"

    if vina_log.exists():
        affinities = parse_vina_log(vina_log)
        if affinities:
            print(f"  Already done — best: {affinities[0]} kcal/mol")
            cx, cy, cz = lig_centroid(chai_pdb)
            return {
                "seq_id": seq_id,
                "box_center": {"x": round(cx, 3), "y": round(cy, 3), "z": round(cz, 3)},
                "best_affinity": affinities[0],
                "all_affinities": affinities,
            }

    # 1. Extract Chain A
    extract_receptor_pdb(chai_pdb, receptor_pdb)

    # 2. Compute box center from Chain B
    cx, cy, cz = lig_centroid(chai_pdb)

    # 3. Prepare receptor PDBQT
    prepare_receptor(receptor_pdb, receptor_pdbqt)

    # 4. Run Vina
    vina_cmd = [
        VINA,
        "--receptor", str(receptor_pdbqt),
        "--ligand",   str(HVS_PDBQT),
        "--center_x", f"{cx:.3f}",
        "--center_y", f"{cy:.3f}",
        "--center_z", f"{cz:.3f}",
        "--size_x",   str(BOX_SIZE),
        "--size_y",   str(BOX_SIZE),
        "--size_z",   str(BOX_SIZE),
        "--exhaustiveness", str(EXHAUSTIVENESS),
        "--num_modes",      str(NUM_MODES),
        "--energy_range",   str(ENERGY_RANGE),
        "--out",  str(vina_out),
        "--log",  str(vina_log),
    ]
    result = subprocess.run(vina_cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"  FAILED: {result.stderr.strip()}")
        return {"seq_id": seq_id, "error": result.stderr.strip()}

    affinities = parse_vina_log(vina_log)
    best = affinities[0] if affinities else None
    print(f"  best affinity: {best} kcal/mol  (box center: {cx:.2f}, {cy:.2f}, {cz:.2f})")
    return {
        "seq_id": seq_id,
        "box_center": {"x": round(cx, 3), "y": round(cy, 3), "z": round(cz, 3)},
        "best_affinity": best,
        "all_affinities": affinities,
    }


# ── Main ───────────────────────────────────────────────────────────────────

def main():
    run_key = sys.argv[1] if len(sys.argv) > 1 else "all"
    if run_key == "all":
        keys = ["t100", "crossprotomer"]
    elif run_key in CHAI_DIRS:
        keys = [run_key]
    else:
        print(f"Unknown run key '{run_key}'. Choose: t100 | crossprotomer | all")
        sys.exit(1)

    # Load pLDDT scores for annotation
    plddt_lookup: dict[str, dict] = {}
    for k in keys:
        if PLDDT_JSON[k].exists():
            for entry in json.loads(PLDDT_JSON[k].read_text()):
                plddt_lookup[entry["seq_id"]] = entry

    # Prepare ligand once
    VINA_OUT.mkdir(parents=True, exist_ok=True)
    print("Preparing HVS ligand PDBQT...")
    prepare_ligand(HVS_SDF, HVS_PDBQT)

    all_results = []
    for k in keys:
        chai_dir = CHAI_DIRS[k]
        vina_subdir = VINA_OUT / f"chai1_{k}"
        pdb_files = sorted(chai_dir.glob("*.pdb"))

        print(f"\n── {k}: {len(pdb_files)} structures ──")
        for pdb in pdb_files:
            seq_id = pdb.stem
            print(f"[{seq_id}]")
            outdir = vina_subdir / seq_id
            result = dock_one(seq_id, pdb, outdir)

            # Annotate with pLDDT
            if seq_id in plddt_lookup:
                result["plddt_overall"]   = plddt_lookup[seq_id]["plddt_overall"]
                result["plddt_catalytic"] = plddt_lookup[seq_id]["plddt_catalytic"]

            all_results.append(result)

    # Write summary
    summary_path = VINA_OUT / "chai1_vina_summary.json"
    summary_path.write_text(json.dumps(all_results, indent=2))

    # Print ranking
    ranked = sorted(
        [r for r in all_results if "best_affinity" in r and r["best_affinity"] is not None],
        key=lambda r: r["best_affinity"]
    )
    print(f"\n{'═'*60}")
    print(f"{'Rank':<5} {'seq_id':<28} {'Best (kcal/mol)':<18} {'pLDDT_cat'}")
    print(f"{'─'*60}")
    for i, r in enumerate(ranked, 1):
        pcat = r.get("plddt_catalytic", "n/a")
        print(f"{i:<5} {r['seq_id']:<28} {r['best_affinity']:<18.1f} {pcat}")
    print(f"\nSummary: {summary_path}")


if __name__ == "__main__":
    main()
