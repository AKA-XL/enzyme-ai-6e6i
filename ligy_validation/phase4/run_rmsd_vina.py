#!/usr/bin/env python3
"""
Phase 4b — Superpose → RMSD → Vina for Chai-1 LigY predictions.

For each variant (WT, S222A, H223Q, R234K):
  1. Kabsch-superpose Chai-1 structure onto 5VN5 Chain C Cα atoms
  2. Save superposed PDB to phase4/superposed_predictions/
  3. Calculate ligand RMSD vs. Vina reference pose (pose_final.pdb)
  4. Prepare receptor PDBQT from superposed Chai-1 protein
  5. Run AutoDock Vina with original box (centered on Zn²⁺ in 5VN5 coords)

Outputs:
    phase4/superposed_predictions/{variant}_superposed.pdb
    phase4/vina_results/{variant}_receptor.pdbqt
    phase4/vina_results/{variant}_docked.pdbqt
    phase4/phase4_results.json
    phase4/phase4_results.tsv
"""
import json, subprocess
import numpy as np
from pathlib import Path

PHASE4     = Path(__file__).resolve().parent
PHASE2     = PHASE4.parent / "phase2"
PHASE1     = PHASE4.parent / "phase1"
CHAI_DIR   = PHASE4 / "chai1_predictions"
SUP_DIR    = PHASE4 / "superposed_predictions"
VINA_DIR   = PHASE4 / "vina_results"
REF_POSE   = PHASE2 / "pose_final.pdb"
LIG_PDBQT  = PHASE2 / "DCHM_HOPDA_final.pdbqt"
REF_STRUCT = PHASE1 / "5VN5_chainC_clean.pdb"  # superposition target

VARIANTS = ["LigY_WT", "LigY_S222A", "LigY_H223Q", "LigY_R234K"]

BOX = dict(center_x=-29.723, center_y=15.556, center_z=-28.831,
           size_x=24, size_y=24, size_z=24)


# ── PDB parsing ───────────────────────────────────────────────────────────────

def parse_pdb_lines(path, records=("ATOM", "HETATM")):
    """Return list of dicts for each non-hydrogen atom in records."""
    atoms = []
    for line in Path(path).read_text().splitlines():
        if not any(line.startswith(r) for r in records):
            continue
        name = line[12:16].strip()
        if name.startswith("H"):
            continue
        try:
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        except ValueError:
            continue
        atoms.append({
            "record":  line[:6].rstrip(),
            "serial":  line[6:11].strip(),
            "name":    name,
            "resname": line[17:20].strip(),
            "chain":   line[21],
            "resnum":  int(line[22:26]) if line[22:26].strip().lstrip("-").isdigit() else 0,
            "xyz":     xyz,
            "rest":    line[54:],   # occupancy, bfac, element, etc.
            "raw":     line,
        })
    return atoms


def get_ca_coords(pdb_path):
    """Return dict {resnum: xyz} for all Cα atoms."""
    ca = {}
    for a in parse_pdb_lines(pdb_path, ("ATOM",)):
        if a["name"] == "CA":
            ca[a["resnum"]] = a["xyz"]
    return ca


# ── Kabsch superposition ──────────────────────────────────────────────────────

def kabsch_superpose(mobile_coords: np.ndarray, ref_coords: np.ndarray):
    """
    Compute rotation R and translation t minimising RMSD of mobile onto ref.
    Both arrays shape (N, 3), already matched row-by-row.
    Returns R (3×3), t (3,).
    """
    mob_c = mobile_coords.mean(0)
    ref_c = ref_coords.mean(0)
    mob   = mobile_coords - mob_c
    ref   = ref_coords   - ref_c
    H = mob.T @ ref
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)   # handle improper rotation
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = ref_c - R @ mob_c
    return R, t


def apply_transform(coords: np.ndarray, R, t) -> np.ndarray:
    return (R @ coords.T).T + t


def superpose_pdb(chai_pdb: Path, ref_pdb: Path, out_pdb: Path):
    """
    Superpose chai_pdb onto ref_pdb using Cα atoms shared by both.
    Writes all atoms of chai_pdb (transformed) to out_pdb.
    Returns (Cα RMSD before, Cα RMSD after, nCA used).
    """
    ref_ca  = get_ca_coords(ref_pdb)
    mob_ca  = get_ca_coords(chai_pdb)
    common  = sorted(set(ref_ca) & set(mob_ca))
    assert len(common) >= 10, f"Too few shared Cα: {len(common)}"

    ref_arr = np.array([ref_ca[r] for r in common])
    mob_arr = np.array([mob_ca[r] for r in common])

    rmsd_before = float(np.sqrt(((mob_arr - ref_arr) ** 2).sum(1).mean()))

    R, t = kabsch_superpose(mob_arr, ref_arr)

    mob_transformed = apply_transform(mob_arr, R, t)
    rmsd_after = float(np.sqrt(((mob_transformed - ref_arr) ** 2).sum(1).mean()))

    # Transform all atoms
    all_atoms = parse_pdb_lines(chai_pdb, ("ATOM", "HETATM"))
    lines_out = []
    for a in all_atoms:
        new_xyz = apply_transform(a["xyz"][np.newaxis], R, t)[0]
        lines_out.append(
            f"{a['record']:<6}{int(a['serial']):>5}  {a['name']:<4}{a['resname']:<3} "
            f"{a['chain']}{a['resnum']:>4}    "
            f"{new_xyz[0]:>8.3f}{new_xyz[1]:>8.3f}{new_xyz[2]:>8.3f}"
            f"{a['rest']}"
        )
    lines_out.append("END")
    out_pdb.write_text("\n".join(lines_out) + "\n")

    return rmsd_before, rmsd_after, len(common)


# ── Ligand RMSD ───────────────────────────────────────────────────────────────

def get_ligand_coords(pdb_path: Path, records=("HETATM",)) -> np.ndarray:
    """Extract non-H ligand coords, excluding HOH/WAT/ZN."""
    atoms = [a for a in parse_pdb_lines(pdb_path, records)
             if a["resname"] not in ("HOH", "WAT", "ZN")]
    return np.array([a["xyz"] for a in atoms]) if atoms else np.empty((0, 3)), len(atoms)


def calc_rmsd(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) != len(b):
        return float(np.linalg.norm(a.mean(0) - b.mean(0)))
    return float(np.sqrt(((a - b) ** 2).sum(1).mean()))


# ── Receptor preparation and Vina ────────────────────────────────────────────

def prepare_receptor_pdbqt(sup_pdb: Path, out_pdbqt: Path):
    tmp_pdb = out_pdbqt.with_suffix(".tmp.pdb")
    protein_lines = [l for l in sup_pdb.read_text().splitlines()
                     if l.startswith("ATOM") or l.startswith("TER")]
    tmp_pdb.write_text("\n".join(protein_lines) + "\nEND\n")
    result = subprocess.run(
        ["obabel", str(tmp_pdb), "-O", str(out_pdbqt),
         "-xr", "--partialcharge", "gasteiger"],
        capture_output=True, text=True
    )
    tmp_pdb.unlink(missing_ok=True)
    if not out_pdbqt.exists():
        raise RuntimeError(f"obabel failed: {result.stderr}")


def run_vina(receptor_pdbqt: Path, ligand_pdbqt: Path, out_pdbqt: Path) -> float:
    cmd = [
        "vina",
        "--receptor", str(receptor_pdbqt),
        "--ligand",   str(ligand_pdbqt),
        "--center_x", str(BOX["center_x"]),
        "--center_y", str(BOX["center_y"]),
        "--center_z", str(BOX["center_z"]),
        "--size_x",   str(BOX["size_x"]),
        "--size_y",   str(BOX["size_y"]),
        "--size_z",   str(BOX["size_z"]),
        "--exhaustiveness", "16",
        "--out",      str(out_pdbqt),
        "--num_modes", "9",
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)
    for line in result.stdout.splitlines():
        if line.strip().startswith("1 "):
            parts = line.split()
            return float(parts[1])
    raise RuntimeError(f"Could not parse Vina output:\n{result.stdout}\n{result.stderr}")


# ── Reference ligand ──────────────────────────────────────────────────────────

# pose_final.pdb uses ATOM records (Vina output convention), not HETATM
ref_coords, ref_n = get_ligand_coords(REF_POSE, records=("ATOM", "HETATM"))
print(f"Reference ligand: {ref_n} heavy atoms from {REF_POSE.name}")
print(f"Superposition target: {REF_STRUCT.name}")
print(f"Docking box center: {BOX['center_x']}, {BOX['center_y']}, {BOX['center_z']}\n")

SUP_DIR.mkdir(parents=True, exist_ok=True)
VINA_DIR.mkdir(parents=True, exist_ok=True)
results = []

for variant in VARIANTS:
    chai_pdb = CHAI_DIR / f"{variant}.pdb"
    if not chai_pdb.exists():
        print(f"{variant}: Chai-1 PDB not found — skipping")
        continue

    print(f"\n{'='*55}")
    print(f"Processing: {variant}")

    # 1. Superpose Chai-1 onto 5VN5
    sup_pdb = SUP_DIR / f"{variant}_superposed.pdb"
    rmsd_b, rmsd_a, nca = superpose_pdb(chai_pdb, REF_STRUCT, sup_pdb)
    print(f"  Cα RMSD before superposition: {rmsd_b:.2f} Å  ({nca} Cα)")
    print(f"  Cα RMSD after  superposition: {rmsd_a:.2f} Å")

    # 2. Ligand RMSD after superposition
    lig_coords, lig_n = get_ligand_coords(sup_pdb)
    print(f"  Chai-1 ligand atoms: {lig_n}  |  reference: {ref_n}")
    lig_rmsd = calc_rmsd(lig_coords, ref_coords)
    if lig_n != ref_n:
        print(f"  Atom count mismatch — centroid distance used: {lig_rmsd:.2f} Å")
    else:
        print(f"  Ligand RMSD (post-superposition): {lig_rmsd:.2f} Å")

    # 3. Prepare receptor PDBQT from superposed protein
    rec_pdbqt = VINA_DIR / f"{variant}_receptor.pdbqt"
    dock_out  = VINA_DIR / f"{variant}_docked.pdbqt"
    print(f"  Preparing receptor PDBQT...", flush=True)
    try:
        prepare_receptor_pdbqt(sup_pdb, rec_pdbqt)
        print(f"  Receptor: {rec_pdbqt.name}")
    except Exception as e:
        print(f"  Receptor prep FAILED: {e}")
        results.append({"variant": variant, "ca_rmsd_A": round(rmsd_a, 2),
                        "lig_rmsd_A": round(lig_rmsd, 2), "vina_kcal_mol": None,
                        "status": f"receptor_prep_failed: {e}"})
        continue

    # 4. Run Vina
    print(f"  Running Vina...", flush=True)
    try:
        affinity = run_vina(rec_pdbqt, LIG_PDBQT, dock_out)
        print(f"  Vina best ΔG: {affinity:.1f} kcal/mol")
        results.append({
            "variant":      variant,
            "ca_rmsd_A":    round(rmsd_a, 2),
            "lig_rmsd_A":   round(lig_rmsd, 2),
            "vina_kcal_mol": affinity,
            "status":       "ok",
        })
    except Exception as e:
        print(f"  Vina FAILED: {e}")
        results.append({"variant": variant, "ca_rmsd_A": round(rmsd_a, 2),
                        "lig_rmsd_A": round(lig_rmsd, 2), "vina_kcal_mol": None,
                        "status": f"vina_failed: {e}"})

# ── Save results ──────────────────────────────────────────────────────────────

out_json = PHASE4 / "phase4_results.json"
out_tsv  = PHASE4 / "phase4_results.tsv"

out_json.write_text(json.dumps(results, indent=2))

tsv_lines = ["variant\tca_rmsd_A\tlig_rmsd_A\tvina_kcal_mol\tstatus"]
for r in results:
    tsv_lines.append(
        f"{r['variant']}\t{r.get('ca_rmsd_A','')}\t{r.get('lig_rmsd_A','')}"
        f"\t{r.get('vina_kcal_mol','')}\t{r['status']}"
    )
out_tsv.write_text("\n".join(tsv_lines) + "\n")

print(f"\n{'='*55}")
print(f"Results saved: {out_json.name}  |  {out_tsv.name}")
print(f"\nSummary:")
print(f"{'Variant':<15}  {'CαRMSD':>7}  {'LigRMSD':>8}  {'Vina ΔG':>10}")
print(f"{'-'*50}")
for r in results:
    ca   = f"{r.get('ca_rmsd_A','N/A'):>7}" if r.get('ca_rmsd_A') is not None else "    N/A"
    lig  = f"{r.get('lig_rmsd_A','N/A'):>8}" if r.get('lig_rmsd_A') is not None else "     N/A"
    vina = f"{r.get('vina_kcal_mol','N/A'):>10}" if r.get('vina_kcal_mol') is not None else "       N/A"
    print(f"  {r['variant']:<15}  {ca}  {lig}  {vina} kcal/mol")
