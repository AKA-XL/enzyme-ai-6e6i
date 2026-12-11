#!/usr/bin/env python3
"""
Post-process LigandMPNN score.py .pt outputs → overall_confidence and ligand_confidence.

score.py outputs a .pt file per PDB containing:
  probs           : (n_batches, L, 21) — per-residue AA probability distributions
  native_sequence : (L,) — integer-encoded native AA at each position
  residue_names   : dict {int_idx: "ChainResnum"} — residue labels

overall_confidence = mean over all L positions of P(native_aa_i | structure)
ligand_confidence  = mean over ligand-proximal positions (Cβ–ligand < 8 Å)
                     of P(native_aa_i | structure)

Usage:
    python extract_scores.py
"""
import json, csv
import numpy as np
import torch
from pathlib import Path

PHASE5    = Path(__file__).resolve().parent
HOLO_DIR  = PHASE5 / "holo_inputs"
SCORE_DIR = PHASE5 / "scores"
OUT_CSV   = PHASE5 / "ligmpnn_scores.csv"

VARIANTS   = ["LigY_WT", "LigY_S222A", "LigY_H223Q", "LigY_R234K"]
CUTOFF_A   = 8.0   # Cβ–ligand distance cutoff (same as LigandMPNN default)


def cb_coords(pdb_path: Path):
    """Return dict {resnum: Cβ_xyz} for Chain A protein residues."""
    cb = {}
    for line in pdb_path.read_text().splitlines():
        if not line.startswith("ATOM"):
            continue
        chain = line[21]
        if chain != "A":
            continue
        atom = line[12:16].strip()
        if atom not in ("CB", "CA"):   # Gly has no CB — fall back to CA
            continue
        resnum = int(line[22:26])
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        if atom == "CB" or resnum not in cb:
            cb[resnum] = xyz
    return cb


def ligand_coords(pdb_path: Path):
    """Return (N_lig, 3) heavy-atom coords for Chain B ligand."""
    coords = []
    for line in pdb_path.read_text().splitlines():
        if not line.startswith("HETATM"):
            continue
        chain = line[21]
        if chain != "B":
            continue
        if line[12:16].strip().startswith("H"):
            continue
        coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(coords)


def ligand_proximal_residues(pdb_path: Path, cutoff: float = 8.0) -> set[int]:
    """Return set of Chain A residue numbers with Cβ (or Cα for Gly) < cutoff from any ligand heavy atom."""
    cb = cb_coords(pdb_path)
    lig = ligand_coords(pdb_path)
    if len(lig) == 0:
        return set()
    proximal = set()
    for resnum, xyz in cb.items():
        dists = np.linalg.norm(lig - xyz, axis=1)
        if dists.min() < cutoff:
            proximal.add(resnum)
    return proximal


rows = []

for variant in VARIANTS:
    pt_file  = SCORE_DIR / f"{variant}_holo.pt"
    holo_pdb = HOLO_DIR  / f"{variant}_holo.pdb"

    if not pt_file.exists():
        print(f"{variant}: .pt file not found — skipping")
        rows.append({"variant": variant, "overall_confidence": None,
                     "ligand_confidence": None, "status": "missing"})
        continue

    # Load LigandMPNN output
    out_dict = torch.load(pt_file, map_location="cpu", weights_only=False)
    probs    = out_dict["probs"]              # (n_batches, L, 21)
    native   = out_dict["native_sequence"]    # (L,)
    res_names = out_dict["residue_names"]     # {int_idx: "ChainResnum"}

    # Mean over batches → (L, 21)
    mean_probs = np.mean(probs, axis=0)

    # Native-AA probability at each position
    native_probs = mean_probs[np.arange(len(native)), native]  # (L,)

    overall_conf = float(np.mean(native_probs))

    # Identify ligand-proximal residue numbers from holo PDB
    proximal_resnums = ligand_proximal_residues(holo_pdb, CUTOFF_A)
    print(f"{variant}: {len(proximal_resnums)} residues within {CUTOFF_A} Å of ligand")

    # Map residue_names index → resnum to filter proximal positions
    # res_names is {int_idx: "ChainResnum"} e.g. {0: "A1", 1: "A2", ...}
    proximal_indices = []
    for idx, name in res_names.items():
        if name.startswith("A"):
            try:
                resnum = int(name[1:])
                if resnum in proximal_resnums:
                    proximal_indices.append(idx)
            except ValueError:
                pass

    if proximal_indices:
        lig_probs = native_probs[proximal_indices]
        ligand_conf = float(np.mean(lig_probs))
    else:
        ligand_conf = None
        print(f"  WARNING: no proximal residue indices found")

    print(f"  overall_confidence={overall_conf:.4f}  ligand_confidence={ligand_conf:.4f}")
    rows.append({
        "variant":           variant,
        "overall_confidence": round(overall_conf, 4),
        "ligand_confidence":  round(ligand_conf, 4) if ligand_conf is not None else None,
        "n_proximal":        len(proximal_indices),
        "status":            "ok",
    })

# Save CSV
with open(OUT_CSV, "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=["variant","overall_confidence",
                                             "ligand_confidence","n_proximal","status"])
    writer.writeheader()
    writer.writerows(rows)

print(f"\nSaved: {OUT_CSV}")
print("\nSummary:")
print(f"{'Variant':<15}  {'conf_overall':>12}  {'conf_ligand':>12}  {'n_proximal':>10}")
print("-" * 58)
for r in rows:
    co = f"{r['overall_confidence']:.4f}" if r['overall_confidence'] is not None else "N/A"
    cl = f"{r['ligand_confidence']:.4f}"  if r['ligand_confidence']  is not None else "N/A"
    np_ = str(r.get('n_proximal', ''))
    print(f"  {r['variant']:<15}  {co:>12}  {cl:>12}  {np_:>10}")
