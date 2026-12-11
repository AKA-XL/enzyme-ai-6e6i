#!/usr/bin/env python3
"""
Step 9: Build B1 MBL consensus active site template.

Superimposes 4 B1 binuclear crystal structures (NDM-1/3SPU, CcrA/1ZNB,
VIM-2/1KO3, IMP-1/1DDK) onto a common reference frame (NDM-1/3SPU) and
averages:
  - consensus_cat : 6 catalytic Cα positions (Zn1-His1/His2/Asp, Zn2-His/Cys/His)
  - consensus_lig : nitrocefin heavy-atom positions, derived from Chai-1 holo
                    predictions (already in data/plddt/) aligned to the same frame

Output:
  data/consensus/consensus_template.json

Usage:
    python3 step9_build_consensus.py
"""

import json
from pathlib import Path

import numpy as np

MBL_DIR    = Path(__file__).resolve().parent
STRUCT_DIR = MBL_DIR / "data" / "structures"
PLDDT_DIR  = MBL_DIR / "data" / "plddt"
CONS_DIR   = MBL_DIR / "data" / "consensus"
CONS_DIR.mkdir(parents=True, exist_ok=True)

# 4 structures used to build the consensus
CONSENSUS_VARIANTS = [
    ("NDM-1", "3SPU"),
    ("CcrA",  "1ZNB"),
    ("VIM-2", "1KO3"),
    ("IMP-1", "1DDK"),
]

# Catalytic residue positions — 1-indexed within chain-A ATOM sequence
# (same as Chai-1 output numbering, derived in step 6)
# Order: Zn1-His1, Zn1-His2, Zn1-Asp, Zn2-His, Zn2-Cys, Zn2-His-far
CAT_LIST = {
    "NDM-1": [78,  80,  82,  147, 166, 208],
    "CcrA":  [78,  80,  82,  141, 160, 202],
    "VIM-2": [83,  85,  87,  148, 167, 209],
    "IMP-1": [76,  78,  80,  138, 157, 196],
}

CAT_LABELS = ["Zn1-His1", "Zn1-His2", "Zn1-Asp",
              "Zn2-His",  "Zn2-Cys",  "Zn2-His-far"]

AA3TO1 = {
    'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E',
    'GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F',
    'PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M',
}


# ── Parsers ────────────────────────────────────────────────────────────────────

def parse_crystal(pdb_path: Path):
    """Return (sorted_resnums, {resnum: Cα_xyz}, one-letter sequence)."""
    coords, seen = {}, {}
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM") and line[21] == 'A' and line[12:16].strip() == 'CA':
            rn = int(line[22:26])
            coords[rn] = np.array([float(line[30:38]),
                                   float(line[38:46]),
                                   float(line[46:54])])
            if rn not in seen:
                seen[rn] = AA3TO1.get(line[17:20].strip(), 'X')
    rns = sorted(coords)
    seq = "".join(seen[r] for r in rns)
    return rns, coords, seq


def parse_chai1_ca(pdb_path: Path):
    """Return ({resnum: Cα_xyz}, one-letter sequence) from Chai-1 ATOM records."""
    coords, seen = {}, {}
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == 'CA':
            rn = int(line[22:26])
            coords[rn] = np.array([float(line[30:38]),
                                   float(line[38:46]),
                                   float(line[46:54])])
            if rn not in seen:
                seen[rn] = AA3TO1.get(line[17:20].strip(), 'X')
    seq = "".join(seen[r] for r in sorted(coords))
    return coords, seq


def parse_chai1_lig(pdb_path: Path) -> np.ndarray:
    """Return (N_atoms, 3) array of HETATM coordinates in record order."""
    pts = []
    for line in pdb_path.read_text().splitlines():
        if line.startswith("HETATM"):
            pts.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(pts)


# ── Algorithms ─────────────────────────────────────────────────────────────────

def kabsch(P: np.ndarray, Q: np.ndarray):
    """Align P onto Q.  Returns (R, t, RMSD)."""
    cP, cQ = P.mean(0), Q.mean(0)
    H = (P - cP).T @ (Q - cQ)
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    t = cQ - R @ cP
    Pa = (R @ P.T).T + t
    rmsd = float(np.sqrt(np.mean(np.sum((Pa - Q) ** 2, axis=1))))
    return R, t, rmsd


def apply_transform(R: np.ndarray, t: np.ndarray, pts: np.ndarray) -> np.ndarray:
    return (R @ pts.T).T + t


def nw_align(s1: str, s2: str, match=1, mismatch=0, gap=-1):
    """Needleman-Wunsch; returns list of (i, j) 0-indexed matched pairs."""
    m, n = len(s1), len(s2)
    sc = np.zeros((m + 1, n + 1))
    tr = np.zeros((m + 1, n + 1), dtype=np.int8)
    for i in range(1, m + 1): sc[i, 0] = i * gap; tr[i, 0] = 1
    for j in range(1, n + 1): sc[0, j] = j * gap; tr[0, j] = 2
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            d = sc[i-1, j-1] + (match if s1[i-1] == s2[j-1] else mismatch)
            u, l = sc[i-1, j] + gap, sc[i, j-1] + gap
            best = max(d, u, l)
            sc[i, j] = best
            tr[i, j] = 0 if best == d else (1 if best == u else 2)
    pairs, i, j = [], m, n
    while i > 0 or j > 0:
        if tr[i, j] == 0:
            pairs.append((i - 1, j - 1)); i -= 1; j -= 1
        elif tr[i, j] == 1: i -= 1
        else: j -= 1
    return list(reversed(pairs))


# ── Consensus builder ──────────────────────────────────────────────────────────

def build_consensus_cat(ref_rns, ref_coords, ref_seq):
    """
    Superimpose each non-reference crystal onto NDM-1/3SPU.
    Return list of (6,3) arrays, one per structure (including reference).
    """
    # Reference catalytic positions (in 3SPU frame, no transform)
    ref_cat = np.array([ref_coords[ref_rns[i - 1]] for i in CAT_LIST["NDM-1"]])
    all_cat = [ref_cat]

    for variant, pdb_id in CONSENSUS_VARIANTS:
        if variant == "NDM-1":
            continue
        rns, coords, seq = parse_crystal(STRUCT_DIR / f"{pdb_id}.pdb")

        # NW align variant sequence to NDM-1 sequence
        pairs = nw_align(seq, ref_seq)
        # pairs: (i,j) — position i in variant (0-idx) aligns to position j in NDM-1 (0-idx)
        P = np.array([coords[rns[i]]     for i, j in pairs])
        Q = np.array([ref_coords[ref_rns[j]] for i, j in pairs])

        R, t, rmsd = kabsch(P, Q)

        # Catalytic Cα in variant crystal (1-indexed → 0-indexed)
        cat_raw = np.array([coords[rns[i - 1]] for i in CAT_LIST[variant]])
        cat_aligned = apply_transform(R, t, cat_raw)
        all_cat.append(cat_aligned)

        n_id = sum(s1 == s2 for s1, s2 in zip(seq, ref_seq))
        pct  = 100 * n_id / min(len(seq), len(ref_seq))
        print(f"  [{variant}/{pdb_id}]  {len(pairs)} aligned, "
              f"backbone RMSD={rmsd:.2f} Å,  seq id≈{pct:.0f}%")

    return all_cat


def build_consensus_lig(ref_rns, ref_coords, ref_seq):
    """
    Align each variant's Chai-1 prediction onto NDM-1/3SPU crystal.
    Return list of (N_atoms, 3) nitrocefin coordinate arrays (in 3SPU frame).
    """
    all_lig = []

    for variant, pdb_id in CONSENSUS_VARIANTS:
        chai1_pdb = PLDDT_DIR / f"{variant}.pdb"
        if not chai1_pdb.exists():
            print(f"  [{variant}] Chai-1 PDB missing — skipping for ligand"); continue

        ca_coords, chai1_seq = parse_chai1_ca(chai1_pdb)
        lig = parse_chai1_lig(chai1_pdb)
        if len(lig) == 0:
            print(f"  [{variant}] no ligand in Chai-1 output — skipping"); continue

        # Align Chai-1 backbone to NDM-1 crystal
        # NW gives (i, j): position i in chai1_seq (0-idx) → Chai-1 resnum i+1
        #                   position j in ref_seq  (0-idx) → crystal resnum ref_rns[j]
        pairs = nw_align(chai1_seq, ref_seq)
        P = np.array([ca_coords[i + 1]       for i, j in pairs if (i + 1) in ca_coords])
        Q = np.array([ref_coords[ref_rns[j]] for i, j in pairs if (i + 1) in ca_coords])

        if len(P) < 10:
            print(f"  [{variant}] too few common Cα ({len(P)}) — skipping"); continue

        R, t, rmsd = kabsch(P, Q)
        lig_aligned = apply_transform(R, t, lig)
        all_lig.append(lig_aligned)

        print(f"  [{variant}]  Chai-1 → 3SPU frame: RMSD={rmsd:.2f} Å, "
              f"{len(lig)} ligand atoms placed")

    return all_lig


# ── Main ───────────────────────────────────────────────────────────────────────

def main():
    print("Loading NDM-1/3SPU as reference frame ...")
    ref_rns, ref_coords, ref_seq = parse_crystal(STRUCT_DIR / "3SPU.pdb")
    print(f"  {len(ref_rns)} residues\n")

    print("── Consensus catalytic Cα (crystal structures) ──")
    all_cat = build_consensus_cat(ref_rns, ref_coords, ref_seq)
    consensus_cat = np.mean(all_cat, axis=0)    # (6, 3)
    cat_std       = np.std(all_cat, axis=0)     # (6, 3)

    print(f"\n  Consensus from {len(all_cat)} structures")
    print(f"  {'Position':<16} {'X':>8} {'Y':>8} {'Z':>8}   {'|σ| Å':>6}")
    for lbl, pos, std in zip(CAT_LABELS, consensus_cat, cat_std):
        print(f"  {lbl:<16} {pos[0]:8.3f} {pos[1]:8.3f} {pos[2]:8.3f}"
              f"   {np.linalg.norm(std):6.3f}")

    print("\n── Consensus nitrocefin (Chai-1 holo predictions) ──")
    all_lig = build_consensus_lig(ref_rns, ref_coords, ref_seq)

    if all_lig:
        consensus_lig = np.mean(all_lig, axis=0)   # (N_atoms, 3)
        lig_std       = np.std(all_lig, axis=0)
        mean_lig_std  = float(np.linalg.norm(lig_std, axis=1).mean())
        print(f"\n  Consensus from {len(all_lig)} Chai-1 predictions")
        print(f"  Nitrocefin: {len(consensus_lig)} heavy atoms, "
              f"mean positional σ = {mean_lig_std:.3f} Å")
    else:
        consensus_lig = None
        lig_std       = None
        print("  WARNING: no Chai-1 predictions found — ligand consensus unavailable")

    # ── Save ──────────────────────────────────────────────────────────────────
    template = {
        "reference_frame":  "NDM-1/3SPU crystal",
        "consensus_variants": [v for v, _ in CONSENSUS_VARIANTS],
        "cat_labels":       CAT_LABELS,
        "n_cat_structures": len(all_cat),
        "consensus_cat":    consensus_cat.tolist(),
        "consensus_cat_std": cat_std.tolist(),
        "n_lig_structures": len(all_lig),
        "consensus_lig":    consensus_lig.tolist() if consensus_lig is not None else None,
        "consensus_lig_std": lig_std.tolist() if lig_std is not None else None,
    }
    out = CONS_DIR / "consensus_template.json"
    out.write_text(json.dumps(template, indent=2))
    print(f"\nTemplate → {out}")

    # Per-structure spread for quick sanity check
    print("\n── Per-structure catalytic Cα vs consensus (Å) ──")
    names = [v for v, _ in CONSENSUS_VARIANTS]
    for name, cat in zip(names, all_cat):
        rmsd_vs_mean = float(np.sqrt(np.mean(np.sum((cat - consensus_cat) ** 2, axis=1))))
        print(f"  {name:<8}  RMSD_cat vs consensus = {rmsd_vs_mean:.3f} Å")


if __name__ == "__main__":
    main()
