#!/usr/bin/env python3
"""
Step 8: RMSD validation for MBL Chai-1 predictions.

Option A — Predicted vs. crystal (6 variants):
  Kabsch-align Chai-1 predicted structure to its own crystal structure (all Cα),
  then compute RMSD_all (full backbone) and RMSD_cat (zinc-coordinating Cα).
  Also correlates RMSD_cat with pLDDT_cat from step 6.

Option B — Pairwise among 5 binuclear variants (BcII excluded):
  For each of the C(5,2)=10 pairs, Needleman-Wunsch align sequences, Kabsch-align
  Chai-1 predictions on common Cα, then compute RMSD_cat at the 6 biologically
  corresponding zinc-coordinating positions. Correlates pairwise RMSD_cat with
  |Δlog10(kcat/KM)|.
"""
import csv
import json
import math
from itertools import combinations
from pathlib import Path

import numpy as np

MBL_DIR    = Path(__file__).resolve().parent
STRUCT_DIR = MBL_DIR / "data" / "structures"
PLDDT_DIR  = MBL_DIR / "data" / "plddt"
KINETICS   = MBL_DIR / "mbl_kinetics.csv"
PLDDT_JSON = PLDDT_DIR / "plddt_summary.json"
RESULTS    = MBL_DIR / "results"
RESULTS.mkdir(exist_ok=True)

VARIANTS = [
    ("NDM-1", "3SPU"),
    ("CcrA",  "1ZNB"),
    ("L1",    "1SML"),
    ("VIM-2", "1KO3"),
    ("IMP-1", "1DDK"),
    ("BcII",  "1BMC"),
]
BINUCLEAR = ["NDM-1", "CcrA", "L1", "VIM-2", "IMP-1"]

# Zinc-coordinating residue positions — 1-indexed within chain A ATOM sequence
# (= Chai-1 output residue numbers, derived in step 6)
CATALYTIC = {
    "NDM-1": {78, 80, 82, 147, 166, 208},
    "CcrA":  {78, 80, 82, 141, 160, 202},
    "L1":    {83, 85, 87, 88,  159, 224},
    "VIM-2": {83, 85, 87, 148, 167, 209},
    "IMP-1": {76, 78, 80, 138, 157, 196},
    "BcII":  {72, 74, 135},
}

# Ordered lists for pairwise correspondence (Option B):
# [Zn1-His1, Zn1-His2, Zn1-Asp, Zn2-His, Zn2-Cys/His, Zn2-His-far]
CAT_LIST = {
    "NDM-1": [78,  80,  82,  147, 166, 208],
    "CcrA":  [78,  80,  82,  141, 160, 202],
    "L1":    [83,  85,  87,  88,  159, 224],
    "VIM-2": [83,  85,  87,  148, 167, 209],
    "IMP-1": [76,  78,  80,  138, 157, 196],
}

AA3TO1 = {
    'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E',
    'GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F',
    'PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M',
}


# ── Structure parsing ──────────────────────────────────────────────────────────

def extract_ca_crystal(pdb_path: Path) -> tuple[list[int], dict[int, np.ndarray]]:
    """Chain A Cα from crystal: returns (sorted_resnums, {resnum: xyz})."""
    coords = {}
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM") and line[21] == 'A' and line[12:16].strip() == 'CA':
            rn = int(line[22:26])
            coords[rn] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return sorted(coords), coords


def extract_ca_chai1(pdb_path: Path) -> dict[int, np.ndarray]:
    """Chai-1 predicted Cα: residues numbered 1-N."""
    coords = {}
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == 'CA':
            rn = int(line[22:26])
            coords[rn] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return coords


def extract_lig_chai1(pdb_path: Path) -> np.ndarray:
    """Return heavy-atom coordinates of the docked ligand (HETATM chain B), in record order."""
    coords = []
    for line in pdb_path.read_text().splitlines():
        if line.startswith("HETATM"):
            coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(coords)  # shape (N_heavy, 3)


def extract_sequence_from_crystal(pdb_path: Path) -> str:
    """One-letter sequence from chain A ATOM records (ordered by resnum)."""
    seen = {}
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM") and line[21] == 'A' and line[12:16].strip() == 'CA':
            rn = int(line[22:26])
            if rn not in seen:
                seen[rn] = AA3TO1.get(line[17:20].strip(), 'X')
    return "".join(seen[r] for r in sorted(seen))


# ── Algorithms ─────────────────────────────────────────────────────────────────

def kabsch_align(P: np.ndarray, Q: np.ndarray) -> tuple:
    """
    Align P onto Q (Kabsch). Returns (R, t, P_aligned, rmsd_all).
    Apply to new points: P_new_aligned = (R @ P_new.T).T + t
    """
    cP, cQ = P.mean(0), Q.mean(0)
    H = (P - cP).T @ (Q - cQ)
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    t = cQ - R @ cP
    Pa = (R @ P.T).T + t
    return R, t, Pa, float(np.sqrt(np.mean(np.sum((Pa - Q) ** 2, axis=1))))


def nw_align(s1: str, s2: str, match=1, mismatch=0, gap=-1) -> list[tuple[int, int]]:
    """Needleman-Wunsch global alignment. Returns list of (i, j) 0-indexed pairs (no gaps)."""
    m, n = len(s1), len(s2)
    sc = np.zeros((m + 1, n + 1))
    tr = np.zeros((m + 1, n + 1), dtype=np.int8)  # 0=diag,1=up,2=left
    for i in range(1, m + 1): sc[i, 0] = i * gap; tr[i, 0] = 1
    for j in range(1, n + 1): sc[0, j] = j * gap; tr[0, j] = 2
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            d = sc[i-1, j-1] + (match if s1[i-1] == s2[j-1] else mismatch)
            u = sc[i-1, j] + gap
            l = sc[i, j-1] + gap
            best = max(d, u, l)
            sc[i, j] = best
            tr[i, j] = 0 if best == d else (1 if best == u else 2)
    pairs, i, j = [], m, n
    while i > 0 or j > 0:
        if tr[i, j] == 0:
            pairs.append((i - 1, j - 1)); i -= 1; j -= 1
        elif tr[i, j] == 1:
            i -= 1
        else:
            j -= 1
    return list(reversed(pairs))


def spearman(xs, ys):
    from scipy.stats import spearmanr
    rho, p = spearmanr(xs, ys)
    return float(rho), float(p)


# ── Option A ───────────────────────────────────────────────────────────────────

def option_a() -> list[dict]:
    print("=" * 60)
    print("Option A: Predicted vs. crystal RMSD")
    print("=" * 60)
    results = []
    for variant, pdb_id in VARIANTS:
        crystal_pdb = STRUCT_DIR / f"{pdb_id}.pdb"
        chai1_pdb   = PLDDT_DIR  / f"{variant}.pdb"
        if not chai1_pdb.exists():
            print(f"  [{variant}] Chai-1 PDB missing — skipping"); continue

        sorted_resnums, crystal_coords = extract_ca_crystal(crystal_pdb)
        chai1_coords = extract_ca_chai1(chai1_pdb)
        N = len(sorted_resnums)

        # Build aligned arrays (index i → crystal resnum sorted_resnums[i-1])
        valid = [(i, sorted_resnums[i - 1])
                 for i in range(1, N + 1)
                 if i in chai1_coords and sorted_resnums[i - 1] in crystal_coords]
        if len(valid) < 10:
            print(f"  [{variant}] too few common Cα ({len(valid)}) — skipping"); continue

        seq_positions = [i for i, _ in valid]
        P = np.array([chai1_coords[i]   for i, _ in valid])
        Q = np.array([crystal_coords[r] for _, r in valid])

        R, t, P_aligned, rmsd_all = kabsch_align(P, Q)

        # RMSD_cat: catalytic subset
        cat_mask = [k for k, i in enumerate(seq_positions) if i in CATALYTIC[variant]]
        if cat_mask:
            rmsd_cat = float(np.sqrt(np.mean(
                np.sum((P_aligned[cat_mask] - Q[cat_mask]) ** 2, axis=1)
            )))
        else:
            rmsd_cat = None

        print(f"  [{variant}]  n_aligned={len(valid)}  RMSD_all={rmsd_all:.2f} Å"
              f"  RMSD_cat={rmsd_cat:.2f} Å")
        results.append({
            "variant":  variant,
            "n_aligned": len(valid),
            "rmsd_all": round(rmsd_all, 3),
            "rmsd_cat": round(rmsd_cat, 3) if rmsd_cat else None,
        })
    return results


# ── Option B ───────────────────────────────────────────────────────────────────

def option_b(kcat_km: dict) -> list[dict]:
    print("\n" + "=" * 60)
    print("Option B: Pairwise RMSD among 5 binuclear variants")
    print("=" * 60)

    # Pre-load sequences, Cα coords, and ligand coords
    seqs    = {}
    coords  = {}
    lig_xyz = {}
    for v, pdb_id in VARIANTS:
        if v not in BINUCLEAR: continue
        seqs[v]    = extract_sequence_from_crystal(STRUCT_DIR / f"{pdb_id}.pdb")
        coords[v]  = extract_ca_chai1(PLDDT_DIR / f"{v}.pdb")
        lig_xyz[v] = extract_lig_chai1(PLDDT_DIR / f"{v}.pdb")

    pairs_out = []
    for A, B in combinations(BINUCLEAR, 2):
        aligned_pairs = nw_align(seqs[A], seqs[B])
        # Convert 0-indexed alignment positions to 1-indexed Chai-1 residue numbers
        # (Chai-1 output is 1-indexed; alignment position i → Chai-1 residue i+1)
        common = [(i + 1, j + 1) for i, j in aligned_pairs
                  if (i + 1) in coords[A] and (j + 1) in coords[B]]
        if len(common) < 10:
            print(f"  {A} vs {B}: too few common Cα ({len(common)}) — skipping"); continue

        P = np.array([coords[A][i] for i, j in common])
        Q = np.array([coords[B][j] for i, j in common])
        R, t, _, rmsd_backbone = kabsch_align(P, Q)

        # RMSD_cat at the 6 biologically corresponding catalytic positions
        P_cat = np.array([coords[A][pos] for pos in CAT_LIST[A]])
        Q_cat = np.array([coords[B][pos] for pos in CAT_LIST[B]])
        P_cat_aligned = (R @ P_cat.T).T + t
        rmsd_cat = float(np.sqrt(np.mean(np.sum((P_cat_aligned - Q_cat) ** 2, axis=1))))

        # RMSD_lig: apply same Kabsch transform to ligand A, compare with ligand B
        ligA_aligned = (R @ lig_xyz[A].T).T + t
        ligB = lig_xyz[B]
        if len(ligA_aligned) == len(ligB) and len(ligA_aligned) > 0:
            rmsd_lig = float(np.sqrt(np.mean(np.sum((ligA_aligned - ligB) ** 2, axis=1))))
        else:
            rmsd_lig = None
            print(f"    WARNING: ligand atom count mismatch ({len(ligA_aligned)} vs {len(ligB)})")

        delta_log = abs(math.log10(kcat_km[A]) - math.log10(kcat_km[B]))

        lig_str = f"{rmsd_lig:.2f}" if rmsd_lig is not None else "N/A"
        print(f"  {A} vs {B}: n_common={len(common)}  "
              f"RMSD_cat={rmsd_cat:.2f} Å  RMSD_lig={lig_str} Å  "
              f"|Δlog(kcat/KM)|={delta_log:.3f}")
        pairs_out.append({
            "pair":          f"{A} / {B}",
            "n_common":      len(common),
            "rmsd_cat":      round(rmsd_cat, 3),
            "rmsd_lig":      round(rmsd_lig, 3) if rmsd_lig is not None else None,
            "delta_log_eff": round(delta_log, 3),
        })
    return pairs_out


# ── Report ─────────────────────────────────────────────────────────────────────

def build_report(a_results, b_results, plddt_data) -> str:
    lines = [
        "# MBL RMSD Validation Report",
        "",
        "## Option A — Chai-1 Predicted vs. Crystal Structure",
        "",
        "| Variant | n aligned | RMSD_all (Å) | RMSD_cat (Å) | pLDDT_cat |",
        "|---------|-----------|-------------|-------------|-----------|",
    ]
    for r in a_results:
        pcat = plddt_data.get(r["variant"], {}).get("plddt_cat", "—")
        lines.append(
            f"| {r['variant']} | {r['n_aligned']} | {r['rmsd_all']:.2f} | "
            f"{r['rmsd_cat']:.2f} | {pcat} |"
        )

    # Correlation: RMSD_cat vs pLDDT_cat
    rcat_vals = [r["rmsd_cat"] for r in a_results if r["rmsd_cat"] is not None and r["variant"] in plddt_data]
    pcat_vals = [plddt_data[r["variant"]]["plddt_cat"] for r in a_results if r["rmsd_cat"] is not None and r["variant"] in plddt_data]
    if len(rcat_vals) >= 4:
        rho, p = spearman(pcat_vals, rcat_vals)
        interp = "significant negative ✓" if rho < -0.5 and p < 0.05 else \
                 "moderate negative" if rho < -0.3 else "weak/no correlation"
        lines += [
            "",
            f"Spearman ρ(pLDDT_cat, RMSD_cat) = **{rho:+.3f}**, p = {p:.3f} ({interp})",
            "",
            "Expected: negative — high pLDDT_cat should predict low RMSD_cat (accurate prediction).",
        ]

    lines += [
        "",
        "## Option B — Pairwise RMSD Among 5 Binuclear Variants",
        "(BcII excluded — mononuclear active site.)",
        "",
        "| Pair | n common | RMSD_cat (Å) | RMSD_lig (Å) | |Δlog(kcat/KM)| |",
        "|------|---------|-------------|-------------|----------------|",
    ]
    for r in b_results:
        lig_str = f"{r['rmsd_lig']:.2f}" if r.get("rmsd_lig") is not None else "—"
        lines.append(
            f"| {r['pair']} | {r['n_common']} | {r['rmsd_cat']:.2f} | "
            f"{lig_str} | {r['delta_log_eff']:.3f} |"
        )

    if len(b_results) >= 4:
        def corr_row(metric_key, metric_label):
            vals = [r[metric_key] for r in b_results if r.get(metric_key) is not None]
            dlog_filt = [r["delta_log_eff"] for r in b_results if r.get(metric_key) is not None]
            if len(vals) < 4:
                return f"ρ({metric_label}, |Δlog kcat/KM|) — too few points"
            rho, p = spearman(vals, dlog_filt)
            interp = "significant positive ✓" if rho > 0.5 and p < 0.05 else \
                     "moderate positive" if rho > 0.3 else \
                     "negative (unexpected)" if rho < -0.3 else "weak/no correlation"
            return f"Spearman ρ({metric_label}, |Δlog kcat/KM|) = **{rho:+.3f}**, p = {p:.3f} ({interp})"

        lines += [
            "",
            corr_row("rmsd_cat", "RMSD_cat"),
            corr_row("rmsd_lig", "RMSD_lig"),
            "",
            "Expected: positive — structurally/positionally dissimilar active sites/ligands",
            "should differ more in catalytic efficiency.",
        ]

    lines += [
        "",
        "## Notes",
        "",
        "- Alignment uses all chain A Cα (Kabsch; Zd/ZN excluded).",
        "- Option A: Chai-1 residue i maps to the i-th unique resnum in crystal chain A.",
        "- Option B: NW sequence alignment finds common positions; RMSD_cat uses the 6",
        "  biologically corresponding zinc-coordinating Cα (Zn1-His1/His2/Asp,",
        "  Zn2-His/Cys/His) — no sequence alignment needed for catalytic positions.",
        "- RMSD_lig: same Kabsch rotation (from backbone alignment) is applied to ligand A;",
        "  RMSD computed against ligand B heavy atoms. Nitrocefin atom ordering is identical",
        "  across all Chai-1 predictions (same SMILES input, same seed).",
        "- BcII (mononuclear, 3 catalytic residues) excluded from Option B.",
    ]
    return "\n".join(lines) + "\n"


def scatter_plot(xs, ys, labels, xlabel, ylabel, title, out_path):
    try:
        import matplotlib; matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return
    rho, p = spearman(xs, ys)
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.scatter(xs, ys, s=80, zorder=3)
    for x, y, lbl in zip(xs, ys, labels):
        ax.annotate(lbl, (x, y), fontsize=7, xytext=(4, 3), textcoords="offset points")
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel)
    ax.set_title(f"{title}\nSpearman ρ = {rho:.3f}, p = {p:.3f} (n={len(xs)})")
    ax.grid(True, alpha=0.3); fig.tight_layout()
    fig.savefig(out_path, dpi=150); plt.close(fig)
    print(f"  Plot → {out_path}")


def main():
    # Load kinetics (kcat/KM for binuclear variants)
    kin = {r["variant"]: r for r in csv.DictReader(open(KINETICS))}
    kcat_km = {
        v: float(kin[v]["kcat_nitrocefin_s"]) / (float(kin[v]["km_nitrocefin_uM"]) * 1e-6)
        for v in BINUCLEAR if v in kin
    }

    # Load pLDDT summary
    plddt_data = {r["variant"]: r for r in json.loads(PLDDT_JSON.read_text())} \
        if PLDDT_JSON.exists() else {}

    # Run both options
    a_results = option_a()
    b_results = option_b(kcat_km)

    # Plots — Option A
    if a_results and plddt_data:
        common_a = [r for r in a_results if r["rmsd_cat"] is not None and r["variant"] in plddt_data]
        scatter_plot(
            [plddt_data[r["variant"]]["plddt_cat"] for r in common_a],
            [r["rmsd_cat"] for r in common_a],
            [r["variant"] for r in common_a],
            "pLDDT_cat", "RMSD_cat (Å)",
            "Option A: pLDDT_cat vs RMSD_cat (predicted vs crystal)",
            RESULTS / "rmsd_a_plddt_vs_rmsdcat.png"
        )

    # Plots — Option B
    if b_results:
        scatter_plot(
            [r["rmsd_cat"] for r in b_results],
            [r["delta_log_eff"] for r in b_results],
            [r["pair"] for r in b_results],
            "RMSD_cat (Å)", "|Δlog₁₀(kcat/KM)|",
            "Option B: Pairwise RMSD_cat vs functional divergence",
            RESULTS / "rmsd_b_rmsdcat_vs_delta_logeff.png"
        )
        lig_rows = [r for r in b_results if r.get("rmsd_lig") is not None]
        if lig_rows:
            scatter_plot(
                [r["rmsd_lig"] for r in lig_rows],
                [r["delta_log_eff"] for r in lig_rows],
                [r["pair"] for r in lig_rows],
                "RMSD_lig (Å)", "|Δlog₁₀(kcat/KM)|",
                "Option B: Pairwise RMSD_lig vs functional divergence",
                RESULTS / "rmsd_b_rmsdlig_vs_delta_logeff.png"
            )

    # Report
    report = build_report(a_results, b_results, plddt_data)
    path = RESULTS / "rmsd_report.md"
    path.write_text(report)
    print(f"\nReport → {path}")
    print("\n" + "=" * 60)
    print(report)

    # JSON summary
    (RESULTS / "rmsd_summary.json").write_text(json.dumps(
        {"option_a": a_results, "option_b": b_results}, indent=2
    ))


if __name__ == "__main__":
    main()
