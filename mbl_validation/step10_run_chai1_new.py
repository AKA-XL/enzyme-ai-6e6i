#!/usr/bin/env python3
"""
Step 10: Chai-1 holo predictions for 5 new B1 MBL variants.

Variants: NDM-4, VIM-1, SPM-1, GIM-1, VIM-4
Sequences extracted from crystal chain-A ATOM records (mature protein only).
Catalytic positions (Zn-coordinating residues) detected by NW alignment to
the NDM-1 reference sequence (same 6-position scheme: Zn1-His/His/Asp,
Zn2-His/Cys/His).

Follows step 6 settings exactly for comparability:
  use_esm_embeddings=True, num_trunk_recycles=3, num_diffn_timesteps=50,
  seed=42, device="cuda:0", low_memory=True

Outputs:
  data/plddt/{variant}.pdb        — best Chai-1 model (holo)
  data/plddt/plddt_summary_new.json
"""

import json
import sys
import tempfile
from pathlib import Path

import numpy as np

MBL_DIR    = Path(__file__).resolve().parent
STRUCT_DIR = MBL_DIR / "data" / "structures"
OUTDIR     = MBL_DIR / "data" / "plddt"

NITROCEFIN_SMILES = (
    "C1C(=C(N2[C@H](S1)[C@@H](C2=O)NC(=O)CC3=CC=CS3)C(=O)O)"
    "/C=C/C4=C(C=C(C=C4)[N+](=O)[O-])[N+](=O)[O-]"
)

NEW_VARIANTS = [
    ("NDM-4", "4TYF"),
    ("VIM-1", "5N5G"),
    ("SPM-1", "2FHX"),
    ("GIM-1", "2YNT"),
    ("VIM-4", "2WHG"),
]

# Catalytic positions verified directly from crystal Zn coordination (≤3.5 Å cutoff).
# 1-indexed within chain-A ATOM sequence = Chai-1 output residue numbering.
# SPM-1 (2FHX) is mononuclear in the crystal (one Zn per chain, chains A and B
# are 20 Å apart); only 3 first-shell protein ligands identified — analogous to
# BcII (1BMC).  SPM-1 is included in the mock test with its 3 available positions.
CRYSTAL_CAT = {
    "NDM-4": [80,  82,  84,  149, 168, 210],   # H H D H C H  ✓
    "VIM-1": [88,  90,  92,  153, 172, 214],   # H H D H C H  ✓
    "SPM-1": [74,  76,  154],                  # H H H only (mononuclear 2FHX)
    "GIM-1": [77,  79,  81,  139, 158, 200],   # H H D H C H  ✓
    "VIM-4": [83,  85,  87,  148, 167, 209],   # H H D H C H  ✓
}

AA3TO1 = {
    'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E',
    'GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F',
    'PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M',
}


# ── Parsers ────────────────────────────────────────────────────────────────────

def extract_chain_a(pdb_path: Path) -> tuple[list[int], dict, str]:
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


def extract_plddt(pdb_path: Path, cat_positions: set) -> tuple[float, float]:
    """Return (plddt_overall, plddt_cat) from Chai-1 B-factor column."""
    all_v, cat_v = [], []
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            rn   = int(line[22:26])
            bfac = float(line[60:66])
            all_v.append(bfac)
            if rn in cat_positions:
                cat_v.append(bfac)
    avg_all = round(sum(all_v) / len(all_v), 2) if all_v else 0.0
    avg_cat = round(sum(cat_v) / len(cat_v), 2) if cat_v else 0.0
    return avg_all, avg_cat


def cif_to_pdb(cif_path: Path, pdb_path: Path):
    import gemmi
    structure = gemmi.read_structure(str(cif_path))
    structure.write_pdb(str(pdb_path))


# ── Catalytic position detection ───────────────────────────────────────────────

def nw_align(s1: str, s2: str, match=1, mismatch=0, gap=-1) -> list[tuple[int, int]]:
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


def find_catalytic_positions(variant_seq: str, ndm1_seq: str) -> list[int]:
    """
    NW-align variant_seq to NDM-1 and return the 1-indexed positions in
    variant_seq that correspond to NDM-1's 6 catalytic positions.
    Returns list of 6 ints (1-indexed, same numbering as Chai-1 output).
    """
    ndm1_cat_0idx = {p - 1 for p in NDM1_CAT_1IDX}  # 0-indexed
    pairs = nw_align(variant_seq, ndm1_seq)
    # pairs: (i, j) — 0-indexed positions in (variant, NDM-1)
    j_to_i = {j: i for i, j in pairs}
    cat_positions = []
    for j0 in sorted(ndm1_cat_0idx):
        if j0 in j_to_i:
            cat_positions.append(j_to_i[j0] + 1)  # convert to 1-indexed
        else:
            cat_positions.append(None)
    return cat_positions


# ── Main ───────────────────────────────────────────────────────────────────────

def main():
    from chai_lab.chai1 import run_inference

    OUTDIR.mkdir(parents=True, exist_ok=True)

    print("Catalytic positions sourced from crystal Zn-coordination analysis.\n")

    results = []
    for variant, pdb_id in NEW_VARIANTS:
        out_pdb = OUTDIR / f"{variant}.pdb"

        # Extract mature sequence from crystal ATOM records
        rns, _, seq = extract_chain_a(STRUCT_DIR / f"{pdb_id}.pdb")
        print(f"[{variant}/{pdb_id}]  {len(seq)} residues")

        # Use crystal-verified catalytic positions
        cat_pos_list = CRYSTAL_CAT[variant]
        cat_positions = set(cat_pos_list)
        print(f"  Catalytic positions (crystal-verified, 1-idx): {cat_pos_list}")
        for pos in cat_pos_list:
            print(f"    pos={pos}  aa={seq[pos-1]}")
        if variant == "SPM-1":
            print(f"  NOTE: SPM-1 mononuclear in 2FHX — 3 positions only")

        # Run Chai-1 (or reload if already done)
        if out_pdb.exists():
            print(f"  already exists — extracting pLDDT only")
            avg_all, avg_cat = extract_plddt(out_pdb, cat_positions)
        else:
            print(f"  folding holo ...", flush=True)
            with tempfile.TemporaryDirectory() as tmpdir:
                tmp_fasta = Path(tmpdir) / "input.fasta"
                tmp_fasta.write_text(
                    f">protein|{variant}\n{seq}\n"
                    f">ligand|nitrocefin\n{NITROCEFIN_SMILES}\n"
                )
                chai_outdir = Path(tmpdir) / "chai_out"
                chai_outdir.mkdir()
                try:
                    candidates = run_inference(
                        fasta_file=tmp_fasta,
                        output_dir=chai_outdir,
                        use_esm_embeddings=True,
                        num_trunk_recycles=3,
                        num_diffn_timesteps=50,
                        seed=42,
                        device="cuda:0",
                        low_memory=True,
                    )
                    best_cif = candidates.sorted().cif_paths[0]
                    cif_to_pdb(best_cif, out_pdb)
                    avg_all, avg_cat = extract_plddt(out_pdb, cat_positions)
                    print(f"  done")
                except Exception as e:
                    print(f"  FAILED: {e}")
                    import traceback; traceback.print_exc()
                    continue

        print(f"  pLDDT_overall={avg_all}  pLDDT_cat={avg_cat}\n")
        results.append({
            "variant":          variant,
            "pdb_id":           pdb_id,
            "seq_len":          len(seq),
            "cat_positions":    cat_pos_list,
            "plddt_overall":    avg_all,
            "plddt_cat":        avg_cat,
        })

    summary_path = OUTDIR / "plddt_summary_new.json"
    summary_path.write_text(json.dumps(results, indent=2))
    print(f"Summary → {summary_path}")


if __name__ == "__main__":
    main()
