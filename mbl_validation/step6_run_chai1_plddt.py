#!/usr/bin/env python3
"""
Step 6: Chai-1 holo prediction for the 6 MEDIUM+ confidence MBL variants.

Follows RFD3 step4_run_chai1_batch.py exactly for comparability:
  - Holo mode: protein sequence + nitrocefin SMILES
  - use_esm_embeddings=True, num_trunk_recycles=3, num_diffn_timesteps=50
  - seed=42, device="cuda:0", low_memory=True

Protein sequences are extracted from chain A ATOM records of the crystal structures
(mature protein only — signal peptide absent from crystal).

pLDDT_cat = mean pLDDT at Cα of zinc-coordinating residues.
Positions are 1-indexed within the chain A ATOM sequence (= Chai-1 output numbering).

Outputs:
  data/plddt/{variant}.pdb
  data/plddt/plddt_summary.json
"""
import json
import sys
import tempfile
from pathlib import Path

MBL_DIR    = Path(__file__).resolve().parent
STRUCT_DIR = MBL_DIR / "data" / "structures"
OUTDIR     = MBL_DIR / "data" / "plddt"

NITROCEFIN_SMILES = (
    "C1C(=C(N2[C@H](S1)[C@@H](C2=O)NC(=O)CC3=CC=CS3)C(=O)O)"
    "/C=C/C4=C(C=C(C=C4)[N+](=O)[O-])[N+](=O)[O-]"
)

VARIANTS = [
    ("NDM-1", "3SPU"),
    ("CcrA",  "1ZNB"),
    ("L1",    "1SML"),
    ("VIM-2", "1KO3"),
    ("IMP-1", "1DDK"),
    ("BcII",  "1BMC"),
]

# Zinc-coordinating residue positions (1-indexed within chain A ATOM sequence).
# Derived from crystal structures: residues with N/O/S within 2.8 Å of active-site Zn.
# Residue types at these positions:
#   NDM-1/CcrA/VIM-2/IMP-1: H H D H C H  (B1 binuclear)
#   L1:                      H H D H H H  (B3 binuclear)
#   BcII:                    H H H        (B1 mononuclear in 1BMC)
CATALYTIC = {
    "NDM-1": {78, 80, 82, 147, 166, 208},
    "CcrA":  {78, 80, 82, 141, 160, 202},
    "L1":    {83, 85, 87, 88, 159, 224},
    "VIM-2": {83, 85, 87, 148, 167, 209},
    "IMP-1": {76, 78, 80, 138, 157, 196},
    "BcII":  {72, 74, 135},
}

AA3TO1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
    'MSE': 'M', 'SEC': 'U', 'PYL': 'O',
}


def extract_chain_a_sequence(pdb_path: Path) -> str:
    """Return one-letter sequence of chain A from ATOM records (ordered by resnum)."""
    seen = {}
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM") and line[21] == 'A' and line[12:16].strip() == 'CA':
            resnum  = int(line[22:26])
            resname = line[17:20].strip()
            if resnum not in seen:
                seen[resnum] = AA3TO1.get(resname, 'X')
    return "".join(seen[r] for r in sorted(seen))


def cif_to_pdb(cif_path: Path, pdb_path: Path):
    import gemmi
    structure = gemmi.read_structure(str(cif_path))
    structure.write_pdb(str(pdb_path))


def extract_plddt(pdb_path: Path, cat_positions: set) -> tuple[float, float]:
    all_vals, cat_vals = [], []
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            try:
                resnum = int(line[22:26])
                bfac   = float(line[60:66])
            except ValueError:
                continue
            all_vals.append(bfac)
            if resnum in cat_positions:
                cat_vals.append(bfac)
    avg_all = round(sum(all_vals) / len(all_vals), 2) if all_vals else 0.0
    avg_cat = round(sum(cat_vals) / len(cat_vals), 2) if cat_vals else 0.0
    return avg_all, avg_cat


def main():
    from chai_lab.chai1 import run_inference

    OUTDIR.mkdir(parents=True, exist_ok=True)

    results = []
    for variant, pdb_id in VARIANTS:
        out_pdb  = OUTDIR / f"{variant}.pdb"
        cat_pos  = CATALYTIC[variant]
        sequence = extract_chain_a_sequence(STRUCT_DIR / f"{pdb_id}.pdb")

        if out_pdb.exists():
            print(f"[{variant}] already exists — extracting pLDDT")
            avg_all, avg_cat = extract_plddt(out_pdb, cat_pos)
            print(f"  pLDDT_overall={avg_all}  pLDDT_cat={avg_cat}")
            results.append({"variant": variant, "pdb_id": pdb_id,
                            "seq_len": len(sequence),
                            "plddt_overall": avg_all, "plddt_cat": avg_cat})
            continue

        print(f"[{variant}] ({pdb_id}, {len(sequence)} aa) — folding holo...", flush=True)
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_fasta = Path(tmpdir) / "input.fasta"
            tmp_fasta.write_text(
                f">protein|{variant}\n{sequence}\n"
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
                avg_all, avg_cat = extract_plddt(out_pdb, cat_pos)
                print(f"  done — pLDDT_overall={avg_all}  pLDDT_cat={avg_cat}")
                results.append({"variant": variant, "pdb_id": pdb_id,
                                "seq_len": len(sequence),
                                "plddt_overall": avg_all, "plddt_cat": avg_cat})
            except Exception as e:
                print(f"  FAILED — {e}")
                import traceback; traceback.print_exc()

    summary_path = OUTDIR / "plddt_summary.json"
    summary_path.write_text(json.dumps(results, indent=2))
    print(f"\nPDB files  : {OUTDIR}/")
    print(f"Summary    : {summary_path}")


if __name__ == "__main__":
    main()
