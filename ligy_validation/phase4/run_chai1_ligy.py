#!/usr/bin/env python3
"""
Phase 4a — Chai-1 holo prediction for LigY WT + S222A + H223Q + R234K.

Inputs:
    phase4/ligy_variants.fasta  — 4 sequences (protein|LigY_WT, etc.)
    DCHM-HOPDA SMILES (hardcoded below)

Outputs:
    phase4/chai1_predictions/{variant}.pdb  — best Chai-1 ranked model

Usage (SLURM, chai1_env Python, GPU required):
    python3 run_chai1_ligy.py
"""
import json, sys, tempfile
from pathlib import Path

PHASE4   = Path(__file__).resolve().parent
FASTA    = PHASE4 / "ligy_variants.fasta"
OUTDIR   = PHASE4 / "chai1_predictions"
LOGFILE  = PHASE4 / "chai1_ligy_log.json"

# Correct DCHM-HOPDA SMILES (2-hydroxy enol form, InChIKey VZGTUGLDTXOTPI)
LIGAND_SMILES = "OC(=O)/C(O)=C/C(C(=O)O)=C/C(=O)c1c(O)c(OC)cc(C(=O)O)c1"

# Catalytic residue positions for pLDDT reporting (1-indexed in sequence = resnum - 0)
CATALYTIC_POS = {6, 8, 72, 179, 190, 222, 223, 234, 282}


def parse_fasta(path: Path) -> dict:
    seqs, header = {}, None
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            header = line[1:].split("|")[-1]   # e.g. "LigY_WT"
        else:
            seqs[header] = seqs.get(header, "") + line
    return seqs


def cif_to_pdb(cif_path: Path, out_pdb: Path):
    """Convert Chai-1 mmCIF output to PDB via gemmi."""
    import gemmi
    st = gemmi.read_structure(str(cif_path))
    st.write_pdb(str(out_pdb))


def extract_plddt(pdb_path: Path, cat_pos: set) -> tuple:
    """Read pLDDT (stored in B-factor column) from PDB, return (overall, catalytic)."""
    all_vals, cat_vals = [], []
    for line in pdb_path.read_text().splitlines():
        if not line.startswith("ATOM"):
            continue
        if line[12:16].strip() != "CA":
            continue
        try:
            resnum = int(line[22:26])
            bfac   = float(line[60:66])
        except ValueError:
            continue
        all_vals.append(bfac)
        if resnum in cat_pos:
            cat_vals.append(bfac)
    avg_all = round(sum(all_vals) / len(all_vals), 1) if all_vals else 0.0
    avg_cat = round(sum(cat_vals) / len(cat_vals), 1) if cat_vals else 0.0
    return avg_all, avg_cat


def main():
    from chai_lab.chai1 import run_inference

    assert FASTA.exists(), f"FASTA not found: {FASTA}"
    OUTDIR.mkdir(parents=True, exist_ok=True)

    seqs = parse_fasta(FASTA)
    print(f"Loaded {len(seqs)} variants: {list(seqs)}")
    print(f"Ligand SMILES: {LIGAND_SMILES}\n")

    results = []
    for i, (variant, sequence) in enumerate(seqs.items(), 1):
        out_pdb = OUTDIR / f"{variant}.pdb"

        if out_pdb.exists():
            print(f"[{i}/{len(seqs)}] {variant} — already exists, skipping")
            avg_all, avg_cat = extract_plddt(out_pdb, CATALYTIC_POS)
            results.append({"variant": variant, "plddt_overall": avg_all,
                            "plddt_catalytic": avg_cat, "status": "skipped"})
            continue

        print(f"[{i}/{len(seqs)}] {variant} ({len(sequence)} aa) — predicting holo...",
              flush=True)

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_fasta = Path(tmpdir) / "input.fasta"
            tmp_fasta.write_text(
                f">protein|{variant}\n{sequence}\n"
                f">ligand|DCHM_HOPDA\n{LIGAND_SMILES}\n"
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
                avg_all, avg_cat = extract_plddt(out_pdb, CATALYTIC_POS)
                print(f"  done — pLDDT_all={avg_all}, pLDDT_cat={avg_cat}")
                results.append({"variant": variant, "plddt_overall": avg_all,
                                "plddt_catalytic": avg_cat, "status": "ok"})

            except Exception as e:
                print(f"  FAILED — {e}")
                import traceback; traceback.print_exc()
                results.append({"variant": variant, "status": f"FAILED: {e}"})

    LOGFILE.write_text(json.dumps(results, indent=2))
    print(f"\nPDB files : {OUTDIR}/")
    print(f"Log       : {LOGFILE}")


if __name__ == "__main__":
    main()
