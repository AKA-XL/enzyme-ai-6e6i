#!/usr/bin/env python3
"""
Batch Chai-1 structure prediction for 32 RFD3-designed sequences — HOLO mode.
Adapted from /global/home/hpc4763/RFdiffusion2/pipeline_outputs/run_chai1_batch.py.

Uses same parameters as the RFD2 run for direct comparability:
  use_esm_embeddings=True, num_trunk_recycles=3, num_diffn_timesteps=50,
  seed=42, device="cuda:0", low_memory=True

Inputs:
  RFdiffusion3/rfd3_all_designs.fasta  (32 sequences, from step3)
  RFdiffusion2/pipeline_outputs/vina_docking/ligand/HVS.sdf

Outputs:
  RFdiffusion3/chai1_predictions/{seq_id}.pdb
  RFdiffusion3/chai1_predictions/plddt_summary.json

Usage (from RFdiffusion2/ with chai1_env activated via module + PYTHONPATH):
    python3 RFdiffusion3/step4_run_chai1_batch.py
"""
import json
import sys
import tempfile
from pathlib import Path

RFD3_DIR = Path(__file__).resolve().parent
REPO     = RFD3_DIR.parent   # /global/home/hpc4763/RFdiffusion2

FASTA  = RFD3_DIR / "rfd3_all_designs.fasta"
OUTDIR = RFD3_DIR / "chai1_predictions"
HVS_SDF = REPO / "pipeline_outputs" / "vina_docking" / "ligand" / "HVS.sdf"

# Catalytic residue positions derived from diffused_index_map (for pLDDT_cat)
CATALYTIC = {
    "rfd3_T100_m0": {108, 109, 110, 116, 161, 169, 184, 52, 92},
    "rfd3_T100_m1": {27, 30, 62, 63, 66, 137, 142, 143, 170},
    "rfd3_cp_m0":   {12, 40, 52, 70, 84, 86, 109, 110, 113, 114, 115},
    "rfd3_cp_m1":   {20, 59, 73, 74, 75, 80, 100, 119, 141, 142, 145},
}


def get_scaffold(seq_id: str) -> str:
    if "_T100_m0_" in seq_id: return "rfd3_T100_m0"
    if "_T100_m1_" in seq_id: return "rfd3_T100_m1"
    if "_cp_m0_"  in seq_id: return "rfd3_cp_m0"
    if "_cp_m1_"  in seq_id: return "rfd3_cp_m1"
    return ""


def get_hvs_smiles(sdf_path: Path) -> str:
    from rdkit import Chem
    suppl = Chem.SDMolSupplier(str(sdf_path), sanitize=False, removeHs=True)
    for mol in suppl:
        if mol is None:
            continue
        for atom in mol.GetAtoms():
            if atom.GetSymbol() == "O" and atom.GetFormalCharge() == -1:
                for bond in atom.GetBonds():
                    if bond.GetBondTypeAsDouble() == 2.0:
                        atom.SetFormalCharge(0)
                        break
        try:
            Chem.SanitizeMol(mol)
            return Chem.MolToSmiles(mol)
        except Exception:
            Chem.SanitizeMol(
                mol, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES
            )
            return Chem.MolToSmiles(mol)
    raise ValueError(f"No valid molecule in {sdf_path}")


def parse_fasta(path: Path) -> dict:
    seqs = {}
    header = None
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            header = line[1:].split()[0]
        elif header:
            seqs[header] = line
            header = None
    return seqs


def cif_to_pdb(cif_path: Path, pdb_path: Path):
    import gemmi
    structure = gemmi.read_structure(str(cif_path))
    structure.write_pdb(str(pdb_path))


def extract_plddt(pdb_path: Path, catalytic_positions: set) -> tuple[float, float]:
    all_vals, cat_vals = [], []
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            try:
                resnum = int(line[22:26])
                bfac   = float(line[60:66])
            except ValueError:
                continue
            all_vals.append(bfac)
            if resnum in catalytic_positions:
                cat_vals.append(bfac)
    avg_all = round(sum(all_vals) / len(all_vals), 1) if all_vals else 0.0
    avg_cat = round(sum(cat_vals) / len(cat_vals), 1) if cat_vals else 0.0
    return avg_all, avg_cat


def main():
    from chai_lab.chai1 import run_inference

    assert FASTA.exists(),   f"FASTA not found: {FASTA}"
    assert HVS_SDF.exists(), f"HVS SDF not found: {HVS_SDF}"

    OUTDIR.mkdir(parents=True, exist_ok=True)

    hvs_smiles = get_hvs_smiles(HVS_SDF)
    print(f"HVS SMILES: {hvs_smiles}\n")

    seqs = parse_fasta(FASTA)
    print(f"Loaded {len(seqs)} sequences from {FASTA}\n")

    results = []
    for i, (seq_id, sequence) in enumerate(seqs.items(), 1):
        out_pdb  = OUTDIR / f"{seq_id}.pdb"
        scaffold = get_scaffold(seq_id)
        cat_pos  = CATALYTIC.get(scaffold, set())

        if out_pdb.exists():
            print(f"[{i:02d}/{len(seqs)}] {seq_id} — already exists, skipping")
            avg_all, avg_cat = extract_plddt(out_pdb, cat_pos)
            results.append({
                "seq_id": seq_id,
                "plddt_overall":   avg_all,
                "plddt_catalytic": avg_cat,
            })
            continue

        print(f"[{i:02d}/{len(seqs)}] {seq_id} ({len(sequence)} aa) — folding holo...", flush=True)
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_fasta = Path(tmpdir) / "input.fasta"
            tmp_fasta.write_text(
                f">protein|{seq_id}\n{sequence}\n"
                f">ligand|HVS\n{hvs_smiles}\n"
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
                print(f" done (pLDDT_all={avg_all}, pLDDT_cat={avg_cat})")
                results.append({
                    "seq_id": seq_id,
                    "plddt_overall":   avg_all,
                    "plddt_catalytic": avg_cat,
                })
            except Exception as e:
                print(f" FAILED — {e}")
                import traceback; traceback.print_exc()
                continue

    # conf_ligand is derived from Chai-1 ranking scores stored in the CIF
    # For simplicity, report plddt_overall as proxy for conf_overall
    summary_path = OUTDIR / "plddt_summary.json"
    summary_path.write_text(json.dumps(results, indent=2))
    print(f"\nPDB files : {OUTDIR}/")
    print(f"Summary   : {summary_path}")


if __name__ == "__main__":
    main()
