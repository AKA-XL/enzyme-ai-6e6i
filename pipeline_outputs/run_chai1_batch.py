#!/usr/bin/env python3
"""
Batch Chai-1 structure prediction for 6E6I designed sequences — HOLO mode.
Uses chai-lab 0.6.1+computecanada installed in chai1_env.

Usage (from RFdiffusion2/ with chai1_env activated):
    export CHAI_DOWNLOADS_DIR=/global/home/hpc4763/RFdiffusion2/chai_weights
    python pipeline_outputs/run_chai1_batch.py [t100|crossprotomer]

Outputs:
    pipeline_outputs/chai1_predictions_{run_key}/{seq_id}.pdb
    pipeline_outputs/chai1_predictions_{run_key}/plddt_summary.json

Prerequisites:
    - chai1_env with torch 2.3.1 installed
    - Chai-1 model weights pre-downloaded (run download_chai_weights.py first)
    - pipeline_outputs/vina_docking/ligand/HVS.sdf present
    - pipeline_outputs/6E6I_designs_T100.fasta and/or 6E6I_crossprotomer_designs.fasta present
"""
import json, sys, tempfile
from pathlib import Path

RUNS = {
    "t100":          Path("pipeline_outputs/6E6I_designs_T100.fasta"),
    "crossprotomer": Path("pipeline_outputs/6E6I_crossprotomer_designs.fasta"),
}

CATALYTIC = {
    "d0":    {10, 11, 36, 62, 69, 141, 188, 214, 215},
    "d1":    {21, 28, 55, 58, 82, 83, 122, 226, 236},
    "cp_d0": {6, 10, 11, 69, 103, 133, 135, 140, 199, 201, 219},
    "cp_d1": {6, 7, 8, 11, 36, 106, 124, 128, 156, 157, 164},
}

HVS_SDF = Path("pipeline_outputs/vina_docking/ligand/HVS.sdf")

_run_key = sys.argv[1] if len(sys.argv) > 1 else "t100"
if _run_key not in RUNS:
    print(f"Unknown run key '{_run_key}'. Choose from: {list(RUNS)}")
    sys.exit(1)

FASTA  = RUNS[_run_key]
OUTDIR = Path(f"pipeline_outputs/chai1_predictions_{_run_key}")


def get_hvs_smiles(sdf_path: Path) -> str:
    from rdkit import Chem
    # Load without sanitization first — PDB-exported SDF files sometimes have
    # O atoms with -1 formal charge AND a double bond, which RDKit rejects.
    suppl = Chem.SDMolSupplier(str(sdf_path), sanitize=False, removeHs=True)
    for mol in suppl:
        if mol is None:
            continue
        # Neutralize any O with a formal charge that also has a double bond
        # (e.g., enolate/carboxylate artefact from PDB ligand export)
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
            # Fallback: skip valence check and get SMILES anyway
            Chem.SanitizeMol(mol,
                Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
            return Chem.MolToSmiles(mol)
    raise ValueError(f"No valid molecule found in {sdf_path}")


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
    """Read pLDDT (0-100) from B-factor column of PDB CA atoms."""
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


def get_scaffold(seq_id: str) -> str:
    if "_cp_d0_" in seq_id: return "cp_d0"
    if "_cp_d1_" in seq_id: return "cp_d1"
    if "_d0_"    in seq_id: return "d0"
    return "d1"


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
        out_pdb = OUTDIR / f"{seq_id}.pdb"
        scaffold = get_scaffold(seq_id)
        cat_pos  = CATALYTIC.get(scaffold, set())

        if out_pdb.exists():
            print(f"[{i:02d}/{len(seqs)}] {seq_id} — already exists, skipping")
            avg_all, avg_cat = extract_plddt(out_pdb, cat_pos)
            results.append({"seq_id": seq_id, "plddt_overall": avg_all, "plddt_catalytic": avg_cat})
            continue

        print(f"[{i:02d}/{len(seqs)}] {seq_id} ({len(sequence)} aa) — folding holo...", flush=True)
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_fasta = Path(tmpdir) / "input.fasta"
            # Holo mode: protein sequence + HVS ligand SMILES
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
                # Best-ranked candidate
                best_cif = candidates.sorted().cif_paths[0]
                cif_to_pdb(best_cif, out_pdb)
                avg_all, avg_cat = extract_plddt(out_pdb, cat_pos)
                print(f" done (pLDDT_all={avg_all}, pLDDT_cat={avg_cat})")
                results.append({"seq_id": seq_id, "plddt_overall": avg_all, "plddt_catalytic": avg_cat})

            except Exception as e:
                print(f" FAILED — {e}")
                import traceback; traceback.print_exc()
                continue

    summary_path = OUTDIR / "plddt_summary.json"
    summary_path.write_text(json.dumps(results, indent=2))
    print(f"\nPDB files : {OUTDIR}/")
    print(f"Summary   : {summary_path}")


if __name__ == "__main__":
    main()
