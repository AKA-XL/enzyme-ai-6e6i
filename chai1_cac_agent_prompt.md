# Agent Prompt: Set up Chai-1 on Queen's CAC for 6E6I Enzyme Design Validation

## Background

I am running an enzyme design pipeline on the `QCSB/enzyme-ai` GitHub repo (local path: `D:\RFdiffusion2\` on Windows, accessed in WSL as `/mnt/d/RFdiffusion2/`). The pipeline is:

**RFdiffusion2 → LigandMPNN → ESMFold (apo) → AutoDock Vina**

I now want to add **Chai-1** as an alternative to ESMFold. The key difference: ESMFold predicts the apo (ligand-free) structure from sequence only. Chai-1 can predict the **holo (ligand-bound)** structure by accepting both a protein sequence and a ligand SMILES simultaneously. This directly validates whether the designed binding pocket actually accommodates the HVS ligand, rather than relying on the apo structure as a proxy.

---

## What needs to be done

1. Adapt the existing `run_chai1_batch.py` (see below) to run in **holo mode** — currently it folds protein only (no ligand). For holo prediction, Chai-1 requires the FASTA to include the ligand as a second entity:
   ```
   >protein|seq_id
   AMINO_ACID_SEQUENCE
   >ligand|HVS
   SMILES_STRING_FOR_HVS
   ```
   The HVS ligand SDF is at `pipeline_outputs/vina_docking/ligand/HVS.sdf` — extract the SMILES from it.

2. Write a **SLURM job script** for Queen's University CAC cluster (https://info.cac.queensu.ca/). The cluster uses SLURM and has GPU nodes. The job must run Chai-1 on all 32 designed sequences (16 from T100 run + 16 from cross-protomer run).

3. Chai-1 is available as an Apptainer SIF at `/mnt/d/RFdiffusion2/rf_diffusion/exec/chai.sif` on the local machine. Figure out whether to transfer this SIF to CAC or install `chai-lab` directly via pip into a conda environment on CAC.

---

## Key files

| File | Purpose |
|---|---|
| `pipeline_outputs/run_chai1_batch.py` | Existing Chai-1 batch script (currently APO only — needs holo fix) |
| `pipeline_outputs/6E6I_designs_T100.fasta` | 16 sequences from T100 RFdiffusion2 run |
| `pipeline_outputs/6E6I_crossprotomer_designs.fasta` | 16 sequences from cross-protomer run |
| `pipeline_outputs/vina_docking/ligand/HVS.sdf` | HVS ligand structure (source of SMILES) |
| `rf_diffusion/exec/chai.sif` | Apptainer image with chai-lab installed (on local machine) |

---

## Existing `run_chai1_batch.py` (full content)

```python
#!/usr/bin/env python3
"""
Batch Chai-1 structure prediction for 6E6I designed sequences.
Runs locally via chai.sif — no external API required.

Usage (from repo root in WSL via chai.sif):
    apptainer exec --nv --bind /mnt/d:/mnt/d \
        /mnt/d/RFdiffusion2/rf_diffusion/exec/chai.sif \
        python3 pipeline_outputs/run_chai1_batch.py [t100|crossprotomer]

Outputs:
    pipeline_outputs/chai1_predictions_{run_key}/{seq_id}.pdb
    pipeline_outputs/chai1_predictions_{run_key}/plddt_summary.json
"""
import json, shutil, sys, tempfile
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

_run_key = sys.argv[1] if len(sys.argv) > 1 else "t100"
if _run_key not in RUNS:
    print(f"Unknown run key '{_run_key}'. Choose from: {list(RUNS)}")
    sys.exit(1)

FASTA  = RUNS[_run_key]
OUTDIR = Path(f"pipeline_outputs/chai1_predictions_{_run_key}")


def parse_fasta(path):
    seqs = {}
    header = None
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            header = line[1:].split()[0]
        elif header:
            seqs[header] = line
            header = None
    return seqs


def extract_plddt(pdb_path, catalytic_positions):
    all_vals, cat_vals = [], []
    for line in Path(pdb_path).read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            try:
                resnum = int(line[22:26])
                bfac   = float(line[60:66])
            except ValueError:
                continue
            all_vals.append(bfac)
            if resnum in catalytic_positions:
                cat_vals.append(bfac)
    avg_all = sum(all_vals) / len(all_vals) if all_vals else 0.0
    avg_cat = sum(cat_vals) / len(cat_vals) if cat_vals else 0.0
    return round(avg_all, 1), round(avg_cat, 1)


def get_scaffold(seq_id):
    if "_cp_d0_" in seq_id: return "cp_d0"
    elif "_cp_d1_" in seq_id: return "cp_d1"
    elif "_d0_" in seq_id: return "d0"
    return "d1"


def main():
    from chai_lab.chai1 import run_inference
    import torch

    OUTDIR.mkdir(parents=True, exist_ok=True)
    device = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")

    seqs = parse_fasta(FASTA)
    print(f"Loaded {len(seqs)} sequences from {FASTA}\n")

    results = []
    for i, (seq_id, sequence) in enumerate(seqs.items(), 1):
        out_pdb = OUTDIR / f"{seq_id}.pdb"

        if out_pdb.exists():
            print(f"[{i:02d}/{len(seqs)}] {seq_id} — already exists, skipping")
            pdb_text = out_pdb.read_text()
        else:
            print(f"[{i:02d}/{len(seqs)}] {seq_id} ({len(sequence)} aa) — folding...", flush=True)
            with tempfile.TemporaryDirectory() as tmpdir:
                tmp_fasta = Path(tmpdir) / "input.fasta"
                # CURRENT (APO): protein only — NEEDS LIGAND ADDED FOR HOLO
                tmp_fasta.write_text(f">protein|{seq_id}\n{sequence}\n")
                chai_outdir = Path(tmpdir) / "chai_out"
                chai_outdir.mkdir()
                try:
                    paths = run_inference(
                        fasta_file=tmp_fasta,
                        output_dir=chai_outdir,
                        use_esm_embeddings=True,
                        num_trunk_recycles=3,
                        num_diffn_timesteps=50,
                        seed=42,
                        device=device,
                    )
                    if paths:
                        shutil.copy(paths[0], out_pdb)
                        print(" done")
                        pdb_text = out_pdb.read_text()
                    else:
                        print(" FAILED — no output")
                        continue
                except Exception as e:
                    print(f" FAILED — {e}")
                    continue

        scaffold = get_scaffold(seq_id)
        cat_pos  = CATALYTIC.get(scaffold, set())
        avg_all, avg_cat = extract_plddt(out_pdb, cat_pos)
        results.append({"seq_id": seq_id, "plddt_overall": avg_all, "plddt_catalytic": avg_cat})

    summary_path = OUTDIR / "plddt_summary.json"
    summary_path.write_text(json.dumps(results, indent=2))
    print(f"\nPDB files : {OUTDIR}/")
    print(f"Summary   : {summary_path}")


if __name__ == "__main__":
    main()
```

**Critical issue to fix:** The line `tmp_fasta.write_text(f">protein|{seq_id}\n{sequence}\n")` must also append `>ligand|HVS\n{HVS_SMILES}\n` for holo prediction. The SMILES should be extracted from `pipeline_outputs/vina_docking/ligand/HVS.sdf`.

---

## Technical notes on Chai-1

- **GPU required** — needs CUDA; `run_inference(..., device=torch.device("cuda:0"))`
- **`use_esm_embeddings=True`** (currently hardcoded) — requires ESM2 weights to be downloaded on first run; on CAC they may need internet access or pre-downloaded weights. If no internet is available on compute nodes, weights must be pre-fetched on a login node.
- **pLDDT scale**: Chai-1 outputs **0–100** in the B-factor column (unlike the ESMFold public API which returns 0–1). The thresholds in `extract_plddt` already use 70/80, which is correct for Chai-1.
- **Output**: one PDB per sequence; Chai-1 writes `pred.model_idx_0.pdb` into its output dir — the script copies this to `{seq_id}.pdb`.
- **Memory**: ~8–12 GB GPU RAM per sequence at default settings (3 trunk recycles, 50 diffusion steps).
- **Time estimate**: ~3–5 min per sequence on a modern GPU; 32 sequences total → ~2–3 hours wall time.

---

## Desired output structure (must match existing ESMFold pipeline)

```
pipeline_outputs/chai1_predictions_t100/
    6E6I_T100_d0_s0.pdb
    6E6I_T100_d0_s1.pdb
    ...
    plddt_summary.json   <- [{seq_id, plddt_overall, plddt_catalytic}, ...]

pipeline_outputs/chai1_predictions_crossprotomer/
    6E6I_cp_d0_s0.pdb
    ...
    plddt_summary.json
```

The `plddt_summary.json` format must match the ESMFold version exactly so that downstream scripts (`compute_rmsd.py`, `print_scores.py`) can consume it with minimal changes.

---

## What to produce

1. **Updated `run_chai1_batch.py`** — holo mode with HVS SMILES included in the per-sequence FASTA
2. **SLURM job script** for CAC — check CAC docs at https://info.cac.queensu.ca/ for correct partition names, GPU node specs, module system, and Apptainer/Singularity availability
3. **Brief setup instructions** — how to transfer files to CAC and submit the job
