---
description: Run LigandMPNN sequence design on RFdiffusion2 backbone outputs for the 6E6I enzyme design pipeline. Covers both T100 and cross-protomer runs.
---

# Run LigandMPNN on 6E6I Backbone Designs

This skill runs LigandMPNN sequence design on RFdiffusion2-generated backbone PDB files.
It replicates the exact parameters used in the local pipeline run.

## Pipeline context

LigandMPNN is Step 2 of the pipeline:
```
RFdiffusion2 → [LigandMPNN] → ESMFold → Vina
```

Input:  backbone PDBs + matching `.trb` files from RFdiffusion2
Output: designed sequences as `.fa` files in `ligmpnn/seqs/`

## Required files (from this repo)

| File | Role |
|---|---|
| `rf_diffusion/benchmark/util/parse_multiple_chains_ligand.py` | Custom ligand-aware PDB parser |
| `rf_diffusion/benchmark/mpnn_designs.py` | Orchestration script (Hydra-based) |

The backbone PDB and `.trb` files live in:
- T100:          `pipeline_outputs/2026-04-25_23-11-11_6E6I_design/ligmpnn/backbones/`
- Cross-protomer: (equivalent directory under the cross-protomer run folder)

## Step 1 — Parse backbones

Run `parse_multiple_chains_ligand.py` once per batch of backbones.
This reads the `.trb` files to identify which residue positions to fix (the guidepost/contig residues).

```bash
# Write a file listing all backbone PDBs to process
ls /path/to/backbones/*.pdb > backbone_list.txt

python rf_diffusion/benchmark/util/parse_multiple_chains_ligand.py \
    --input_files backbone_list.txt \
    --datadir     /path/to/backbones \
    --output_parsed      ligmpnn/pdbs_0.jsonl \
    --output_fixed_pos   ligmpnn/pdbs_position_fixed_0.jsonl
```

The parser reads each `.trb` alongside its `.pdb` to extract `con_hal_pdb_idx`
(the contig residue indices on Chain A that must be fixed during MPNN design).

## Step 2 — Run LigandMPNN

```bash
python /path/to/ligandMPNN/protein_mpnn_run.py \
    --model_name          "v_32_020" \
    --jsonl_path          ligmpnn/pdbs_0.jsonl \
    --fixed_positions_jsonl ligmpnn/pdbs_position_fixed_0.jsonl \
    --out_folder          ligmpnn/ \
    --num_seq_per_target  8 \
    --sampling_temp       "0.1" \
    --batch_size          8 \
    --omit_AAs            XC
```

### Parameter notes

| Parameter | Value | Why |
|---|---|---|
| `--model_name` | `v_32_020` | LigandMPNN model (NOT `v_48_020` which is plain ProteinMPNN) |
| `--num_seq_per_target` | `8` | 8 sequences per backbone → 16 total per run (2 backbones × 8) |
| `--sampling_temp` | `0.1` | Low temperature = conservative/high-confidence designs |
| `--batch_size` | `8` | Match num_seq_per_target when ≤ 8 |
| `--omit_AAs` | `XC` | Exclude cysteine (C) and unknown (X) from the designed positions |
| `--fixed_positions_jsonl` | from parser | Guidepost residues on Chain A are frozen; only scaffold residues are redesigned |

## Expected output

```
ligmpnn/
    seqs/
        run_6E6I_active_site_design_cond0_0-atomized-bb-False_0.fa   ← 8 seqs for d0
        run_6E6I_active_site_design_cond0_1-atomized-bb-False_0.fa   ← 8 seqs for d1
    backbones/    ← already present (input from RFdiffusion2)
    pdbs_0.jsonl
    pdbs_position_fixed_0.jsonl
```

Each `.fa` file has a header line with the LigandMPNN score and `seq_rec` value, followed by the designed sequence.

## seq_rec interpretation

`seq_rec` = fraction of designed positions where LigandMPNN chose the same amino acid as RFdiffusion2's
sequence prediction in the backbone PDB. Expected range: 0.17–0.27 (independent designs, not trivially copying the RFdiffusion2 sequence).

## Slurm / cluster notes

- LigandMPNN runs on CPU only (`--gres null`, partition `cpu` in the original config)
- No GPU needed for this step
- Wall time: fast — seconds to low minutes for 2 backbones × 8 sequences
- The original pipeline used `slurm.p=cpu` and `slurm.gres=null` (see `mpnn_designs.yaml`)

## Downstream

After LigandMPNN, collect all designed sequences into FASTA files:
- `pipeline_outputs/6E6I_designs_T100.fasta`        (16 sequences: d0_s0–s7, d1_s0–s7)
- `pipeline_outputs/6E6I_crossprotomer_designs.fasta` (16 sequences: cp_d0_s0–s7, cp_d1_s0–s7)

These FASTA files are the input to ESMFold and Chai-1.
