---
description: Run RFdiffusion3 (RFD3) enzyme active-site design on a Linux cluster. Covers installation, the 6E6I 11-guidepost cross-protomer example, run commands, and results for comparison with RFdiffusion2.
---

# RFdiffusion3 — Cluster Setup and 6E6I Enzyme Design

## Background

RFdiffusion3 (RFD3) is the successor to RFdiffusion2, available at https://github.com/RosettaCommons/foundry.
It is an all-atom diffusion model that designs protein backbones under atomic constraints.

Key differences from RFdiffusion2 relevant to this pipeline:
- Input format: JSON (not YAML benchmark configs)
- Output format: `.cif.gz` compressed CIF (not `.pdb`) plus a `.json` metadata file per design
- Constraint API: `unindex` + `select_fixed_atoms` (replaces `active_site_unindexed_atomic` + `contig_atoms`)
- Sequence design: RFD3 outputs backbone only (alanine-heavy); sequence design still requires LigandMPNN downstream
- Metrics: per-design JSON includes per-guidepost RMSD, clash counts, secondary structure fractions
- Requires Python ≥ 3.12 and Linux (uses `multiprocessing fork` — does NOT run on Windows)
- Default `num_timesteps = 200` (we used 100 to match RFD2 for fair comparison)

---

## 1. Installation (Linux / cluster)

```bash
# Create a Python 3.12 conda environment
conda create -n rfd3 python=3.12 -y
conda activate rfd3

# Install atomworks (separate repo, not on PyPI)
pip install "git+https://github.com/RosettaCommons/atomworks.git"

# Install rc-foundry with the rfd3 extra
pip install "rc-foundry[rfd3] @ git+https://github.com/RosettaCommons/foundry.git"

# Download the RFD3 model checkpoint (~2.7 GB)
foundry install rfd3 --checkpoint-dir ~/.foundry/checkpoints
# Checkpoint saved to: ~/.foundry/checkpoints/rfd3_latest.ckpt
```

**Cluster notes:**
- GPU strongly recommended (CPU run took ~21 min for 2 designs at 100 timesteps)
- Request a GPU node with ≥16 GB VRAM for bfloat16 inference
- If compute nodes have no internet: pre-download checkpoint on login node first
- `CCD_MIRROR_PATH` and `PDB_MIRROR_PATH` warnings are non-fatal; ignore them

---

## 2. Input JSON — 6E6I cross-protomer 11-guidepost

File: `pipeline_outputs/6E6I_cp_rfd3.json`

This replicates the RFdiffusion2 `6E6I_crossprotomer_design` experiment with 11 guidepost atoms
(9 original from the single-chain run + His29-D and Arg234-B from adjacent protomer subunits).

```json
{
    "6E6I_crossprotomer_rfd3": {
        "input": "/path/to/pipeline_outputs/6E6I_chainC_crossprotomer.pdb",
        "ligand": "HVS,ZN",
        "allow_ligand_on_existing_chain": true,
        "unindex": "C6,C8,C72,C179,C190,C223,C282,C285,C286,D29,B234",
        "length": "150-250",
        "select_fixed_atoms": {
            "C6":   "NE2,CD2,CE1",
            "C8":   "NE2,CD2,CE1",
            "C72":  "NH1,CZ,NE,NH2",
            "C179": "NE2,CD2,CE1",
            "C190": "OH,CZ,CE1,CE2",
            "C223": "NE2,CD2,CE1",
            "C282": "OE1,CD,OE2",
            "C285": "N,CA,C",
            "C286": "CB,CA",
            "D29":  "NE2,CD2,CE1",
            "B234": "NH1,CZ,NE,NH2",
            "HVS":  "O08,C06,O07,O05,C04,C03",
            "ZN":   "ZN"
        }
    }
}
```

### Parameter notes

| Parameter | Value | RFD2 equivalent |
|---|---|---|
| `unindex` | 11 guidepost residues | `contigmap.contigs` + `inference.contig_as_guidepost=True` |
| `select_fixed_atoms` | per-residue atom list + ligand atoms | `contigmap.contig_atoms` + `partially_fixed_ligand` |
| `allow_ligand_on_existing_chain` | `true` | needed because ZN/HVS share chain labels with protein fragments |
| `length` | `"150-250"` | `contigmap.length=150-250` |
| `ligand` | `"HVS,ZN"` | `inference.ligand='ZN,HVS'` |

**Guideposts explained:**
- C6, C8 = HIS (zinc-coordinating histidines, Chain C)
- C72 = ARG (Chain C)
- C179 = HIS (Chain C)
- C190 = TYR (Chain C)
- C223 = HIS (Chain C)
- C282 = GLU (Chain C)
- C285 = GLY backbone (Chain C)
- C286 = CB/CA only (Chain C)
- D29 = HIS from adjacent protomer Chain D (cross-protomer)
- B234 = ARG from adjacent protomer Chain B (cross-protomer)

---

## 3. Run command

```bash
# Adjust paths as needed
CKPT=~/.foundry/checkpoints/rfd3_latest.ckpt
INPUT=pipeline_outputs/6E6I_cp_rfd3.json
OUTDIR=pipeline_outputs/rfd3_crossprotomer

time rfd3 design \
    out_dir="${OUTDIR}" \
    inputs="${INPUT}" \
    ckpt_path="${CKPT}" \
    diffusion_batch_size=2 \
    n_batches=1 \
    inference_sampler.num_timesteps=100 \
    dump_trajectories=True \
    prevalidate_inputs=True
```

**Key CLI parameters:**

| Parameter | Value | Notes |
|---|---|---|
| `diffusion_batch_size` | 2 | Designs per batch; matches `num_per_condition=2` in RFD2 |
| `n_batches` | 1 | Total batches; 1 batch × 2 = 2 designs total |
| `inference_sampler.num_timesteps` | 100 | Set to 100 to match RFD2 T=100 for fair comparison; RFD3 default is 200 |
| `dump_trajectories` | True | Saves `_noisy_` and `_denoised_` CIF trajectory files |
| `prevalidate_inputs` | True | Validates JSON before loading the checkpoint (saves time on bad configs) |

---

## 4. Output files

```
pipeline_outputs/rfd3_crossprotomer/
    6E6I_cp_rfd3_6E6I_crossprotomer_rfd3_0_model_0.cif.gz       ← design 0 structure
    6E6I_cp_rfd3_6E6I_crossprotomer_rfd3_0_model_0.json         ← design 0 metrics
    6E6I_cp_rfd3_6E6I_crossprotomer_rfd3_0_model_1.cif.gz       ← design 1 structure
    6E6I_cp_rfd3_6E6I_crossprotomer_rfd3_0_model_1.json         ← design 1 metrics
    6E6I_cp_rfd3_6E6I_crossprotomer_rfd3_0_noisy_model_0.cif.gz ← trajectory (noisy)
    6E6I_cp_rfd3_6E6I_crossprotomer_rfd3_0_noisy_model_1.cif.gz
    6E6I_cp_rfd3_6E6I_crossprotomer_rfd3_0_denoised_model_0.cif.gz ← trajectory (denoised)
    6E6I_cp_rfd3_6E6I_crossprotomer_rfd3_0_denoised_model_1.cif.gz
```

To decompress a CIF for visualization:
```bash
gunzip -k pipeline_outputs/rfd3_crossprotomer/*.cif.gz
# Open .cif in PyMOL (version ≥ 2.0 supports CIF natively)
```

---

## 5. Results (local CPU run, 100 timesteps)

**Wall time: 21m 12s** on CPU (no GPU). Expect ~2–5 min on a modern GPU.

### Model 0

| Metric | Value |
|---|---|
| Num residues | 153 |
| Join-point RMSD (aggregate) | 1.236 Å |
| Ligand clashes | 0 ✓ |
| Ligand min distance | 3.29 Å |
| Chain breaks | 2 |
| Helix fraction | 29% |
| Sheet fraction | 34% |
| Non-loop fraction | 64% |

Per-guidepost RMSD — model 0:

| Guidepost | RMSD (Å) | Placed at |
|---|---|---|
| C179 | 0.59 | A86 |
| C72 | 0.64 | A52 |
| B234 | 0.78 | A70 |
| C6 | 0.88 | A110 |
| D29 | 0.98 | A12 |
| C190 | 1.20 | A40 |
| C223 | 1.21 | A84 |
| C8 | 1.22 | A109 |
| C282 | **3.63** | A114 |

### Model 1

| Metric | Value |
|---|---|
| Num residues | 153 |
| Join-point RMSD (aggregate) | 1.223 Å |
| Ligand clashes | 0 ✓ |
| Ligand min distance | 3.99 Å |
| Chain breaks | 2 |
| Interresidue clashes (backbone) | 1 |
| Helix fraction | 66% (helix-heavy design) |
| Sheet fraction | 0% |
| Non-loop fraction | 66% |

Per-guidepost RMSD — model 1:

| Guidepost | RMSD (Å) | Placed at |
|---|---|---|
| C6 | 0.40 | A145 |
| C72 | 0.52 | A119 |
| B234 | 0.84 | A80 |
| C190 | 0.89 | A100 |
| C179 | 0.89 | A142 |
| C223 | 0.92 | A20 |
| D29 | 1.13 | A59 |
| C8 | 1.65 | A141 |
| C282 | **3.76** | A74 |

**C282 (GLU) consistently has the highest RMSD (~3.6–3.8 Å) across both models.** This may indicate GLU is harder to place precisely, or the atom specification (`OE1,CD,OE2`) may need revisiting.

---

## 6. RFD2 → RFD3 comparison summary

| Aspect | RFdiffusion2 | RFdiffusion3 |
|---|---|---|
| Constraint API | `contig_atoms` + `contig_as_guidepost` | `unindex` + `select_fixed_atoms` |
| Sequence output | Joint backbone + sequence (`aa` mode) | Backbone only; needs LigandMPNN for sequence |
| Output format | `.pdb` + `.trb` | `.cif.gz` + `.json` |
| Per-design metrics | None (computed separately) | Built-in: RMSD per guidepost, clash counts, SS fractions |
| Ligand handling | `partially_fixed_ligand` | `select_fixed_atoms` (ligand residue names as keys) |
| Timesteps (this run) | T=100 | num_timesteps=100 |
| OS requirement | Linux (Apptainer SIF) | Linux (pip install, needs `fork`) |
| GPU requirement | Yes (CUDA via Apptainer) | Yes (CUDA; CPU fallback is slow) |

---

## 7. Downstream pipeline adaptation

Since RFD3 outputs backbone only (no sequence), the downstream steps change slightly:

1. **Decompress**: `gunzip *.cif.gz` → `.cif` files
2. **Convert to PDB** (for LigandMPNN compatibility):
   ```bash
   # Using atomworks or pymol
   pymol -c -d "load design.cif; save design.pdb"
   ```
3. **LigandMPNN**: same parameters as RFD2 run (see `/run-ligandmpnn` skill)
   - `model_name = v_32_020`, `num_seq_per_target = 8`, `sampling_temp = 0.1`, `omit_AAs = XC`
   - Note: RFD3 does not output `.trb` files; you'll need to manually specify fixed positions
4. **ESMFold / Chai-1**: unchanged
5. **Vina docking**: unchanged

The `.trb` file dependency in LigandMPNN's `parse_multiple_chains_ligand.py` is the main adaptation needed — that script reads fixed positions from the `.trb`. You may need to provide fixed positions manually for RFD3 outputs.
