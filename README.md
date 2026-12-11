# 6E6I de novo enzyme design — full working archive

This repository *is* the project directory — `/global/home/hpc4763/RFdiffusion2`
on Queen's CAC (Frontenac), tracked in place rather than copied, so the working
tree and the archive cannot drift apart. Target: the 6E6I active site
(HVS / 4-methyl-HOPDA substrate + catalytic Zn²⁺), a class-B1-like
metallo-hydrolase fold.

Note on the name: the directory is named after RFdiffusion2 but does not
contain it. The RFdiffusion2 source lives in a clone of the lab repository at
`~/repos/qcsb-enzyme-ai`; the run configuration that produced the backbones in
`input_pdbs/` is copied into `configs/rfd2/` for provenance.

Two design generations, 32 designs each:

- **RFdiffusion2** — `T100_d{0,1}_s{0..7}` (Chain C active site only) and
  `cp_d{0,1}_s{0..7}` (crossprotomer site spanning two 6E6I protomers).
- **RFdiffusion3** — `rfd3_T100_m{0,1}_s{0..7}`, `rfd3_cp_m{0,1}_s{0..7}`.

Start with [`MISSING_EXPERIMENTS.md`](MISSING_EXPERIMENTS.md) for what is and
is not finished, and [`PIPELINE.md`](PIPELINE.md) for how to re-run any stage.

## Layout

| Path | Contents |
|---|---|
| `input_pdbs/`, `*.trb` | RFdiffusion2 backbones and trajectory records |
| `LigandMPNN/` | LigandMPNN checkout, inputs and sequence outputs (weights excluded) |
| `pipeline_outputs/` | RFD2 results: Chai-1 PDBs, Vina, AD4Zn, RMSD, SAP, Protein-Sol, DeepTMHMM, composite ranking, plots |
| `RFdiffusion3/` | RFD3 backbones and the parallel `step1`–`step10` pipeline with its own `pipeline_outputs/` |
| `namd_md/` | CHARMM36m holo MD: build scripts, `toppar/`, per-design `systems/`, `analysis_summary.csv`; also the AMBER/GAFF2 system builds |
| `TSA_MD/` | gem-diol transition-state-analogue MD (CHARMM), `T100_d0_s3` |
| `TSA_GAFF2_MD/` | GAFF2 keto near-attack-conformation MD: `6E6I_native`, `6E6I_native_noaketo`, `T100_d0_s3{,_keto,_keto_h10}`, `cp_d1_s3_keto` |
| `ligy_validation/` | LigY mutant-series validation, phases 1–5 |
| `mbl_validation/` | Docking-vs-kinetics Spearman validation across 11 MBL crystal structures |
| `protein-sol-sequence-prediction-software/` | vendored Protein-Sol predictor |
| `lib/chai`, `lib_stubs/` | vendored Chai-1 source; stub shared libraries used to run it on the login node |

## What was deliberately left out

GitHub caps single files at 100 MB, so bulk binaries are not here. Nothing
below is a result — all of it is either raw trajectory, a downloaded weight,
or a regenerable build product.

| Excluded | Size | How to get it back |
|---|---|---|
| `*.dcd` | ~25 GB | re-run the NAMD stage; configs and restraints are all present |
| `*.pt` (LigandMPNN `model_params/`) | 6.5 GB | `LigandMPNN/get_model_params.sh` |
| `chai.sif`, `chai_weights/` | 14.5 GB | `pipeline_outputs/download_chai_weights.py`; container from the Chai-1 upstream recipe |
| `*.psf` | 340 MB | `namd_md/03_build_systems.tcl` + `namd_md/toppar/` |
| `*.map` (AutoGrid) | 326 MB | `pipeline_outputs/make_gpf_and_run_autogrid.py` |
| `*.coor`, `*.vel`, `*.xsc`, `*.restart.*`, `*.BAK`, `*.old` | ~4 GB | NAMD checkpoints; not needed to reproduce |
| `*.err`, `*.out` | 255 MB | SLURM scheduler noise |

**Kept** on purpose: every `*.colvars.traj` (the per-frame restraint time
series, ~1.5 GB of text — this is primary numerical data, not a checkpoint),
every NAMD `*.log`, all AMBER `*.prmtop`/`*.inpcrd`, all `*.mol2`/`*.frcmod`
force-field work, all structures, and every CSV/JSON/PNG result.

## Environment

```
Python     /global/software/python/anaconda3-2024.06-1/bin/python3
tleap      .../ambertools/25.0/bin/tleap
NAMD       ~/software/NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3
SLURM      account def-hpcg1830; GPU via --time (do NOT pass --partition)
```

Login nodes run GLIBC 2.28, too old for conda's numpy — run numpy scripts via
`conda run -p ~/anaconda3/envs/esm python ...` or the anaconda3-2024.06-1
interpreter above.
