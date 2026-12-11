# 6E6I Enzyme Design — Case Study

A case study applying RFdiffusion2 to de novo enzyme design for **LigY** (PDB: [6E6I](https://www.rcsb.org/structure/6E6I)), a Zn-dependent lyase involved in aromatic compound degradation ([Kasai et al., 2015](https://pubs.acs.org/doi/10.1021/acs.jpcb.6c01113)). The pipeline designs new protein backbones that recapitulate the LigY active site geometry, sequences them with LigandMPNN, folds them back, triages them through orthogonal structural and biophysical filters, and finishes with explicit-solvent molecular dynamics ending in a catalytic near-attack-conformation (NAC) measurement against a native-enzyme benchmark.

All input files, scripts and pre-computed results are in `pipeline_outputs/`. The original RFdiffusion2 setup and usage instructions follow further below.

> **Two generations live in `pipeline_outputs/`.**
>
> - **Current (Chai-1).** Folding by Chai-1, RMSD against verified catalytic maps, Vina **and** AD4Zn docking, DeepTMHMM / Protein-Sol / SAP filters, composite ranking, then CHARMM36m and GAFF2 MD. Results in `results_*.csv` and the `namd_md/`, `tsa_gemdiol_md/`, `gaff2_keto_nac/` directories.
> - **Superseded (ESMFold).** The first generation, folding by ESMFold with Vina only. Retained and still runnable — `run_esmfold_batch.py`, `compute_rmsd.py`, `prepare_receptors.py`, `pdb_to_pdbqt.py` and `results_*.json`. Nothing has been deleted.
>
> Tell the two apart by extension: the Chai-1 generation writes `results_*.csv`, the ESMFold generation wrote `results_*.json`.
>
> Note that both ESMFold-era scripts hardcode `/mnt/d/RFdiffusion2/...` paths and need editing before they will run outside their original machine.

---

## Pipeline Overview

```
Input PDB (6E6I chain C active site fragment)
        │
        ▼
1. RFdiffusion2 — de novo backbone design constrained to active site geometry
        │
        ▼
2. LigandMPNN — sequence design on the diffused backbone
        │
        ▼
3. Chai-1 — structure prediction + pLDDT confidence scoring
        │
        ▼
4. RMSD analysis — active-site Cα + ligand RMSD vs. reference (Kabsch superposition)
        │
        ├──▶ 5. AutoDock Vina — substrate (HVS) docking
        │
        ├──▶ 6. AD4Zn — Zn-aware redocking with Zd pseudo-atoms
        │
        └──▶ 7. DeepTMHMM · Protein-Sol · SAP — sequence-level quality filters
        │
        ▼
8. Composite ranking — results_ranked.csv
        │
        ▼
9. CHARMM36m holo MD — 50 ns NPT stability screen, all 32 designs
        │
        ▼
10. GAFF2 keto MD — 3 × 50 ns, near-attack-conformation (NAC) fraction
        │
        ▼
    f_NAC vs. native 6E6I benchmark
```

Steps 1–8 are complete for all 32 designs. Step 9 is complete for all 32. Step 10 has been run for two designs plus the native-enzyme controls — see [Catalytic results](#catalytic-results).

---

## Designs

32 designs from two RFdiffusion2 conditions:

| Family | IDs | Length | Active site |
|---|---|---|---|
| T100 | `6E6I_T100_d{0,1}_s{0..7}` | 242 aa | chain C only, 9 catalytic residues |
| Crossprotomer | `6E6I_cp_d{0,1}_s{0..7}` | 243–250 aa | spans two protomers; adds B:234 Arg, D:29 His |

`d0`/`d1` are the two diffusion conditions; `s0`–`s7` the eight LigandMPNN sequences per backbone.

---

## Additional Prerequisites for Case Study

Beyond the standard RFdiffusion2 setup below:

- Python 3.8+ with `numpy`, `scipy`, `MDAnalysis` (for the MD analysis scripts)
- [AutoDock Vina 1.2.x](https://github.com/ccsb-scripps/AutoDock-Vina) and AutoGrid 4.2 on `PATH`
- AmberTools 25 (`tleap`, `sqm`) for the GAFF2 systems
- NAMD 3.0.2 CUDA build for the MD stages
- [micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) with a `vina` environment:
  ```bash
  micromamba create -n vina -c conda-forge python=3.10 openbabel meeko rdkit -y
  ```
- DeepTMHMM via `module load StdEnv/2020 tmhmm/2.0c`, or the web server

---

## Case Study File Structure

```
pipeline_outputs/
│
├── 6E6I_chainC_final_clean.pdb       # RFdiffusion2 input & RMSD reference (9 guideposts + ZN + HVS)
├── 6E6I_chainC_crossprotomer.pdb     # crossprotomer reference (adds B:234, D:29)
├── 6E6I_chainC.pdb                   # full chain C (wildtype Vina receptor)
├── 6E6I_chainC_clean.pdb             # full chain C, waters removed
├── 6E6I_chainC_final.pdb             # active site fragment, pre-cleanup
├── 6E6I_chainC_AD4Zn.pdb/.pdbqt      # receptor with Zd pseudo-atoms for AD4Zn
├── 6E6I_chainC_forSAP.pdb            # protonated receptor for SAP
├── rfd2_backbones/                   # 16 backbone PDBs + 2 .trb residue-mapping records
│
├── 6E6I_designs_T100.fasta           # 16 sequences, T=100 single-protomer run
├── 6E6I_crossprotomer_designs.fasta  # 16 sequences, cross-protomer 11-guidepost run
├── all32_designs.fasta               # both families combined
├── all32_aligned.fasta               # MAFFT alignment
│
│   # ---- current generation (Chai-1) ----
├── run_chai1_batch.py                # fold all 32 sequences with Chai-1
├── download_chai_weights.py          # fetch Chai-1 weights
├── submit_chai1.sh                   # SLURM wrapper
├── diagnose_env.sh                   # reports missing shared libs on login nodes
├── lib_stubs/                        # stub .so files Chai-1 needs on the login node
├── chai1_predictions_t100/           # 16 predicted PDBs + plddt_summary.json
├── chai1_predictions_crossprotomer/  # 16 predicted PDBs + plddt_summary.json
├── compute_rmsd_chai1.py             # active-site Cα + ligand RMSD (verified maps)
├── run_vina_chai1.py                 # Vina batch docking
├── chai1_vina_summary.json           # Vina ΔG per design, all 9 poses
├── add_zn_dummy_atoms.py             # insert Zd pseudo-atoms around Zn
├── prepare_ad4zn_receptor.py         # AD4Zn receptor prep
├── make_gpf_and_run_autogrid.py      # build GPF + run AutoGrid (regenerates *.map)
├── run_ad4zn_batch.py                # AD4Zn batch docking
├── AD4.1_bound_Zd.dat                # Zn-dummy parameter set
├── ad4zn_summary.json                # AD4Zn ΔG per design
├── compute_sap.py                    # spatial aggregation propensity
├── plot_ranking.py                   # composite score + ranking figure
├── plot_mafft_identity.py            # sequence-identity heatmaps
│
│   # ---- current-generation results (CSV) ----
├── results_ligandmpnn.csv            # overall_confidence, ligand_confidence, seq_rec
├── results_summary.csv               # pLDDT, RMSD_Ca, RMSD_lig, Vina ΔG
├── results_summary_ad4zn.csv         # the above + AD4Zn ΔG
├── ad4zn_ranking.csv                 # AD4Zn vs standard-Vina rank comparison
├── tmhmm_results.csv                 # ExpAA, PredHel, topology
├── proteinsol_results.csv            # percent_sol, scaled_sol, pI, z-scores
├── sap_results.csv                   # mean/surface/max-window SAP, hotspots
├── results_ranked.csv                # composite score, 32 designs ranked
│
│   # ---- molecular dynamics ----
├── namd_md/                          # CHARMM36m holo MD, all 32 designs
│   ├── 01_prepare_structures.py      #   Zn placement from His NE2 centroid
│   ├── 03_build_systems.tcl          #   psfgen + 12 Å TIP3P + 150 mM NaCl
│   ├── namd_configs/                 #   min / heat / equil / prod
│   ├── scripts/                      #   AMBER + GAFF2 build and NAC analysis
│   ├── toppar/                        #   CHARMM36m + HVS CGenFF + GAFF2 keto params
│   ├── systems/<design>/              #   per-design conf, topology, analysis/
│   └── analysis_summary.csv          #   RMSD, RMSF, Rg, DSSP, Zn–His geometry ×32
├── tsa_gemdiol_md/                   # gem-diol transition-state-analogue MD
└── gaff2_keto_nac/                   # catalytic assay: 3 × 50 ns per system
    ├── slurm/                        #   per-replicate SLURM scripts
    └── systems/<system>/analysis/    #   nac_analysis.csv — the f_NAC numbers
│
│   # ---- superseded generation (ESMFold), retained ----
├── run_esmfold_batch.py              # submit sequences to ESMFold REST API
├── compute_rmsd.py                   # Kabsch RMSD on catalytic Cα pairs (TRB-derived)
├── prepare_receptors.py              # superimpose + prepare PDBQT
├── pdb_to_pdbqt.py                   # PDB → PDBQT (AD4 atom types)
├── 6E6I_designs.fasta                # first-generation sequence set
├── results_esmfold.json              # plddt_overall, plddt_catalytic
├── results_rmsd.json                 # active-site Cα RMSD
├── results_vina.json                 # best Vina ΔG per design + wildtype
└── vina_docking/                     # first-generation docking config + ligand
    ├── vina_config.txt               #   grid box on Zn, 22 Å, exhaustiveness 16
    ├── print_scores.py
    └── ligand/HVS.pdb, HVS.pdbqt

rf_diffusion/benchmark/
├── 6E6I_config.json                  # guidepost atom spec
└── configs/6E6I_pipeline.yaml        # RFdiffusion2 + LigandMPNN pipeline config
```

---

## Catalytic residue mapping

This is the part most likely to be got wrong on a re-run.

**Do not read the mapping from the `.trb` `con_hal_pdb_idx` fields — they are unreliable.** The authoritative maps are `T100_MAP` and `CP_MAP` in `compute_rmsd_chai1.py`, derived instead from LigandMPNN-fixed residue *types* matched against the reference active site, and verified 9/9 on both the backbones and the Chai-1 predictions. The ESMFold-era `compute_rmsd.py` still uses the TRB-derived pairs and its RMSD values should be read with that caveat.

Reference active site, 6E6I chain C:

```
C:6 HIS   C:8 HIS   C:72 ARG   C:179 HIS   C:190 TYR
C:223 HIS   C:282 GLU   C:285 GLY   C:286 VAL
```

Zn ligands are His6 / His8 / His179 (crystal Zn–NE2 2.068 / 2.096 / 2.024 Å).

---

## Step-by-Step Walkthrough

### Steps 1–2 — RFdiffusion2 and LigandMPNN

Unchanged from the original run; see the config files in `rf_diffusion/benchmark/`. Run via Apptainer:

```bash
apptainer exec --nv rf_diffusion/exec/bakerlab_rf_diffusion_aa.sif \
    python rf_diffusion/benchmark/pipeline.py --config-name 6E6I_pipeline
```

`6E6I_config.json` defines `contig_atoms` (sidechain heavy atoms constrained in 3D) and `partially_fixed_ligand` (reactive HVS atoms fixed during diffusion). LigandMPNN runs as part of the same pipeline and writes `.fa` files to `ligmpnn/seqs/`. Pre-generated backbones are in `pipeline_outputs/rfd2_backbones/`.

### Step 3 — Chai-1 structure prediction

```bash
python pipeline_outputs/download_chai_weights.py
sbatch pipeline_outputs/submit_chai1.sh
```

Outputs per-sequence PDBs and `plddt_summary.json` into `chai1_predictions_t100/` and `chai1_predictions_crossprotomer/`. On a login node with an older GLIBC, `diagnose_env.sh` reports which shared libraries are missing; `lib_stubs/` supplies them.

### Step 4 — Active-site RMSD

```bash
python pipeline_outputs/compute_rmsd_chai1.py all     # t100 | crossprotomer | all
```

Cα RMSD over the 9 catalytic positions plus ligand heavy-atom RMSD after superposition. Results: `results_summary.csv`.

### Step 5 — AutoDock Vina

```bash
sbatch pipeline_outputs/submit_vina_chai1.sh all
```

Box centred on the predicted ligand centroid. Results: `chai1_vina_summary.json`.

### Step 6 — AD4Zn Zn-aware docking

Standard Vina has no term for Zn coordination geometry, which matters for a metalloenzyme. AD4Zn adds tetrahedral `Zd` pseudo-atoms around the Zn and rescores:

```bash
python pipeline_outputs/add_zn_dummy_atoms.py
python pipeline_outputs/prepare_ad4zn_receptor.py
python pipeline_outputs/make_gpf_and_run_autogrid.py     # regenerates the *.map grids
python pipeline_outputs/run_ad4zn_batch.py
```

Results: `ad4zn_summary.json`, `ad4zn_ranking.csv`, `results_summary_ad4zn.csv`. AD4Zn reorders the designs substantially against plain Vina — `T100_d0_s3` is AD4Zn rank 1 but standard-Vina rank 22.

### Step 7 — Sequence-level quality filters

```bash
module load StdEnv/2020 tmhmm/2.0c
tmhmm --short < pipeline_outputs/all32_designs.fasta        # DeepTMHMM

cd protein-sol-sequence-prediction-software                 # Protein-Sol
bash multiple_prediction_wrapper_export.sh all32_proteinsol.fasta

python pipeline_outputs/compute_sap.py                      # SAP
```

Results: `tmhmm_results.csv`, `proteinsol_results.csv`, `sap_results.csv`.

### Step 8 — Composite ranking

```bash
python pipeline_outputs/plot_ranking.py
python pipeline_outputs/plot_mafft_identity.py
```

Results: `results_ranked.csv` plus the ranking and sequence-identity figures. All `results_*.csv` share the `seq_id` key and join directly in pandas.

### Step 9 — CHARMM36m holo MD (stability)

Asks whether a design holds its fold. 50 ns NPT at 298 K / 1 atm, monomer, Zn and substrate both present, for all 32 designs.

```bash
cd pipeline_outputs/namd_md
sbatch submit_01_prep.sh          # Zn placement + per-design input.pdb
bash 02_extract_hvs_for_cgenff.sh # HVS mol2 → Paramchem → toppar/hvs.str (manual web step)
sbatch submit_03_build_systems.sh # psfgen + solvate + ionise
sbatch submit_all_md.sh           # min → heat → equil (2 ns) → prod (50 ns)
sbatch submit_analysis.sh
python summarize_analyses.py      # → analysis_summary.csv
```

Zn is placed at the centroid of the three His NE2 atoms nearest the ligand centroid and held by harmonic distance restraints (k = 20, r₀ = 2.1 Å) rather than bonded terms; all His are set to HSD so NE2 stays free to coordinate. The substrate is **kept, not stripped** — these are holo designs and apo MD would test a state they were never designed for.

### Step 10 — GAFF2 keto MD (catalysis)

Asks whether a design is *catalytically competent*, which stability cannot tell you. 3 × 50 ns NPT with the substrate in its α-keto ground-state form, built with ff14SB + GAFF2 + TIP3P via tleap.

```bash
cd pipeline_outputs/namd_md
python scripts/02_prepare_amber_pdbs.py
python scripts/06_prepare_keto_tsa.py
python scripts/07_create_keto_site_mol2.py
python scripts/07b_fix_keto_site_geometry.py        # MANDATORY — see traps below
cd systems/<SYSTEM>/ && tleap -f build_keto.tleap
python ../../scripts/09_write_keto_constraints_pdb.py
python ../../scripts/08_write_keto_colvars.py

cd ../../../gaff2_keto_nac
sbatch slurm/run_<system>_rep1.sh                   # ×3 replicates, --time=36:00:00
sbatch slurm/run_<system>_nac.sh                    # --dependency=afterok:<reps>
```

**NAC definition.** Fraction of production frames with O_w→C6 ≤ 3.2 Å **and** Bürgi–Dunitz angle O_w–C6–O3 within 77–137°. O_w is the water nearest **C6** (5.0 Å search), *not* the water nearest Zn — there is no Zn-bound water in the Michaelis complex, and the catalytic water is bulk solvent near the carbonyl.

The substrate must be the keto form, not the gem-diol: NAC measures the probability of productive attack *on* the carbonyl, so a pre-formed diol has nothing left to measure. The gem-diol track in `tsa_gemdiol_md/` is a separate transition-state-analogue experiment.

---

## Catalytic results

| System | f_NAC | Note |
|---|---|---|
| Native 6E6I, restrained | 2.8% | positive-control benchmark |
| Native 6E6I, no α-keto restraint | 3.5% | control confirming the benchmark is not restraint-generated |
| `cp_d1_s3` | 1.3% | AD4Zn rank 4 |
| `T100_d0_s3` (His36/141/188) | 0.4% | AD4Zn rank 1 |
| `T100_d0_s3` (His10/141/188) | 0.7% | same design, better-fit Zn triplet |

**Read these with the caveats.** Native 2.8% vs `cp_d1_s3` 1.3% is **not statistically significant** — Welch p = 0.48, Mann–Whitney p = 0.38 on replicate means. The frame-level Fisher p = 0.0097 is anticonservative because successive frames are autocorrelated. In both systems the NAC population is carried by a single replicate out of three. Three replicates is underpowered for the effect size being chased; budget ≥5, or longer sampling, for any new campaign. **Do not claim that `cp_d1_s3` is worse than native on this evidence.**

The two `T100_d0_s3` rows show that the **choice of Zn-coordinating His triplet moves the answer**: His10/141/188 (best-fit residual 2.30) nearly doubles f_NAC over His36/141/188 (residual 16.91) for an otherwise identical design. Survey candidate triplets before building a system — a design whose best triplet has a large residual may have no geometrically viable Zn site at all.

Also note the two simulated designs were selected on **AD4Zn rank** (1st and 4th), but sit 13th and 16th on the composite score. The composite top three — `T100_d0_s0`, `T100_d0_s6`, `cp_d0_s2` — have not been simulated catalytically.

---

## Traps that cost real compute

Each of these produced wrong or wasted runs at least once.

1. **Colvars distance syntax.** Use `distance { group1 { atomNumbers N } group2 { atomNumbers M } }`. The `distanceZ { main … ref … axis … }` form is a fatal error.
2. **Always restrain Zn–carboxylate O.** Without a `zn_tsa_coo` colvar the substrate dissociated to 13–56 Å and 50 ns of production was void.
3. **Run `07b_fix_keto_site_geometry.py`.** The index-based mapping in step 07 assigns keto H atoms to gem-diol H positions (H–H contacts down to 0.75 Å) and leaves O3 sp³ at 1.43 Å instead of sp² at 1.23 Å.
4. **Place Zn in the build frame.** tleap builds from the pre-solvation `chain_A_amber.pdb` + site mol2; `system.pdb` is re-centred by `solvatebox`. Placing Zn against the post-solvation frame put it 1.27 Å from a substrate H.
5. **Colvars energy is E = ½k(r−r₀)²** — with the ½, unlike NAMD's own `constraints` keyword. Thermal width σ = √(kT/k); k = 20 gives 0.172 Å at 300 K.
6. **Never glob-delete `equil.*` mid-run.** It removes per-replicate `.conf` files a running job just wrote.
7. **Do not pass `--partition` on Frontenac.** It is rejected; `--time` alone routes the job, and `--time=36:00:00` lands on `gpubase_14days`. 24 h is not enough for 50 ns on the slower nodes — throughput spans 40–90 ns/day across A30, RTX 6000 and A100.
8. **Zn flying to 17–20 Å in the first ~1000 minimisation steps is normal.** Colvars pull it back to ~2.1–2.4 Å by production. Seen in every system built here; not a failed build.

---

## Key Design Concepts

| Term | Description |
|---|---|
| `active_site_unindexed_atomic` | RFdiffusion2 inference mode — constrains sidechain heavy atoms to fixed 3D positions |
| `contig_atoms` | Which atoms per guidepost residue are constrained (functional group atoms only, not Cα) |
| `partially_fixed_ligand` | Fixes the chemically reactive HVS atoms during diffusion; rest of ligand is free |
| `contig_as_guidepost=True` | Treats contig residues as 3D spatial anchors rather than sequence constraints |
| TRB files | RFdiffusion2 output recording the mapping from reference residues to design residues |
| AD4Zn / `Zd` | AutoDock4 Zn extension; tetrahedral pseudo-atoms that impose Zn coordination geometry |
| NAC | Near-attack conformation — frames geometrically poised for catalysis |
| Bürgi–Dunitz angle | Nucleophile–carbonyl approach angle; 77–137° is the productive window |

---

## What is not in the repository

Bulk binaries are excluded (GitHub caps files at 100 MB). None of it is a result — each is raw trajectory, a downloaded weight, or a regenerable build product.

| Excluded | Regenerate with |
|---|---|
| `*.dcd` trajectories (~25 GB) | the NAMD stages; all configs and restraint definitions are committed |
| Chai-1 weights and container | `download_chai_weights.py` |
| LigandMPNN weights | `get_model_params.sh` from the LigandMPNN distribution |
| `*.psf` topologies | `namd_md/03_build_systems.tcl` + `namd_md/toppar/` |
| AutoGrid `*.map` grids | `make_gpf_and_run_autogrid.py` |
| `constraints.pdb`, `system.pdb` | `scripts/03_write_constraints_pdb.py`, `scripts/09_write_keto_constraints_pdb.py`, tleap |
| NAMD checkpoints, scheduler logs | not needed to reproduce |

AMBER topologies (`system.prmtop`/`.inpcrd`), all force-field work (`*.mol2`, `*.frcmod`, `toppar/`) and every result table **are** committed, so no stage needs rebuilding before it can be analysed.

Not included here: the RFdiffusion3 design family (complete static pipeline, no MD) and the LigY and MBL method-validation arms.

---

## Environment

```
Python   /global/software/python/anaconda3-2024.06-1/bin/python3
tleap    .../ambertools/25.0/bin/tleap
NAMD     NAMD_3.0.2_Linux-x86_64-multicore-CUDA/namd3
SLURM    account def-hpcg1830; GPU routed by --time, never --partition
```

Frontenac login nodes run GLIBC 2.28, too old for conda's numpy — run numpy scripts through the interpreter above or `conda run -p <env> python ...`.

---

## References

- Ahern et al. (2025) Atom level enzyme active site scaffolding using RFdiffusion2. *bioRxiv*.
- Lin et al. (2025) RFdiffusion2. *Nature Methods*. https://www.nature.com/articles/s41592-025-02975-x
- Kasai et al. (2016) LigY mechanism. *J. Phys. Chem. B*. https://pubs.acs.org/doi/10.1021/acs.jpcb.6c01113
- Fiorin, Klein & Hénin (2013) Using collective variables to drive molecular dynamics simulations. *Mol. Phys.* **111**, 3345.
- Santos-Martins et al. (2014) AutoDock4_Zn: an improved AutoDock force field for small-molecule docking to zinc metalloproteins. *J. Chem. Inf. Model.* **54**, 2371.
