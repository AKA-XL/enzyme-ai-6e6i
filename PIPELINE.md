# Reproducing the 6E6I pipeline

Stages run in order. Each one is independent given the previous stage's
outputs, so you can restart anywhere.

## Stage 0 — reference structures

- `6E6I_chainC_final_clean.pdb` — T100 reference (Chain C 6–286, HVS C:401, 17 heavy atoms, ZN)
- `pipeline_outputs/6E6I_chainC_crossprotomer.pdb` — cp reference (adds B:234 ARG, D:29 HIS)
- `pipeline_outputs/6E6I.pdb` — full deposited assembly

## Stage 1 — RFdiffusion2 backbones

Backbones are archived in `input_pdbs/` (16 files, 2 conditions × 8) with the
`*.trb` records in `pipeline_outputs/`. `cond0_0` = T100 (242 aa),
`cond0_1` = crossprotomer (249 aa).

> The TRB `con_hal_pdb_idx` fields are **unreliable** for catalytic-residue
> mapping. Use `T100_MAP` / `CP_MAP` in `compute_rmsd_chai1.py`, which were
> derived from LigandMPNN-fixed residue types matching the reference active
> site (verified 9/9 type matches).

## Stage 2 — LigandMPNN

```bash
cd LigandMPNN
bash get_model_params.sh                 # weights, not in this repo
# inputs: inputs/*.json, fixed_residues_multi.json
```
See `run-ligandmpnn.md`. Outputs → `pipeline_outputs/6E6I_designs_T100.fasta`,
`6E6I_crossprotomer_designs.fasta`, `all32_designs.fasta`,
`results_ligandmpnn.csv`.

## Stage 3 — Chai-1 structure prediction

```bash
python3 pipeline_outputs/download_chai_weights.py
sbatch submit_chai1.sh                   # wraps pipeline_outputs/run_chai1_batch.py
```
Outputs → `pipeline_outputs/chai1_predictions_{t100,crossprotomer}/*.pdb`
plus `plddt_summary.json`. `chai1_cac_agent_prompt.md` documents the
container/stub-library workaround needed on this cluster (`lib_stubs/`,
`diagnose_env.sh`).

## Stage 4 — active-site RMSD

```bash
conda run -p ~/anaconda3/envs/esm python compute_rmsd_chai1.py all   # t100|crossprotomer|all
```
Cα RMSD over the 9 catalytic positions + ligand heavy-atom RMSD after
superposition. Outputs → `pipeline_outputs/results_summary.csv`.

## Stage 5 — AutoDock Vina

```bash
sbatch submit_vina_chai1.sh all          # wraps pipeline_outputs/run_vina_chai1.py
```
Box centred on the predicted ligand centroid. Outputs →
`pipeline_outputs/vina_docking/` + `chai1_vina_summary.json`.

## Stage 6 — AD4Zn (Zn-aware docking)

```bash
python3 pipeline_outputs/add_zn_dummy_atoms.py        # adds Zd pseudo-atoms
python3 pipeline_outputs/prepare_ad4zn_receptor.py
python3 pipeline_outputs/make_gpf_and_run_autogrid.py # regenerates the .map grids
python3 run_ad4zn_batch.py
```
Needs `pipeline_outputs/AD4.1_bound_Zd.dat` (the Zn-dummy parameter set).
Outputs → `pipeline_outputs/vina_docking_ad4zn/ad4zn_summary.json`,
`ad4zn_ranking.csv`, `results_summary_ad4zn.csv`.

## Stage 7 — sequence-level quality

```bash
# DeepTMHMM
module load StdEnv/2020 && module load tmhmm/2.0c
tmhmm --short < pipeline_outputs/all32_designs.fasta

# Protein-Sol
cd protein-sol-sequence-prediction-software
bash multiple_prediction_wrapper_export.sh all32_designs_input.fasta

# SAP (spatial aggregation propensity)
python3 compute_sap.py
```
Outputs → `tmhmm_results.csv`, `proteinsol_results.csv`, `sap_results.csv`.

## Stage 8 — composite ranking

```bash
python3 pipeline_outputs/plot_ranking.py
python3 pipeline_outputs/plot_mafft_identity.py
```
Outputs → `results_ranked.csv`, `design_ranking_stacked.png`,
sequence-identity heatmaps.

## Stage 9 — CHARMM36m holo MD (all 32 RFD2 designs)

```bash
cd namd_md
sbatch submit_01_prep.sh                 # 01_prepare_structures.py -> structures/*/input.pdb + zn_info.txt
bash 02_extract_hvs_for_cgenff.sh        # HVS mol2 -> Paramchem -> toppar/hvs.str (manual web step)
sbatch submit_03_build_systems.sh        # 03_build_systems.tcl: psfgen + 12 A TIP3P + 150 mM NaCl
sbatch submit_all_md.sh                  # min -> heat (NVT 0->298 K) -> equil (2 ns NPT) -> prod (50 ns NPT)
sbatch submit_analysis.sh                # analyze_design.py per design
python3 summarize_analyses.py            # -> analysis_summary.csv
```

Zn placement: centroid of the 3 His NE2 atoms nearest the ligand centroid,
held by harmonic distance restraints (k=20, r₀=2.1 Å) rather than bonded
terms. All His → HSD so NE2 stays free to coordinate. HVS is **kept**, not
stripped — these are holo designs and apo MD would be misleading.

## Stage 10 — GAFF2 keto NAC MD (the catalytic assay)

System build, per design, under `namd_md/`:

```bash
python3 scripts/02_prepare_amber_pdbs.py
python3 scripts/06_prepare_keto_tsa.py
python3 scripts/07_create_keto_site_mol2.py
python3 scripts/07b_fix_keto_site_geometry.py     # MANDATORY - see note below
cd systems/<SYSTEM>/ && tleap -f build_keto.tleap # ff14SB + GAFF2 + TIP3P
python3 ../../scripts/09_write_keto_constraints_pdb.py
python3 ../../scripts/08_write_keto_colvars.py
```

Then run and analyse:

```bash
cd TSA_GAFF2_MD
sbatch logs/run_<system>_rep1.sh   # x3 replicates, 3 x 50 ns NPT, --time=36:00:00
sbatch logs/run_<system>_nac.sh    # --dependency=afterok:<rep jobs>
```

**NAC definition:** fraction of production frames with O_w→C6 ≤ 3.2 Å **and**
Bürgi–Dunitz angle O_w–C6–O3 in 77–137°. O_w is the water nearest **C6**
(5.0 Å search), not the water nearest Zn — there is no Zn-water in the
Michaelis complex.

### Traps that cost real compute here

1. **Colvars syntax.** Use `distance { group1 { atomNumbers N } group2 { atomNumbers M } }`.
   The `distanceZ { main … ref … axis … }` form is silently wrong.
2. **Always restrain Zn–carboxylate O.** Without a `zn_tsa_coo` colvar the
   substrate walked out to 13–56 Å and 50 ns was wasted.
3. **Run `07b_fix_keto_site_geometry.py`.** The index-based mol2 mapping in
   step 07 assigns keto H atoms to gem-diol H positions (H–H contacts down to
   0.75 Å) and leaves O3 sp³ at 1.43 Å instead of sp² at 1.23 Å.
4. **Place Zn in the *build* frame.** tleap builds from `chain_A_amber.pdb` +
   `tsa_keto_site.mol2`; `system.pdb` is re-centred by `solvatebox`. Placing
   Zn against `system.pdb` puts it 1.27 Å from a substrate H.
5. **Colvars energy is E = ½k(r−r₀)²** — with the ½, unlike NAMD's own
   `constraints` keyword. σ = √(kT/k): k=20 → 0.172 Å at 300 K.
6. **Never `rm equil.*`** mid-run; it deletes per-replicate `.conf` files a
   running job just wrote. Delete specific extensions.
7. **Do not pass `--partition`** on Frontenac. `--time=36:00:00` alone routes
   to `gpubase_14days`; an explicit partition is rejected. 24 h is not enough
   for 50 ns on the slower nodes (observed 40–90 ns/day).
8. **Zn flies to 17–20 Å in the first ~1000 minimisation steps**, then colvars
   pull it back (~2.1–2.4 Å by production). This is normal, not a failed build.

## Stage 11 — validation arms

```bash
# LigY mutant series (phases 1-5)
cd ligy_validation/phase3 && python3 generate_mutants.py
cd ../phase4 && sbatch submit_chai1_ligy.sh && sbatch submit_vina_ligy.sh
cd ../phase5_ligmpnn && sbatch submit_ligmpnn_score.sh

# MBL docking-vs-kinetics (steps 1-12)
cd mbl_validation
python3 step1_fetch_pdbs.py && python3 step2_prepare_receptors.py
python3 step3_prepare_nitrocefin.py
sbatch submit_mbl_validation.sh      # step4 docking + step5 Spearman
sbatch step6_submit_chai1_plddt.sh   # -> step7_plddt_correlation.py
python3 step8_rmsd_validation.py
python3 step9_build_consensus.py
sbatch step10_submit_chai1_new.sh
sbatch step11_submit_mock.sh
sbatch step12_submit_holo_docking.sh
```

## Stage 12 — RFdiffusion3 (parallel pipeline)

Self-contained under `RFdiffusion3/` as `step1`…`step10`; see
`RFdiffusion3/run-rfd3.md` and `rfd3_activesite_setup_notes.md`. Guideposts in
`6E6I_as_rfd3.json` / `6E6I_cp_rfd3.json`. Runs stages 2–8 of the above and
stops there — no MD exists for this family.
