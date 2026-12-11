# RFdiffusion2 run configuration (Stage 01)

These are the configs that generated the 16 backbones in `../../input_pdbs/`.
They are **copies**, kept here for provenance: the RFdiffusion2 source tree
itself is not part of this project directory. It lives in a clone of the lab
repository:

```
~/repos/qcsb-enzyme-ai            (github.com/QCSB/enzyme-ai)
  rf_diffusion/benchmark/configs/6E6I_pipeline.yaml
  rf_diffusion/benchmark/6E6I_config.json
  rf_diffusion/config/inference/aa.yaml
```

| File | Role |
|---|---|
| `6E6I_pipeline.yaml` | The run config. Hydra sweep: checkpoint `RFD_173.pt`, `diffuser.T=5`, `num_per_condition: 2`, deterministic with `seed_offset=0`, SLURM partition `gpu-bf`. `start_step`/`stop_step` both `mpnn`. |
| `enzyme_bench_n41.yaml` | Parent config it inherits via `defaults:`. Without this the sweep is not reproducible. |
| `6E6I_config.json` | The two benchmark definitions and their contig strings. |
| `aa.yaml` | Base all-atom inference config, selected by `--config-name=aa`. |

## The two design conditions

Both target the 6E6I active site (HVS substrate + catalytic Zn) and generate
scaffolds of length 150–250 with `contig_as_guidepost=True`, holding the Zn
and the HVS fragment `[O08,C06,O07,O05,C04,C03]` partially fixed.

- **`6E6I_active_site_design`** — the "T100" series. Nine hotspot residues from
  chain C: His6, His8 (Zn), Arg72, His179, Tyr190, His223, Glu282, and the
  backbone of Cys285/Gly286.
- **`6E6I_crossprotomer_design`** — the "cp" series. The same nine, plus
  His29 from chain D and Arg234 from chain B, so the designed scaffold has to
  reproduce an active site that is shared across protomers in the native
  trimer.

Downstream, condition 0 appears as `d0` and condition 1 as `d1`; the backbone
filenames carry `cond0_0` and `cond0_1` respectively.

> Note: `inference.input_pdb` in `6E6I_config.json` points at
> `/mnt/d/RFdiffusion2/pipeline_outputs/...`, a Windows D: drive path from WSL.
> The equivalent files here are `pipeline_outputs/6E6I_chainC_final_clean.pdb`
> and `pipeline_outputs/6E6I_chainC_crossprotomer.pdb`.
