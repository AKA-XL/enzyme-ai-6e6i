# RFdiffusion3 Active-Site Run — Setup Notes

## Goal

Run RFdiffusion3 (RFD3) on `6E6I_chainC_final_clean.pdb` to generate 2 backbones (9-guidepost
single-chain active site, no cross-protomer residues), for direct comparison with the RFD2 T100 run.
8 sequences per backbone to be generated downstream via LigandMPNN.

---

## Files Created

| File | Path | Description |
|---|---|---|
| Input JSON | `RFdiffusion3/6E6I_as_rfd3.json` | 9-guidepost active-site config (cluster paths) |
| SLURM script | `RFdiffusion3/run_rfd3_activesite.slurm` | A100 GPU job script |
| Setup script | `RFdiffusion3/setup_rfd3.sh` | Conda env + pip installs (reference only; see notes) |

---

## Environment Setup (what was actually done)

The `setup_rfd3.sh` script could not be run end-to-end due to the `pyarrow-noinstall` issue.
Steps were performed manually:

```bash
# 1. Create conda env (Python 3.12)
/global/home/hpc4763/miniconda3/bin/conda create -n rfd3 python=3.12 -c conda-forge -y
/global/home/hpc4763/miniconda3/bin/conda install -n rfd3 pip -y

# 2. Pre-install pyarrow and rdkit via conda (pip install blocked by pyarrow-noinstall)
/global/home/hpc4763/miniconda3/bin/conda install -n rfd3 -c conda-forge pyarrow rdkit biotite -y

# 3. Install atomworks with --no-deps (bypasses pyarrow-noinstall build failure)
/global/home/hpc4763/miniconda3/envs/rfd3/bin/pip install \
    "git+https://github.com/RosettaCommons/atomworks.git" --no-deps

# 4. Install remaining atomworks deps via pip
/global/home/hpc4763/miniconda3/envs/rfd3/bin/pip install \
    "cython>=3.0.0" "cytoolz>=0.12.3" "tqdm>=4.65.0" "typer>=0.12.5" \
    "numpy>=1.25.0" "scipy>=1.13.1" "pandas>=2.2" \
    "zstandard>=0.21.0" "py3Dmol>=2.2.1" "pymol-remote>=0.0.5" "hydride>=1.2.3"

# 5. Install biotite==1.4.0 with --no-deps (atomworks pins this version)
/global/home/hpc4763/miniconda3/envs/rfd3/bin/pip install "biotite==1.4.0" --no-deps

# 6. Install rc-foundry with rfd3 extra (torch 2.13.0+computecanada, pytorch-lightning)
/global/home/hpc4763/miniconda3/envs/rfd3/bin/pip install \
    "rc-foundry[rfd3] @ git+https://github.com/RosettaCommons/foundry.git"

# 7. Download checkpoint (~2.6 GB)
wget "https://files.ipd.uw.edu/pub/rfd3/rfd3_foundry_2025_12_01_remapped.ckpt" \
    -O "${HOME}/.foundry/checkpoints/rfd3_latest.ckpt"
```

**Why `pyarrow-noinstall` blocks pip install:**
`atomworks` pins `biotite==1.4.0`. Biotite 1.4.0 on PyPI includes `pyarrow-noinstall` as a
sentinel dependency — a stub that intentionally fails to build, used to signal "pyarrow is not
required." When pip tries to resolve this, it fails. Workaround: install atomworks with `--no-deps`,
install biotite 1.4.0 with `--no-deps`, install pyarrow separately via conda.

---

## SLURM Script Pattern

The SLURM script (`run_rfd3_activesite.slurm`) follows the same pattern as `submit_chai1.sh`:

```bash
module load StdEnv/2023          # CC sysroot (glibc 2.37) for +computecanada torch wheels
module load python/3.12          # CC Python linked against sysroot glibc

# conda rfd3 env libs FIRST — lets pyarrow's libcurl find conda-forge's OpenSSL 3.2.x
# (CC sysroot only has OpenSSL 3.1.x; conda-forge pyarrow requires 3.2.x)
export LD_LIBRARY_PATH=/global/home/hpc4763/miniconda3/envs/rfd3/lib:${LD_LIBRARY_PATH:-}

# Stub libs: ze_loader, libevent, libicu — not in system ldconfig
export LD_LIBRARY_PATH=/global/home/hpc4763/RFdiffusion2/lib_stubs:${LD_LIBRARY_PATH}

export PYTHONPATH=/global/home/hpc4763/miniconda3/envs/rfd3/lib/python3.12/site-packages:${PYTHONPATH:-}

# rfd3 binary has hardcoded miniconda shebang; invoke via CC python3 to override
python3 /global/home/hpc4763/miniconda3/envs/rfd3/bin/rfd3 design ...
```

---

## Bugs Fixed vs. Original Prompt

### Bug 1: `allow_ligand_on_existing_chain` IS needed for single-chain PDB

The prompt stated this flag was NOT needed for `6E6I_chainC_final_clean.pdb`. This is incorrect.
RFD3 internally renames the single protein chain (C) to 'A' during processing. The ligands
(ZN, HVS — also on chain C in the PDB) get separated and also placed on chain 'A'. This causes
a chain name collision. The flag is required:

```json
"allow_ligand_on_existing_chain": true
```

### Bug 2: RTX 6000 (Turing SM 7.5) not supported by CC torch build

The CC `torch-2.13.0+computecanada` wheel does not include kernels for SM 7.5 (Turing
architecture). Running on RTX 6000 nodes gives:
```
CUDA error: no kernel image is available for execution on the device
```
**Fix:** Use `--gres=gpu:a100:1` (Ampere SM 8.0, supported by CC torch).

### Bug 3: conda-forge pyarrow vs CC sysroot OpenSSL conflict

conda-forge pyarrow bundles `libcurl.so.4` linked against `OPENSSL_3.2.0`. The CC sysroot
(loaded via `module load StdEnv/2023`) provides `libssl.so.3` which only has up to OpenSSL 3.1.x.
```
ImportError: libssl.so.3: version 'OPENSSL_3.2.0' not found
```
**Fix:** Prepend conda env lib to `LD_LIBRARY_PATH` before the CC sysroot libs, so pyarrow's
`libcurl` finds conda-forge's own bundled OpenSSL first.

---

## Where It Stopped — MACE-OFF23 Issue

After fixing all three bugs above, the job (12054753) ran on A100 and passed prevalidation, but
crashed during model loading:

```
PermissionError: [Errno 1] Operation not permitted:
'/net/tukwila/ncorley/datahub/MACE-OFF23_medium/global_stats.pt'
```

`/net/tukwila/` is a RosettaCommons internal network share, not accessible from Queen's CAC cluster.
RFD3 uses MACE-OFF23 (a machine learning force field) for energy scoring of output designs.

**Relevant config file:**
```
/global/home/hpc4763/miniconda3/envs/rfd3/lib/python3.12/site-packages/rfd3/configs/paths/data/default.yaml
```
This file also has other hardcoded RosettaCommons paths (`/projects/ml/...`, `/net/tukwila/...`).

**Possible fixes to investigate:**
1. Download the MACE-OFF23 model checkpoint locally and override the path via a Hydra override
   on the `rfd3 design` command line (e.g., `paths.data.mace_model_path=/local/path`)
2. Disable the MACE scoring callback via a Hydra config override
3. Check if `foundry install mace-off23` or similar command exists
4. Set `CCD_MIRROR_PATH` and `PDB_MIRROR_PATH` env vars (may also be required)
5. Check the RosettaCommons GitHub issues/discussions for cluster deployment guidance

**Last successful job IDs for reference:**
- Job 12054751 (frnt152, RTX 6000) — failed: CUDA SM 7.5 not supported
- Job 12054752 (frnt154, A100) — failed: `allow_ligand_on_existing_chain` missing
- Job 12054753 (A100) — failed: MACE-OFF23 path inaccessible ← current blocker

---

## JSON Config (final version)

```json
{
    "6E6I_active_site_rfd3": {
        "input": "/global/home/hpc4763/RFdiffusion2/pipeline_outputs/6E6I_chainC_final_clean.pdb",
        "ligand": "HVS,ZN",
        "allow_ligand_on_existing_chain": true,
        "unindex": "C6,C8,C72,C179,C190,C223,C282,C285,C286",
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
            "HVS":  "O08,C06,O07,O05,C04,C03",
            "ZN":   "ZN"
        }
    }
}
```

---

## Run Command (for reference)

```bash
python3 /global/home/hpc4763/miniconda3/envs/rfd3/bin/rfd3 design \
    out_dir="/global/home/hpc4763/RFdiffusion2/RFdiffusion3/rfd3_activesite" \
    inputs="/global/home/hpc4763/RFdiffusion2/RFdiffusion3/6E6I_as_rfd3.json" \
    ckpt_path="${HOME}/.foundry/checkpoints/rfd3_latest.ckpt" \
    diffusion_batch_size=2 \
    n_batches=1 \
    inference_sampler.num_timesteps=100 \
    dump_trajectories=True \
    prevalidate_inputs=True
```
