# Archive manifest

This repository is the **complete archive** of the 6E6I de novo enzyme design
project. It is not a mirror: the `.git` directory lives inside the working
tree itself on the Queen's CAC HPC cluster, so there is no second copy to keep
in step.

```
/global/home/hpc4763/RFdiffusion2        (47 GB, ~8,800 files)
```

Everything needed to reproduce, resume or re-analyse the work is tracked here.
This file records what is *not* in git, and why, so nothing is silently missing.

## Git LFS is required

The 275 production trajectories (`*.dcd`, 24.4 GB) are stored through
[Git LFS](https://git-lfs.com). A plain `git clone` gives you small pointer
files instead of trajectories. To get the real data:

```bash
git lfs install
git clone https://github.com/AKA-XL/enzyme-ai-6e6i.git
# or, in an existing clone:
git lfs pull
```

Trajectory distribution:

| Tree | Files | Size |
|---|---|---|
| `namd_md/` | 187 | 17.37 GB |
| `TSA_GAFF2_MD/` | 75 | 5.38 GB |
| `TSA_MD/` | 13 | 1.64 GB |

Each trajectory sits beside its `solvated.psf` topology, which is tracked in
ordinary git — so topology, restart state (`*.coor`, `*.vel`, `*.xsc`) and
scheduler logs are all available even without an LFS pull.

## Deliberately not tracked

### 1. Redownloadable model weights and containers — 14.4 GB

Not archived because they are byte-identical to public releases and would
dominate the repository. Fetch them as below.

| Path on cluster | Size | How to obtain |
|---|---|---|
| `chai.sif` | 8.01 GB | Apptainer image built for Chai-1; rebuild from the project's definition file |
| `chai_weights/esm/traced_sdpa_esm2_t36_3B_UR50D_fp16.pt` | 5.29 GB | `download_chai_weights.py` (in `pipeline_outputs/`) |
| `chai_weights/models_v2/trunk.pt` | 604 MB | same |
| `chai_weights/models_v2/diffusion_module.pt` | 454 MB | same |
| `chai_weights/` (8 files total) | 6.6 GB | same |
| `LigandMPNN/model_params/ligandmpnn_v_32_020_25.pt` | 10 MB | LigandMPNN upstream `get_model_params.sh` |

LigandMPNN *score outputs* (`*.pt` under `LigandMPNN/outputs/` and
`ligy_validation/phase5_ligmpnn/scores/`) are results, not weights, and **are**
tracked.

### 2. Superseded backup duplicates — 3.2 GB

| Pattern | Files | Size |
|---|---|---|
| `*.BAK` | 140 | 2.72 GB |
| `*.old` | 1,078 | 0.43 GB |
| `*_BACKUP`, `*.bak_geometry_bug` | 6 | small |

These are earlier copies of files that are themselves tracked. The
`*.bak_geometry_bug` files in particular are pre-fix copies from the TSA GAFF2
geometry bug; the corrected versions are the tracked ones.

### 3. Python and notebook scratch

`__pycache__/`, `*.pyc`, `*.apkl`, `.ipynb_checkpoints/` — all regenerable.

### 4. Nested git metadata — 31 files

`LigandMPNN/` was obtained as a git clone and still carries its own `.git/`
directory on the cluster (`HEAD`, `packed-refs`, pack/index files, hook
samples). Git cannot track another repository's internals; the LigandMPNN
*working files* are all tracked here. Upstream:
<https://github.com/dauparas/LigandMPNN>.

### 5. Cluster-specific library stubs — 5 symlinks

`lib_stubs/*.so` are symlinks into `/cvmfs` (libicudata, libicuuc, libevent,
libze_loader). They are runtime shims for this cluster's software stack, not
project data, so they are committed as links and will dangle elsewhere — which
is correct, since the targets would be the wrong binaries on another machine.

The three CHARMM parameter files in `namd_md/toppar/` were also `/cvmfs`
symlinks and **are** required to rerun the simulations, so they have been
replaced with the real files.

## Audit result

As of the latest commit, 7,267 files are tracked. Everything absent falls into
the categories above:

| Category | Files |
|---|---|
| `*.old` / `*.BAK` / `*_BACKUP` / `*.bak_geometry_bug` | 1,224 |
| `*.dcd` (Git LFS — see above) | 275 |
| `__pycache__` / `*.pyc` | 23 |
| Nested `LigandMPNN/.git/` metadata | 31 |
| Weights and containers (`*.pt`, `*.sif`) | 9 |

Nothing outside these categories is missing; the residual is zero.

## Verifying completeness

To compare a clone against the cluster tree:

```bash
cd /global/home/hpc4763/RFdiffusion2
find . -type f -printf '%P\n' | sort > /tmp/cluster.txt
git -C /path/to/clone ls-files | sort > /tmp/repo.txt
comm -23 /tmp/cluster.txt /tmp/repo.txt   # on cluster only - should match the
                                          # three categories above
```
