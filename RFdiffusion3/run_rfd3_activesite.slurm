#!/bin/bash
#SBATCH --job-name=rfd3_activesite
#SBATCH --gres=gpu:a100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/RFdiffusion3/rfd3_activesite_%j.log
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/RFdiffusion3/rfd3_activesite_%j.err

set -euo pipefail

RFD3_BIN=/global/home/hpc4763/miniconda3/envs/rfd3/bin/rfd3
RFD3_PKGS=/global/home/hpc4763/miniconda3/envs/rfd3/lib/python3.12/site-packages
CKPT="${HOME}/.foundry/checkpoints/rfd3_latest.ckpt"
JSON="/global/home/hpc4763/RFdiffusion2/RFdiffusion3/6E6I_as_rfd3.json"
OUTDIR="/global/home/hpc4763/RFdiffusion2/RFdiffusion3/rfd3_activesite"

echo "Job started: $(date)"
echo "Node: $(hostname)"
nvidia-smi

# CC sysroot (glibc 2.37) required by +computecanada torch wheels
module load StdEnv/2023
# CC Python 3.12 — linked against sysroot glibc; miniconda Python 3.12 is too old (glibc 2.28)
module load python/3.12

# Point CC Python at rfd3 env packages (same pattern as submit_chai1.sh)
export PYTHONPATH="${RFD3_PKGS}:${PYTHONPATH:-}"

# conda rfd3 env libs FIRST — lets pyarrow's libcurl find conda-forge's OpenSSL 3.2.x
# rather than the CC sysroot's OpenSSL 3.1.x (which lacks OPENSSL_3.2.0 symbol)
export LD_LIBRARY_PATH=/global/home/hpc4763/miniconda3/envs/rfd3/lib:${LD_LIBRARY_PATH:-}

# Stub libs: ze_loader (Intel GPU placeholder), libevent, libicu — not in system ldconfig
export LD_LIBRARY_PATH=/global/home/hpc4763/RFdiffusion2/lib_stubs:${LD_LIBRARY_PATH}

echo "Python: $(which python3) — $(python3 --version)"
python3 -c "import torch; print('torch', torch.__version__, '| CUDA:', torch.cuda.is_available())"

mkdir -p "${OUTDIR}"

# Invoke rfd3 via CC python3 (overrides hardcoded shebang in the rfd3 binary)
time python3 "${RFD3_BIN}" design \
    out_dir="${OUTDIR}" \
    inputs="${JSON}" \
    ckpt_path="${CKPT}" \
    diffusion_batch_size=2 \
    n_batches=1 \
    inference_sampler.num_timesteps=100 \
    dump_trajectories=True \
    prevalidate_inputs=True

echo "Job finished: $(date)"
echo "Output files:"
ls -lh "${OUTDIR}/"
