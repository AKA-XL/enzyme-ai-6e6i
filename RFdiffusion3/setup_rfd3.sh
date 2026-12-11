#!/bin/bash
# Run on the login node (internet access required).
# Creates the rfd3 conda env and downloads the checkpoint.
set -euo pipefail

CONDA_BASE=/global/home/hpc4763/miniconda3
CKPT_DIR="${HOME}/.foundry/checkpoints"

echo "=== Step 1: Create rfd3 conda environment (Python 3.12) ==="
"${CONDA_BASE}/bin/conda" create -n rfd3 python=3.12 -c conda-forge -y

echo "=== Step 2: Install atomworks ==="
"${CONDA_BASE}/envs/rfd3/bin/pip" install \
    "git+https://github.com/RosettaCommons/atomworks.git"

echo "=== Step 3: Install rc-foundry with rfd3 extra ==="
"${CONDA_BASE}/envs/rfd3/bin/pip" install \
    "rc-foundry[rfd3] @ git+https://github.com/RosettaCommons/foundry.git"

echo "=== Step 4: Download RFD3 checkpoint (~2.7 GB) to ${CKPT_DIR} ==="
mkdir -p "${CKPT_DIR}"
"${CONDA_BASE}/envs/rfd3/bin/foundry" install rfd3 --checkpoint-dir "${CKPT_DIR}"

echo "=== Setup complete ==="
echo "Checkpoint: $(ls -lh ${CKPT_DIR}/rfd3_latest.ckpt 2>/dev/null || echo 'NOT FOUND')"
echo "rfd3 binary: $(${CONDA_BASE}/envs/rfd3/bin/rfd3 --version 2>/dev/null || echo 'check above for errors')"
