#!/bin/bash
#SBATCH --job-name=lmpnn_rfd3
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/RFdiffusion3/logs/ligandmpnn_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/RFdiffusion3/logs/ligandmpnn_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:30:00

# CPU-only job: LigandMPNN auto-detects CUDA; falls back to CPU when no GPU present.
# Matches the pattern from ligy_validation/phase5_ligmpnn/submit_ligmpnn_score.sh
# which ran successfully on CAC CPU nodes (Chai-1 job 11966910/11 used frnt154 A100,
# but LigandMPNN inference for small designs is fast enough on CPU).

echo "Job started: $(date)"
echo "Running on node: $(hostname)"

module load StdEnv/2023
module load python/3.10
export PYTHONPATH=/global/home/hpc4763/miniconda3/envs/chai1_env/lib/python3.10/site-packages:$PYTHONPATH
export LD_LIBRARY_PATH=/global/home/hpc4763/RFdiffusion2/lib_stubs:$LD_LIBRARY_PATH

# Numpy fix: chai1_env ships numpy>=2.0 which breaks on CC login-node GLIBC.
# Install a GLIBC-compatible numpy<2.0 to a local temp dir and prepend it.
NUMPY_OVERRIDE=/tmp/numpy_fix_lmpnn_${SLURM_JOB_ID}
mkdir -p "$NUMPY_OVERRIDE"
# ml_collections: required by LigandMPNN/openfold/config.py (always imported by run.py)
# numpy<1.24: np.int was removed in 1.24; CC only has 1.22.4+computecanada below that threshold
# Install numpy separately so a version mismatch doesn't block ml_collections/dm-tree/biopython
python3 -m pip install --quiet --target="$NUMPY_OVERRIDE" "numpy<1.24" 2>&1 | tail -3
python3 -m pip install --quiet --target="$NUMPY_OVERRIDE" "ml_collections" "dm-tree" "biopython" 2>&1 | tail -3
export PYTHONPATH="${NUMPY_OVERRIDE}:${PYTHONPATH}"

python3 -c "import numpy; print('numpy:', numpy.__version__, numpy.__file__)"
python3 -c "import ml_collections; print('ml_collections OK')"
python3 -c "import tree; print('dm-tree (tree) OK')"
python3 -c "import Bio; print('biopython OK')"
python3 -c "import torch; print('torch:', torch.__version__, '| CUDA:', torch.cuda.is_available())"

RFD3_DIR=/global/home/hpc4763/RFdiffusion2/RFdiffusion3
LMPNN_DIR=/global/home/hpc4763/RFdiffusion2/LigandMPNN
CKPT="${LMPNN_DIR}/model_params/ligandmpnn_v_32_020_25.pt"

PDB_MULTI="${RFD3_DIR}/ligandmpnn/pdb_path_multi.json"
FIXED_MULTI="${RFD3_DIR}/ligandmpnn/fixed_residues_multi.json"
OUT_DIR="${RFD3_DIR}/ligandmpnn"

for f in "${CKPT}" "${PDB_MULTI}" "${FIXED_MULTI}"; do
    if [[ ! -f "$f" ]]; then
        echo "ERROR: required file not found: $f"
        exit 1
    fi
done

# LigandMPNN must be run from its directory (imports data_utils, model_utils, etc.)
cd "${LMPNN_DIR}"

python3 run.py \
    --model_type ligand_mpnn \
    --checkpoint_ligand_mpnn "${CKPT}" \
    --pdb_path_multi "${PDB_MULTI}" \
    --fixed_residues_multi "${FIXED_MULTI}" \
    --omit_AA "XC" \
    --temperature 0.1 \
    --number_of_batches 8 \
    --batch_size 1 \
    --out_folder "${OUT_DIR}"

echo "Job finished: $(date)"
