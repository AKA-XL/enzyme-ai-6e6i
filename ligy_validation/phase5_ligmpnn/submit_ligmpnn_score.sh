#!/bin/bash
#SBATCH --job-name=ligmpnn_ligy
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/ligy_validation/phase5_ligmpnn/logs/ligmpnn_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/ligy_validation/phase5_ligmpnn/logs/ligmpnn_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:30:00

set -e   # exit immediately on any error — prevents silent failures
echo "Job started: $(date)"
echo "Node: $(hostname)"

# ── Environment ────────────────────────────────────────────────────────────────
# Same pattern used by Chai-1 (job 12003802) and Vina (job 12003923) — both
# succeeded on CPU/GPU nodes with this exact setup:
#   CC Python (module load) + chai1_env site-packages on PYTHONPATH
#   + CC-installed numpy<2.0 override prepended to PYTHONPATH

module load StdEnv/2023
module load python/3.10

# chai1_env site-packages provides torch, gemmi, etc.
export PYTHONPATH=/global/home/hpc4763/miniconda3/envs/chai1_env/lib/python3.10/site-packages:$PYTHONPATH
export LD_LIBRARY_PATH=/global/home/hpc4763/RFdiffusion2/lib_stubs:$LD_LIBRARY_PATH

# Numpy override: CC pip installs a GLIBC-compatible 1.26.4 to temp dir
export NUMPY_OVERRIDE=/tmp/numpy_fix_ligmpnn_${SLURM_JOB_ID}
mkdir -p "$NUMPY_OVERRIDE"
python3 -m pip install --quiet --target="$NUMPY_OVERRIDE" "numpy>=1.24,<2.0" 2>&1 | tail -3
export PYTHONPATH="${NUMPY_OVERRIDE}:${PYTHONPATH}"

python3 -c "import numpy; print('numpy:', numpy.__version__, numpy.__file__)"
python3 -c "import torch; print('torch:', torch.__version__)"

LIGMPNN=/global/home/hpc4763/RFdiffusion2/LigandMPNN
PHASE5=/global/home/hpc4763/RFdiffusion2/ligy_validation/phase5_ligmpnn
CHECKPOINT=${LIGMPNN}/model_params/ligandmpnn_v_32_020_25.pt

cd "$LIGMPNN"

# ── Step 1: Build holo input PDBs ─────────────────────────────────────────────
echo "--- Building holo input PDBs ---"
python3 "${PHASE5}/build_holo_inputs.py"

# ── Step 2: Score each variant ────────────────────────────────────────────────
echo "--- Running LigandMPNN scoring ---"
for VARIANT in LigY_WT LigY_S222A LigY_H223Q LigY_R234K; do
    HOLO_PDB="${PHASE5}/holo_inputs/${VARIANT}_holo.pdb"
    echo "  Scoring ${VARIANT}..."
    python3 score.py \
        --model_type                ligand_mpnn \
        --checkpoint_ligand_mpnn    "${CHECKPOINT}" \
        --pdb_path                  "${HOLO_PDB}" \
        --out_folder                "${PHASE5}/scores/" \
        --autoregressive_score      1 \
        --use_sequence              1 \
        --chains_to_design          A \
        --ligand_mpnn_cutoff_for_score 8.0 \
        --batch_size                1 \
        --number_of_batches         1 \
        --seed                      42 \
        --verbose                   1
    echo "  Done: ${PHASE5}/scores/${VARIANT}_holo.pt"
done

# ── Step 3: Extract conf_overall and conf_ligand ──────────────────────────────
echo "--- Extracting scores ---"
python3 "${PHASE5}/extract_scores.py"

echo "Job finished: $(date)"
