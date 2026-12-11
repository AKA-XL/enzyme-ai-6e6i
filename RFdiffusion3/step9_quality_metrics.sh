#!/bin/bash
#SBATCH --job-name=qc_rfd3
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/RFdiffusion3/logs/qc_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/RFdiffusion3/logs/qc_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00

echo "Job started: $(date)"
echo "Running on node: $(hostname)"

RFD3_DIR=/global/home/hpc4763/RFdiffusion2/RFdiffusion3
OUT_DIR="${RFD3_DIR}/pipeline_outputs"
FASTA="${RFD3_DIR}/rfd3_all_designs.fasta"

# ── 1. TMHMM (requires StdEnv/2020) ──────────────────────────────────────────
echo ""
echo "=== TMHMM ==="
module load StdEnv/2020
module load tmhmm/2.0c

tmhmm_out="${OUT_DIR}/tmhmm_results.txt"
tmhmm --short < "${FASTA}" > "${tmhmm_out}"
echo "TMHMM done → ${tmhmm_out}"

# Parse TM helix count per design
python3 - <<'PY'
import re, sys
from pathlib import Path
out = Path("/global/home/hpc4763/RFdiffusion2/RFdiffusion3/pipeline_outputs/tmhmm_results.txt")
if not out.exists():
    print("tmhmm_results.txt not found")
    sys.exit(0)
print(f"\n{'Design':<30} {'PredHel':>8} {'TM?':>6}")
print("─" * 48)
flagged = []
for line in out.read_text().splitlines():
    if not line.strip() or line.startswith("#"):
        continue
    parts = line.split()
    if len(parts) < 2:
        continue
    seq_id = parts[0]
    # "PredHel=N" field
    pred_hel = 0
    for p in parts:
        if p.startswith("PredHel="):
            pred_hel = int(p.split("=")[1])
            break
    flag = "⚠" if pred_hel > 0 else ""
    print(f"{seq_id:<30} {pred_hel:>8} {flag:>6}")
    if pred_hel > 0:
        flagged.append(seq_id)
print(f"\n{len(flagged)} design(s) flagged with TM helices: {flagged}")
PY

# ── 2. Protein-Sol ────────────────────────────────────────────────────────────
echo ""
echo "=== Protein-Sol ==="
PROTEINSOL_DIR=/global/home/hpc4763/RFdiffusion2/protein-sol-sequence-prediction-software

if [[ ! -d "${PROTEINSOL_DIR}" ]]; then
    echo "WARNING: Protein-Sol directory not found: ${PROTEINSOL_DIR}"
    echo "Skipping Protein-Sol."
else
    cp "${FASTA}" "${PROTEINSOL_DIR}/rfd3_designs_input.fasta"
    cd "${PROTEINSOL_DIR}"
    bash multiple_prediction_wrapper_export.sh rfd3_designs_input.fasta
    cp seq_prediction.txt "${OUT_DIR}/proteinsol_seq_prediction.txt"
    echo "Protein-Sol done → ${OUT_DIR}/proteinsol_seq_prediction.txt"

    # Parse scaled_sol and key z-scores from output
    python3 - <<'PY'
import re
from pathlib import Path
pred_file = Path("/global/home/hpc4763/RFdiffusion2/protein-sol-sequence-prediction-software/seq_prediction.txt")
out_csv   = Path("/global/home/hpc4763/RFdiffusion2/RFdiffusion3/pipeline_outputs/proteinsol_results.csv")
if not pred_file.exists():
    print("seq_prediction.txt not found")
    exit()

import csv
rows = []
current_id = None
in_pred    = False
in_devs    = False
row = {}

for line in pred_file.read_text().splitlines():
    # Sequence ID line
    if line.startswith("SEQUENCE NAME:"):
        if row:
            rows.append(row)
        current_id = line.split(":", 1)[1].strip()
        row = {"seq_id": current_id}
        in_pred = in_devs = False

    elif "SEQUENCE PREDICTIONS" in line:
        in_pred = True
        in_devs = False
    elif "SEQUENCE DEVIATIONS" in line:
        in_devs = True
        in_pred = False

    elif in_pred and "scaled_sol" in line:
        m = re.search(r"scaled_sol\s*=\s*([\d.]+)", line)
        if m: row["scaled_sol"] = float(m.group(1))
    elif in_pred and "pI" in line:
        m = re.search(r"pI\s*=\s*([\d.]+)", line)
        if m: row["pI"] = float(m.group(1))
    elif in_pred and "percent_sol" in line:
        m = re.search(r"percent_sol\s*=\s*([\d.]+)", line)
        if m: row["percent_sol"] = float(m.group(1))

    elif in_devs:
        for key in ("mem_z", "chr_z", "fld_z"):
            if key in line:
                m = re.search(rf"{key}\s*=\s*([-\d.]+)", line)
                if m: row[key] = float(m.group(1))

if row:
    rows.append(row)

fields = ["seq_id", "scaled_sol", "percent_sol", "pI", "mem_z", "chr_z", "fld_z"]
rows.sort(key=lambda r: -(r.get("scaled_sol") or 0))
with open(out_csv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)
print(f"Protein-Sol results → {out_csv} ({len(rows)} entries)")
print(f"\n{'Rank':<5} {'seq_id':<28} {'scaled_sol':>10} {'pI':>6} {'mem_z':>7} {'Pass?':>6}")
print("─" * 65)
for i, r in enumerate(rows, 1):
    ss  = f"{r.get('scaled_sol', 0):.3f}"
    pi  = f"{r.get('pI', 0):.2f}"
    mz  = f"{r.get('mem_z', 0):.2f}"
    ok  = "✓" if r.get("scaled_sol", 0) >= 0.45 else "✗"
    print(f"{i:<5} {r['seq_id']:<28} {ss:>10} {pi:>6} {mz:>7} {ok:>6}")
PY
fi

# ── 3. SAP ────────────────────────────────────────────────────────────────────
echo ""
echo "=== SAP ==="
module load StdEnv/2023
module load python/3.10
export PYTHONPATH=/global/home/hpc4763/miniconda3/envs/chai1_env/lib/python3.10/site-packages:$PYTHONPATH
export LD_LIBRARY_PATH=/global/home/hpc4763/RFdiffusion2/lib_stubs:$LD_LIBRARY_PATH

python3 "${RFD3_DIR}/step9_compute_sap.py"

echo ""
echo "Quality metrics complete. Results in:"
echo "  ${OUT_DIR}/tmhmm_results.txt"
echo "  ${OUT_DIR}/proteinsol_results.csv"
echo "  ${OUT_DIR}/sap_results.csv"
echo "Job finished: $(date)"
