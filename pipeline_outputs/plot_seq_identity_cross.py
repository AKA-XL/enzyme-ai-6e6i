#!/usr/bin/env python3
"""
Cross-backbone sequence identity heatmaps within each design family.
  Left panel:  T100_d0 (rows) × T100_d1 (cols)  — 8×8
  Right panel: cp_d0   (rows) × cp_d1   (cols)  — 8×8
Both axes ordered by composite score rank (best rank = top/left).

Run: conda run -p ~/anaconda3/envs/deep python pipeline_outputs/plot_seq_identity_cross.py
"""
import csv
import difflib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

REPO       = Path(__file__).resolve().parent.parent
FASTA_T100 = REPO / "pipeline_outputs/6E6I_designs_T100.fasta"
FASTA_CP   = REPO / "pipeline_outputs/6E6I_crossprotomer_designs.fasta"
RANKED_CSV = REPO / "pipeline_outputs/results_ranked.csv"
OUT_PNG    = REPO / "pipeline_outputs/sequence_identity_cross_backbone.png"

# ── Parse FASTA ───────────────────────────────────────────────────────────────
def parse_fasta(path):
    seqs, name, seq = {}, None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(seq)
            name = line[1:].split()[0]
            seq = []
        else:
            seq.append(line.strip())
    if name:
        seqs[name] = "".join(seq)
    return seqs

def seq_identity(s1, s2):
    if len(s1) == len(s2):
        return 100.0 * sum(a == b for a, b in zip(s1, s2)) / len(s1)
    m = difflib.SequenceMatcher(None, s1, s2, autojunk=False)
    matches = sum(n for _, _, n in m.get_matching_blocks())
    return 100.0 * matches / max(len(s1), len(s2))

# ── Load data ─────────────────────────────────────────────────────────────────
all_seqs = {**parse_fasta(FASTA_T100), **parse_fasta(FASTA_CP)}
ranked   = list(csv.DictReader(open(RANKED_CSV)))
rank_map  = {r["seq_id"]: int(r["rank"])   for r in ranked}
score_map = {r["seq_id"]: float(r["score"]) for r in ranked}

# Groups sorted by composite score rank (best first)
def rank_sorted(sids):
    return sorted(sids, key=lambda s: rank_map[s])

groups = {
    "T100_d0": rank_sorted([f"6E6I_T100_d0_s{i}" for i in range(8)]),
    "T100_d1": rank_sorted([f"6E6I_T100_d1_s{i}" for i in range(8)]),
    "cp_d0":   rank_sorted([f"6E6I_cp_d0_s{i}"   for i in range(8)]),
    "cp_d1":   rank_sorted([f"6E6I_cp_d1_s{i}"   for i in range(8)]),
}

def label(sid):
    short = sid.replace("6E6I_", "")
    return f"{short}\n(#{rank_map[sid]}, {score_map[sid]:.2f})"

def cross_matrix(row_sids, col_sids):
    mat = np.zeros((len(row_sids), len(col_sids)))
    for i, s1 in enumerate(row_sids):
        for j, s2 in enumerate(col_sids):
            mat[i, j] = seq_identity(all_seqs[s1], all_seqs[s2])
    return mat

# ── Compute ───────────────────────────────────────────────────────────────────
panels = [
    ("T100 family: d0 vs d1", groups["T100_d0"], groups["T100_d1"],
     "#c0392b", "#8e44ad"),
    ("cp family: d0 vs d1", groups["cp_d0"], groups["cp_d1"],
     "#1a6b2e", "#1a4f8e"),
]

for title, rows, cols, _, _ in panels:
    mat = cross_matrix(rows, cols)
    print(f"{title}: identity {mat.min():.1f}% – {mat.max():.1f}%"
          f"  mean {mat.mean():.1f}%")

# ── Plot ──────────────────────────────────────────────────────────────────────
fig, axes = plt.subplots(1, 2, figsize=(16, 7))

for ax, (title, row_sids, col_sids, row_color, col_color) in zip(axes, panels):
    mat = cross_matrix(row_sids, col_sids)

    im = ax.imshow(mat, cmap="Blues", vmin=0, vmax=100, aspect="auto")
    plt.colorbar(im, ax=ax, shrink=0.75, pad=0.03, label="Sequence identity (%)")

    row_labels = [label(s) for s in row_sids]
    col_labels = [label(s) for s in col_sids]
    nr, nc = len(row_sids), len(col_sids)

    ax.set_yticks(range(nr))
    ax.set_yticklabels(row_labels, fontsize=7)
    ax.set_xticks(range(nc))
    ax.set_xticklabels(col_labels, rotation=90, fontsize=7, ha="center")

    # Color axis tick labels by backbone
    for tl in ax.get_yticklabels():
        tl.set_color(row_color)
    for tl in ax.get_xticklabels():
        tl.set_color(col_color)

    # Cell annotations
    for i in range(nr):
        for j in range(nc):
            v = mat[i, j]
            txt_col = "white" if v > 60 else "#333333"
            ax.text(j, i, f"{v:.0f}", ha="center", va="center",
                    fontsize=7, color=txt_col, fontweight="bold")

    # Highlight the max-identity cell in each row (best match across backbones)
    for i in range(nr):
        j_max = int(mat[i].argmax())
        ax.add_patch(plt.Rectangle((j_max - 0.5, i - 0.5), 1, 1,
                                   fill=False, edgecolor="gold",
                                   linewidth=2.0, zorder=3))

    ax.set_title(title, fontsize=11, fontweight="bold", pad=12)
    ax.set_ylabel("d0 (ordered by rank, best = top)", fontsize=9,
                  color=row_color)
    ax.set_xlabel("d1 (ordered by rank, best = left)", fontsize=9,
                  color=col_color)

fig.suptitle("Cross-backbone sequence identity within each design family\n"
             "(gold box = most similar d1 counterpart for each d0 row)\n"
             "tick labels: name, overall rank, composite score",
             fontsize=11, y=1.02)

plt.tight_layout()
plt.savefig(OUT_PNG, dpi=150, bbox_inches="tight")
print("Saved:", OUT_PNG)
