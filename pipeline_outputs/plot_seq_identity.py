#!/usr/bin/env python3
"""
32×32 pairwise sequence identity heatmap for all 6E6I designs.
Same-length pairs: direct residue comparison.
Different-length pairs: LCS-based identity via difflib (identity = matches / longer_length).

Run: conda run -p ~/anaconda3/envs/deep python pipeline_outputs/plot_seq_identity.py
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
OUT_PNG    = REPO / "pipeline_outputs/sequence_identity_heatmap.png"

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

# ── Pairwise identity ─────────────────────────────────────────────────────────
def seq_identity(s1, s2):
    if len(s1) == len(s2):
        return 100.0 * sum(a == b for a, b in zip(s1, s2)) / len(s1)
    m = difflib.SequenceMatcher(None, s1, s2, autojunk=False)
    matches = sum(n for _, _, n in m.get_matching_blocks())
    return 100.0 * matches / max(len(s1), len(s2))

# ── Load data ─────────────────────────────────────────────────────────────────
all_seqs = {**parse_fasta(FASTA_T100), **parse_fasta(FASTA_CP)}
rank_map = {r["seq_id"]: r["rank"] for r in csv.DictReader(open(RANKED_CSV))}

groups = {
    "T100_d0": [f"6E6I_T100_d0_s{i}" for i in range(8)],
    "T100_d1": [f"6E6I_T100_d1_s{i}" for i in range(8)],
    "cp_d0":   [f"6E6I_cp_d0_s{i}"   for i in range(8)],
    "cp_d1":   [f"6E6I_cp_d1_s{i}"   for i in range(8)],
}
order = [sid for g in groups.values() for sid in g]

# Tick labels: short name + rank, colored by backbone group
GROUP_COLORS = {"T100_d0": "#c0392b", "T100_d1": "#8e44ad",
                "cp_d0": "#1a6b2e",   "cp_d1": "#1a4f8e"}
sid_to_group = {sid: g for g, sids in groups.items() for sid in sids}
tick_labels  = [f"{sid.replace('6E6I_', '')}\n(#{rank_map[sid]})" for sid in order]

# ── Identity matrix ───────────────────────────────────────────────────────────
n = len(order)
mat = np.zeros((n, n))
for i, s1 in enumerate(order):
    for j, s2 in enumerate(order):
        mat[i, j] = seq_identity(all_seqs[s1], all_seqs[s2])

off_diag = mat[np.eye(n, dtype=bool) == 0]
print(f"Identity range (off-diagonal): {off_diag.min():.1f}% – {off_diag.max():.1f}%")
print(f"Within-backbone mean: ", end="")
for g, sids in groups.items():
    idx = [order.index(s) for s in sids]
    sub = mat[np.ix_(idx, idx)]
    mask = np.eye(len(idx), dtype=bool)
    print(f"{g}={sub[~mask].mean():.1f}%", end="  ")
print()

# ── Plot ──────────────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(14, 12))

im = ax.imshow(mat, cmap="Blues", vmin=0, vmax=100, aspect="auto")
cb = plt.colorbar(im, ax=ax, shrink=0.75, pad=0.02)
cb.set_label("Sequence identity (%)", fontsize=10)

ax.set_xticks(range(n))
ax.set_yticks(range(n))
ax.set_xticklabels(tick_labels, rotation=90, fontsize=6, ha="center")
ax.set_yticklabels(tick_labels, fontsize=6)

# Color tick labels by backbone group
for spine in ax.get_xticklabels():
    idx = tick_labels.index(spine.get_text())
    spine.set_color(GROUP_COLORS[sid_to_group[order[idx]]])
for spine in ax.get_yticklabels():
    idx = tick_labels.index(spine.get_text())
    spine.set_color(GROUP_COLORS[sid_to_group[order[idx]]])

# Cell value annotations
for i in range(n):
    for j in range(n):
        v = mat[i, j]
        txt_color = "white" if v > 60 else "#333333"
        ax.text(j, i, f"{v:.0f}", ha="center", va="center",
                fontsize=4, color=txt_color)

# Backbone group separator lines
for b in [8, 16, 24]:
    ax.axhline(b - 0.5, color="white", linewidth=2.0)
    ax.axvline(b - 0.5, color="white", linewidth=2.0)

# Backbone group bracket labels above and to the left
boundaries = [0, 8, 16, 24, 32]
for k, (gname, start) in enumerate(zip(groups.keys(), boundaries[:-1])):
    mid = (start + boundaries[k + 1]) / 2 - 0.5
    c = list(GROUP_COLORS.values())[k]
    ax.annotate(gname, xy=(mid, -0.5), xycoords="data",
                xytext=(mid, -3.5), textcoords="data",
                ha="center", va="center", fontsize=8,
                fontweight="bold", color=c,
                arrowprops=dict(arrowstyle="-", color=c, lw=0.8))
    ax.annotate(gname, xy=(-0.5, mid), xycoords="data",
                xytext=(-3.5, mid), textcoords="data",
                ha="center", va="center", fontsize=8,
                fontweight="bold", color=c, rotation=90,
                arrowprops=dict(arrowstyle="-", color=c, lw=0.8))

ax.set_xlim(-0.5, n - 0.5)
ax.set_ylim(n - 0.5, -0.5)

# Legend for group colors
from matplotlib.patches import Patch
legend_handles = [Patch(color=c, label=g) for g, c in GROUP_COLORS.items()]
ax.legend(handles=legend_handles, loc="lower right",
          fontsize=8, title="Backbone", title_fontsize=9,
          framealpha=0.9, bbox_to_anchor=(1.18, 0))

ax.set_title("Pairwise sequence identity — all 32 6E6I designs\n"
             "(grouped by RFdiffusion backbone, rank in parentheses)",
             fontsize=11, pad=30)

plt.tight_layout()
plt.savefig(OUT_PNG, dpi=150, bbox_inches="tight")
print("Saved:", OUT_PNG)
