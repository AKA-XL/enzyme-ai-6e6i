#!/usr/bin/env python3
"""
Family-level sequence identity zoom-in: two 16×16 panels.
  Left:  T100 family (d0_s0-7 + d1_s0-7) — within-backbone blocks on diagonal,
         cross-backbone off-diagonal.
  Right: cp family   (d0_s0-7 + d1_s0-7) — same layout.
Sequences within each backbone ordered by composite score rank (best = top/left).

Run: conda run -p ~/anaconda3/envs/deep python pipeline_outputs/plot_seq_identity_family.py
"""
import csv
import difflib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from pathlib import Path

REPO       = Path(__file__).resolve().parent.parent
FASTA_T100 = REPO / "pipeline_outputs/6E6I_designs_T100.fasta"
FASTA_CP   = REPO / "pipeline_outputs/6E6I_crossprotomer_designs.fasta"
RANKED_CSV = REPO / "pipeline_outputs/results_ranked.csv"
OUT_PNG    = REPO / "pipeline_outputs/sequence_identity_family.png"

# ── Parsers ───────────────────────────────────────────────────────────────────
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

# ── Load ──────────────────────────────────────────────────────────────────────
all_seqs  = {**parse_fasta(FASTA_T100), **parse_fasta(FASTA_CP)}
ranked    = list(csv.DictReader(open(RANKED_CSV)))
rank_map  = {r["seq_id"]: int(r["rank"])    for r in ranked}
score_map = {r["seq_id"]: float(r["score"]) for r in ranked}

def rank_sorted(sids):
    return sorted(sids, key=lambda s: rank_map[s])

# Two families, each with two backbones
families = {
    "T100": {
        "d0": rank_sorted([f"6E6I_T100_d0_s{i}" for i in range(8)]),
        "d1": rank_sorted([f"6E6I_T100_d1_s{i}" for i in range(8)]),
        "colors": ("#c0392b", "#8e44ad"),   # d0 red, d1 purple
    },
    "cp": {
        "d0": rank_sorted([f"6E6I_cp_d0_s{i}" for i in range(8)]),
        "d1": rank_sorted([f"6E6I_cp_d1_s{i}" for i in range(8)]),
        "colors": ("#1a6b2e", "#1a4f8e"),   # d0 green, d1 blue
    },
}

def tick_label(sid):
    short = sid.replace("6E6I_", "")
    return f"{short}\n(#{rank_map[sid]}, {score_map[sid]:.2f})"

# ── Plot ──────────────────────────────────────────────────────────────────────
fig, axes = plt.subplots(1, 2, figsize=(18, 8))

for ax, (fname, fdata) in zip(axes, families.items()):
    d0_sids   = fdata["d0"]
    d1_sids   = fdata["d1"]
    c_d0, c_d1 = fdata["colors"]
    order     = d0_sids + d1_sids          # d0 first (rows/cols 0-7), d1 second (8-15)
    n         = len(order)                  # 16

    # Identity matrix
    mat = np.zeros((n, n))
    for i, s1 in enumerate(order):
        for j, s2 in enumerate(order):
            mat[i, j] = seq_identity(all_seqs[s1], all_seqs[s2])

    # Stats
    wb_d0 = mat[:8, :8]; wb_d1 = mat[8:, 8:]
    cb    = mat[:8, 8:]
    mask8 = np.eye(8, dtype=bool)
    print(f"{fname}  within-d0: {wb_d0[~mask8].mean():.1f}%  "
          f"within-d1: {wb_d1[~mask8].mean():.1f}%  "
          f"cross-backbone: {cb.mean():.1f}%")

    im = ax.imshow(mat, cmap="Blues", vmin=0, vmax=100, aspect="auto")
    cb_bar = plt.colorbar(im, ax=ax, shrink=0.75, pad=0.03)
    cb_bar.set_label("Sequence identity (%)", fontsize=9)

    # Tick labels, colored by backbone
    labels = [tick_label(s) for s in order]
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels(labels, rotation=90, fontsize=6.5, ha="center")
    ax.set_yticklabels(labels, fontsize=6.5)
    for k, tl in enumerate(ax.get_xticklabels()):
        tl.set_color(c_d0 if k < 8 else c_d1)
    for k, tl in enumerate(ax.get_yticklabels()):
        tl.set_color(c_d0 if k < 8 else c_d1)

    # Cell annotations
    for i in range(n):
        for j in range(n):
            v = mat[i, j]
            txt_col = "white" if v > 60 else "#333333"
            ax.text(j, i, f"{v:.0f}", ha="center", va="center",
                    fontsize=5.5, color=txt_col)

    # Separator line between d0 and d1 blocks
    ax.axhline(7.5, color="white", linewidth=2.5)
    ax.axvline(7.5, color="white", linewidth=2.5)

    # Outline the two within-backbone blocks
    for pos in [0, 8]:
        ax.add_patch(Rectangle((pos - 0.5, pos - 0.5), 8, 8,
                               fill=False, edgecolor="#555555",
                               linewidth=1.5, linestyle="--", zorder=4))

    # Backbone labels (above columns, left of rows)
    for pos, label_txt, color in [(3.5, f"{fname}_d0", c_d0),
                                   (11.5, f"{fname}_d1", c_d1)]:
        ax.text(pos, -2.0, label_txt, ha="center", va="center",
                fontsize=9, fontweight="bold", color=color,
                transform=ax.transData)
        ax.text(-2.0, pos, label_txt, ha="center", va="center",
                fontsize=9, fontweight="bold", color=color, rotation=90,
                transform=ax.transData)

    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_title(f"{fname} family — within and cross-backbone identity\n"
                 f"(dashed box = within-backbone; off-diagonal = cross-backbone)",
                 fontsize=10, pad=25)

fig.suptitle("Sequence identity zoom-in by family\n"
             "(sequences ordered by composite score rank within each backbone)",
             fontsize=12, y=1.03)

plt.tight_layout()
plt.savefig(OUT_PNG, dpi=150, bbox_inches="tight")
print("Saved:", OUT_PNG)
