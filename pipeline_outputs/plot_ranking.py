#!/usr/bin/env python3
"""
Stacked bar chart of design rankings with per-criterion contribution.
Uses equal-weight min-max scoring across 5 metrics (conf_overall and pLDDT_all excluded).
pLDDT_all dropped in favour of pLDDT_cat (strictly more relevant to active-site function).

Usage (from RFdiffusion2/ with an env that has matplotlib + numpy):
    conda run -p ~/anaconda3/envs/deep python pipeline_outputs/plot_ranking.py
"""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

REPO        = Path(__file__).resolve().parent
SRC         = REPO / "results_summary.csv"
RANKED_CSV  = REPO / "results_ranked.csv"
OUT_PNG     = REPO / "design_ranking_stacked.png"

# ── Data ───────────────────────────────────────────────────────────────────
rows = list(csv.DictReader(open(SRC)))

raw_keys  = ["conf_ligand", "pLDDT_cat", "RMSD_Ca", "RMSD_lig", "Vina_dG"]
direction = [1,             1,           -1,         -1,          -1]
labels_m  = ["conf_ligand", "pLDDT_cat", "RMSD_Cα", "RMSD_lig", "Vina ΔG"]

COLORS = ["#a39193", "#f6e0b5", "#ef9a9a", "#aa6f73", "#641340"]

# ── Min-max scaling ────────────────────────────────────────────────────────
data = {k: np.array([float(r[k]) for r in rows]) for k in raw_keys}

n = len(raw_keys)
contributions = {}
for k, d, lbl in zip(raw_keys, direction, labels_m):
    v = data[k]
    lo, hi = v.min(), v.max()
    scaled = (v - lo) / (hi - lo) if d == 1 else (hi - v) / (hi - lo)
    contributions[lbl] = scaled / n

total_scores = sum(contributions.values())

# ── Rank and save updated CSV ──────────────────────────────────────────────
order_idx = np.argsort(total_scores)[::-1]
with open(RANKED_CSV, "w", newline="") as fh:
    writer = csv.writer(fh)
    writer.writerow(["rank", "seq_id", "run", "score"])
    for rank, i in enumerate(order_idx, 1):
        writer.writerow([rank, rows[i]["seq_id"], rows[i]["run"],
                         round(float(total_scores[i]), 4)])
print("Saved:", RANKED_CSV)

# Re-read for plot ordering and shading
ranked = list(csv.DictReader(open(RANKED_CSV)))
order   = [r["seq_id"] for r in ranked]
idx     = [next(i for i, r in enumerate(rows) if r["seq_id"] == sid) for sid in order]
xlabels = [sid.replace("6E6I_", "") for sid in order]

# ── Plot ───────────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(15, 6))

bottoms = np.zeros(len(idx))
for lbl, color in zip(labels_m, COLORS):
    vals = contributions[lbl][idx]
    ax.bar(range(len(idx)), vals, bottom=bottoms,
           color=color, label=lbl, edgecolor="white", linewidth=0.3)
    bottoms += vals

# Rank labels on top of each bar
for i, (score, r) in enumerate(zip(total_scores[idx], ranked)):
    ax.text(i, float(score) + 0.01, f"#{r['rank']} – {float(score):.2f}",
            ha="center", va="bottom", fontsize=5.5, color="#222222")

# Light shading for crossprotomer bars
for i, r in enumerate(ranked):
    if r["run"] == "crossprotomer":
        ax.axvspan(i - 0.5, i + 0.5, color="#888888", alpha=0.18, zorder=0)

ax.set_xticks(range(len(xlabels)))
ax.set_xticklabels(xlabels, rotation=45, ha="right", fontsize=7.5)
ax.set_ylabel("Composite score (equal-weight, 0–1)", fontsize=10)
ax.set_title("Design ranking — per-criterion contribution\n"
             "(shaded = crossprotomer; each criterion contributes up to 1/5)", fontsize=11)
ax.set_xlim(-0.6, len(xlabels) - 0.4)
ax.set_ylim(0, 1.05)
ax.legend(loc="upper right", fontsize=8.5, framealpha=0.9,
          title="Criterion", title_fontsize=9)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

plt.tight_layout()
plt.savefig(OUT_PNG, dpi=150)
print("Saved:", OUT_PNG)
