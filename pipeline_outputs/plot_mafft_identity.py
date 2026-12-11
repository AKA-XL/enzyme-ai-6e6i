#!/usr/bin/env python3
"""
Publication-quality pairwise sequence identity heatmaps from MAFFT L-INS-i alignment.

Identity definition (standard, as used by BLAST/UniProt):
    identical residues / aligned columns where at least one sequence is non-gap

Produces two plots:
  1. sequence_identity_mafft_32x32.png  — full 32×32 heatmap
  2. sequence_identity_mafft_family.png — family zoom-in (two 16×16 panels)

Run: conda run -p ~/anaconda3/envs/deep python pipeline_outputs/plot_mafft_identity.py
"""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from pathlib import Path

REPO      = Path(__file__).resolve().parent.parent
ALN_FASTA = REPO / "pipeline_outputs/all32_aligned.fasta"
RANKED_CSV = REPO / "pipeline_outputs/results_ranked.csv"
OUT_32x32  = REPO / "pipeline_outputs/sequence_identity_mafft_32x32.png"
OUT_FAMILY = REPO / "pipeline_outputs/sequence_identity_mafft_family.png"

# ── Parse aligned FASTA ───────────────────────────────────────────────────────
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

# ── Pairwise identity from MSA ────────────────────────────────────────────────
def msa_identity(a1, a2):
    """
    Percent identity over aligned positions where at least one sequence
    is non-gap (standard BLAST/UniProt definition).
    """
    identical = aligned = 0
    for c1, c2 in zip(a1, a2):
        if c1 == "-" and c2 == "-":
            continue
        aligned += 1
        if c1 == c2:
            identical += 1
    return 100.0 * identical / aligned if aligned else 0.0

# ── Load data ─────────────────────────────────────────────────────────────────
aligned   = parse_fasta(ALN_FASTA)
ranked    = list(csv.DictReader(open(RANKED_CSV)))
rank_map  = {r["seq_id"]: int(r["rank"])    for r in ranked}
score_map = {r["seq_id"]: float(r["score"]) for r in ranked}

groups = {
    "T100_d0": [f"6E6I_T100_d0_s{i}" for i in range(8)],
    "T100_d1": [f"6E6I_T100_d1_s{i}" for i in range(8)],
    "cp_d0":   [f"6E6I_cp_d0_s{i}"   for i in range(8)],
    "cp_d1":   [f"6E6I_cp_d1_s{i}"   for i in range(8)],
}
order = [sid for g in groups.values() for sid in g]

GROUP_COLORS = {"T100_d0": "#c0392b", "T100_d1": "#8e44ad",
                "cp_d0":   "#1a6b2e", "cp_d1":   "#1a4f8e"}
sid_to_group = {sid: g for g, sids in groups.items() for sid in sids}

def tick_label(sid, include_score=False):
    short = sid.replace("6E6I_", "")
    if include_score:
        return f"{short}\n(#{rank_map[sid]}, {score_map[sid]:.2f})"
    return f"{short}\n(#{rank_map[sid]})"

# ── Compute full 32×32 identity matrix ───────────────────────────────────────
n = len(order)
mat = np.zeros((n, n))
for i, s1 in enumerate(order):
    for j, s2 in enumerate(order):
        mat[i, j] = msa_identity(aligned[s1], aligned[s2])

# Print statistics
off_diag = mat[~np.eye(n, dtype=bool)]
print(f"Alignment length: {len(next(iter(aligned.values())))} columns")
print(f"Off-diagonal identity: {off_diag.min():.1f}% – {off_diag.max():.1f}%")
print("Within-backbone mean:")
for g, sids in groups.items():
    idx = [order.index(s) for s in sids]
    sub = mat[np.ix_(idx, idx)]
    print(f"  {g}: {sub[~np.eye(8, dtype=bool)].mean():.1f}%")

print("Cross-backbone mean (same family):")
for fam, (d0, d1) in [("T100", ("T100_d0", "T100_d1")),
                       ("cp",   ("cp_d0",   "cp_d1"))]:
    idx0 = [order.index(s) for s in groups[d0]]
    idx1 = [order.index(s) for s in groups[d1]]
    cross = mat[np.ix_(idx0, idx1)]
    print(f"  {fam} d0×d1: {cross.mean():.1f}%")


# ═══════════════════════════════════════════════════════════════════════════════
# Plot 1: Full 32×32
# ═══════════════════════════════════════════════════════════════════════════════
def plot_heatmap_32x32():
    fig, ax = plt.subplots(figsize=(14, 12))
    im = ax.imshow(mat, cmap="Blues", vmin=0, vmax=100, aspect="auto")
    cb = plt.colorbar(im, ax=ax, shrink=0.75, pad=0.02)
    cb.set_label("Sequence identity (%)", fontsize=10)

    tick_labels = [tick_label(sid) for sid in order]
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels(tick_labels, rotation=90, fontsize=6, ha="center")
    ax.set_yticklabels(tick_labels, fontsize=6)
    for tl in ax.get_xticklabels():
        tl.set_color(GROUP_COLORS[sid_to_group[order[tick_labels.index(tl.get_text())]]])
    for tl in ax.get_yticklabels():
        tl.set_color(GROUP_COLORS[sid_to_group[order[tick_labels.index(tl.get_text())]]])

    for i in range(n):
        for j in range(n):
            v = mat[i, j]
            ax.text(j, i, f"{v:.0f}", ha="center", va="center",
                    fontsize=4, color="white" if v > 60 else "#333333")

    for b in [8, 16, 24]:
        ax.axhline(b - 0.5, color="white", linewidth=2.0)
        ax.axvline(b - 0.5, color="white", linewidth=2.0)

    boundaries = [0, 8, 16, 24, 32]
    for k, (gname, start) in enumerate(zip(groups.keys(), boundaries[:-1])):
        mid = (start + boundaries[k+1]) / 2 - 0.5
        c   = list(GROUP_COLORS.values())[k]
        ax.annotate(gname, xy=(mid, -0.5), xytext=(mid, -3.5),
                    xycoords="data", textcoords="data",
                    ha="center", va="center", fontsize=8, fontweight="bold", color=c,
                    arrowprops=dict(arrowstyle="-", color=c, lw=0.8))
        ax.annotate(gname, xy=(-0.5, mid), xytext=(-3.5, mid),
                    xycoords="data", textcoords="data",
                    ha="center", va="center", fontsize=8, fontweight="bold", color=c,
                    rotation=90, arrowprops=dict(arrowstyle="-", color=c, lw=0.8))

    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(n - 0.5, -0.5)

    legend_handles = [Patch(color=c, label=g) for g, c in GROUP_COLORS.items()]
    ax.legend(handles=legend_handles, loc="lower right", fontsize=8,
              title="Backbone", title_fontsize=9, framealpha=0.9,
              bbox_to_anchor=(1.18, 0))

    ax.set_title("Pairwise sequence identity — all 32 6E6I designs\n"
                 "MAFFT L-INS-i alignment, BLOSUM62 | "
                 "identity = identical / aligned non-gap columns",
                 fontsize=10, pad=30)
    plt.tight_layout()
    plt.savefig(OUT_32x32, dpi=150, bbox_inches="tight")
    print("Saved:", OUT_32x32)


# ═══════════════════════════════════════════════════════════════════════════════
# Plot 2: Family zoom-in (two 16×16 panels)
# ═══════════════════════════════════════════════════════════════════════════════
def rank_sorted(sids):
    return sorted(sids, key=lambda s: rank_map[s])

def plot_family_zoom():
    families = {
        "T100": {"d0": rank_sorted(groups["T100_d0"]),
                 "d1": rank_sorted(groups["T100_d1"]),
                 "colors": ("#c0392b", "#8e44ad")},
        "cp":   {"d0": rank_sorted(groups["cp_d0"]),
                 "d1": rank_sorted(groups["cp_d1"]),
                 "colors": ("#1a6b2e", "#1a4f8e")},
    }

    fig, axes = plt.subplots(1, 2, figsize=(18, 8))

    for ax, (fname, fdata) in zip(axes, families.items()):
        d0_sids, d1_sids = fdata["d0"], fdata["d1"]
        c_d0, c_d1 = fdata["colors"]
        forder = d0_sids + d1_sids
        fn = len(forder)

        fmat = np.zeros((fn, fn))
        for i, s1 in enumerate(forder):
            for j, s2 in enumerate(forder):
                fmat[i, j] = msa_identity(aligned[s1], aligned[s2])

        wb_d0 = fmat[:8, :8]; wb_d1 = fmat[8:, 8:]; cb_bl = fmat[:8, 8:]
        mask8 = np.eye(8, dtype=bool)
        print(f"{fname}  within-d0: {wb_d0[~mask8].mean():.1f}%  "
              f"within-d1: {wb_d1[~mask8].mean():.1f}%  "
              f"cross-backbone: {cb_bl.mean():.1f}%")

        im = ax.imshow(fmat, cmap="Blues", vmin=0, vmax=100, aspect="auto")
        plt.colorbar(im, ax=ax, shrink=0.75, pad=0.03,
                     label="Sequence identity (%)")

        flabels = [tick_label(s, include_score=True) for s in forder]
        ax.set_xticks(range(fn)); ax.set_yticks(range(fn))
        ax.set_xticklabels(flabels, rotation=90, fontsize=6.5, ha="center")
        ax.set_yticklabels(flabels, fontsize=6.5)
        for k, tl in enumerate(ax.get_xticklabels()):
            tl.set_color(c_d0 if k < 8 else c_d1)
        for k, tl in enumerate(ax.get_yticklabels()):
            tl.set_color(c_d0 if k < 8 else c_d1)

        for i in range(fn):
            for j in range(fn):
                v = fmat[i, j]
                ax.text(j, i, f"{v:.0f}", ha="center", va="center",
                        fontsize=5.5, color="white" if v > 60 else "#333333")

        ax.axhline(7.5, color="white", linewidth=2.5)
        ax.axvline(7.5, color="white", linewidth=2.5)

        for pos in [0, 8]:
            ax.add_patch(Rectangle((pos - 0.5, pos - 0.5), 8, 8,
                                   fill=False, edgecolor="#555555",
                                   linewidth=1.5, linestyle="--", zorder=4))

        for pos, lbl, color in [(3.5, f"{fname}_d0", c_d0),
                                 (11.5, f"{fname}_d1", c_d1)]:
            ax.text(pos, -2.0, lbl, ha="center", va="center",
                    fontsize=9, fontweight="bold", color=color,
                    transform=ax.transData)
            ax.text(-2.0, pos, lbl, ha="center", va="center",
                    fontsize=9, fontweight="bold", color=color,
                    rotation=90, transform=ax.transData)

        ax.set_xlim(-0.5, fn - 0.5)
        ax.set_ylim(fn - 0.5, -0.5)
        ax.set_title(f"{fname} family — within and cross-backbone identity\n"
                     "(dashed box = within-backbone; off-diagonal = cross-backbone)",
                     fontsize=10, pad=25)

    fig.suptitle("Sequence identity zoom-in by family (MAFFT L-INS-i, BLOSUM62)\n"
                 "Sequences ordered by composite score rank within each backbone",
                 fontsize=12, y=1.03)
    plt.tight_layout()
    plt.savefig(OUT_FAMILY, dpi=150, bbox_inches="tight")
    print("Saved:", OUT_FAMILY)


plot_heatmap_32x32()
plot_family_zoom()
