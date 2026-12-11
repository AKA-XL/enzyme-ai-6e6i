#!/usr/bin/env python3
"""
Composite scoring and ranking plot for 32 RFD3 designs.
Adapted from /global/home/hpc4763/RFdiffusion2/pipeline_outputs/plot_ranking.py.

Collects results from all pipeline steps and assembles results_summary.csv,
then applies the same 5-metric equal-weight min-max composite score used for RFD2.

Inputs:
  pipeline_outputs/lmpnn_scores.json       — conf_overall, conf_ligand (from LigandMPNN)
  chai1_predictions/plddt_summary.json     — pLDDT_all, pLDDT_cat (from Chai-1)
  pipeline_outputs/rmsd_results.json       — RMSD_Ca, RMSD_lig (from step5)
  pipeline_outputs/vina_docking/vina_summary.json  — Vina_dG (from step6)

Outputs:
  pipeline_outputs/results_summary.csv
  pipeline_outputs/results_ranked.csv
  pipeline_outputs/design_ranking_stacked.png

Usage:
    conda run -p ~/miniconda3/envs/chai1_env python3 step8_composite_score.py
"""
import csv
import json
import sys
import numpy as np
from pathlib import Path

RFD3_DIR = Path(__file__).resolve().parent
OUT_DIR  = RFD3_DIR / "pipeline_outputs"

LMPNN_SCORES = OUT_DIR / "lmpnn_scores.json"
PLDDT_JSON   = RFD3_DIR / "chai1_predictions" / "plddt_summary.json"
RMSD_JSON    = OUT_DIR / "rmsd_results.json"
VINA_JSON    = OUT_DIR / "vina_docking" / "vina_summary.json"
AD4ZN_JSON   = OUT_DIR / "vina_docking_ad4zn" / "ad4zn_summary.json"

RESULTS_CSV  = OUT_DIR / "results_summary.csv"
RANKED_CSV   = OUT_DIR / "results_ranked.csv"
OUT_PNG      = OUT_DIR / "design_ranking_stacked.png"


def load_json(path: Path) -> dict | list:
    if not path.exists():
        print(f"[WARN] missing: {path}")
        return {}
    return json.loads(path.read_text())


def get_run_key(seq_id: str) -> str:
    if "_T100_" in seq_id: return "rfd3_t100"
    if "_cp_"   in seq_id: return "rfd3_crossprotomer"
    return "rfd3_unknown"


def main():
    lmpnn  = load_json(LMPNN_SCORES)      # {seq_id: {conf_overall, conf_ligand}}
    plddt_list = load_json(PLDDT_JSON)    # [{seq_id, plddt_overall, plddt_catalytic}, ...]
    rmsd_list  = load_json(RMSD_JSON)     # [{seq_id, ca_rmsd, lig_rmsd}, ...]
    vina   = load_json(VINA_JSON)         # {seq_id: {vina_dg}}
    ad4zn  = load_json(AD4ZN_JSON)        # {seq_id: {vina_ad4zn}}

    # Index by seq_id
    plddt  = {r["seq_id"]: r for r in (plddt_list if isinstance(plddt_list, list) else [])}
    rmsd   = {r["seq_id"]: r for r in (rmsd_list  if isinstance(rmsd_list,  list) else [])}

    # Collect all seq_ids
    all_ids = sorted(set(list(lmpnn) + list(plddt) + list(rmsd) + list(vina)))

    rows = []
    for seq_id in all_ids:
        lm = lmpnn.get(seq_id, {})
        pl = plddt.get(seq_id, {})
        rm = rmsd.get(seq_id, {})
        vi = vina.get(seq_id, {}) if isinstance(vina, dict) else {}
        az = ad4zn.get(seq_id, {}) if isinstance(ad4zn, dict) else {}

        rows.append({
            "seq_id":      seq_id,
            "run":         get_run_key(seq_id),
            "conf_overall": lm.get("conf_overall"),
            "conf_ligand":  lm.get("conf_ligand"),
            "pLDDT_all":    pl.get("plddt_overall"),
            "pLDDT_cat":    pl.get("plddt_catalytic"),
            "RMSD_Ca":      rm.get("ca_rmsd"),
            "RMSD_lig":     rm.get("lig_rmsd"),
            "Vina_dG":      vi.get("vina_dg") if isinstance(vi, dict) else None,
            "AD4Zn_dG":     az.get("vina_ad4zn") if isinstance(az, dict) else None,
        })

    if not rows:
        print("No data to score. Ensure all pipeline steps completed.")
        sys.exit(1)

    # Write results_summary.csv
    fields = ["seq_id", "run", "conf_overall", "conf_ligand",
              "pLDDT_all", "pLDDT_cat", "RMSD_Ca", "RMSD_lig", "Vina_dG", "AD4Zn_dG"]
    with open(RESULTS_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    print(f"Results summary → {RESULTS_CSV} ({len(rows)} rows)")

    # Composite scoring — 5 metrics, equal weight (same as RFD2)
    score_keys = ["conf_ligand", "pLDDT_cat", "RMSD_Ca", "RMSD_lig", "Vina_dG"]
    direction  = [1,              1,            -1,         -1,          -1]
    labels_m   = ["conf_ligand", "pLDDT_cat",  "RMSD_Cα", "RMSD_lig", "Vina ΔG"]
    COLORS     = ["#a39193", "#f6e0b5", "#ef9a9a", "#aa6f73", "#641340"]

    # Filter to rows with all 5 metrics present
    scored_rows = [r for r in rows if all(r.get(k) is not None for k in score_keys)]
    if not scored_rows:
        print("WARNING: no rows have all 5 metrics. Cannot generate ranking plot.")
        print("Run all pipeline steps (Chai-1, RMSD, Vina) before scoring.")
        return

    data = {k: np.array([float(r[k]) for r in scored_rows]) for k in score_keys}
    n = len(score_keys)
    contributions = {}
    for k, d, lbl in zip(score_keys, direction, labels_m):
        v = data[k]
        lo, hi = v.min(), v.max()
        if hi == lo:
            scaled = np.zeros_like(v)
        else:
            scaled = (v - lo) / (hi - lo) if d == 1 else (hi - v) / (hi - lo)
        contributions[lbl] = scaled / n

    total_scores = sum(contributions.values())
    order_idx = np.argsort(total_scores)[::-1]

    # Write ranked CSV
    with open(RANKED_CSV, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["rank", "seq_id", "run", "score"])
        for rank, i in enumerate(order_idx, 1):
            writer.writerow([rank, scored_rows[i]["seq_id"], scored_rows[i]["run"],
                             round(float(total_scores[i]), 4)])
    print(f"Ranked CSV → {RANKED_CSV}")

    # Load ranked results (needed for both plot and top-10 table)
    ranked = list(csv.DictReader(open(RANKED_CSV)))

    # Stacked bar chart
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        order  = [r["seq_id"] for r in ranked]
        idx    = [next(i for i, r in enumerate(scored_rows) if r["seq_id"] == sid)
                  for sid in order]
        xlabels = [sid.replace("rfd3_", "") for sid in order]

        fig, ax = plt.subplots(figsize=(max(12, len(idx) * 0.55), 6))
        bottoms = np.zeros(len(idx))
        for lbl, color in zip(labels_m, COLORS):
            vals = contributions[lbl][idx]
            ax.bar(range(len(idx)), vals, bottom=bottoms,
                   color=color, label=lbl, edgecolor="white", linewidth=0.3)
            bottoms += vals

        for i, (score, r) in enumerate(zip(total_scores[idx], ranked)):
            ax.text(i, float(score) + 0.01, f"#{r['rank']} – {float(score):.2f}",
                    ha="center", va="bottom", fontsize=5.5, color="#222222")

        for i, r in enumerate(ranked):
            if r["run"] == "rfd3_crossprotomer":
                ax.axvspan(i - 0.5, i + 0.5, color="#888888", alpha=0.18, zorder=0)

        ax.set_xticks(range(len(xlabels)))
        ax.set_xticklabels(xlabels, rotation=45, ha="right", fontsize=7.5)
        ax.set_ylabel("Composite score (equal-weight, 0–1)", fontsize=10)
        ax.set_title(
            "RFD3 Design ranking — per-criterion contribution\n"
            "(shaded = crossprotomer; each criterion contributes up to 1/5)",
            fontsize=11,
        )
        ax.set_xlim(-0.6, len(xlabels) - 0.4)
        ax.set_ylim(0, 1.05)
        ax.legend(loc="upper right", fontsize=8.5, framealpha=0.9,
                  title="Criterion", title_fontsize=9)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        plt.tight_layout()
        plt.savefig(OUT_PNG, dpi=150)
        print(f"Ranking plot → {OUT_PNG}")
    except Exception as e:
        print(f"[WARNING] Could not generate plot: {e}")

    # Print top 10 table
    print(f"\n{'Rank':<5} {'seq_id':<28} {'run':<20} {'score':>6}")
    print("─" * 65)
    for r in ranked[:10]:
        print(f"{r['rank']:<5} {r['seq_id']:<28} {r['run']:<20} {float(r['score']):>6.4f}")


if __name__ == "__main__":
    main()
