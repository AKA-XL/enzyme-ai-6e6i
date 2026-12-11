#!/usr/bin/env python3
"""
Step 7: Spearman correlation between Chai-1 pLDDT and kinetic parameters.

Computes:
  - ρ(pLDDT_cat,     log10 kcat/KM)  — positive expected (ordered site = efficient enzyme)
  - ρ(pLDDT_overall, log10 kcat/KM)  — positive expected
  - ρ(pLDDT_cat,     log10 KM)       — negative expected

Only uses the 6 MEDIUM+ confidence variants (pdb, km, kcat all >= MEDIUM).

Usage:
    python3 step7_plddt_correlation.py
"""
import csv
import json
import math
from pathlib import Path

MBL_DIR  = Path(__file__).resolve().parent
KINETICS = MBL_DIR / "mbl_kinetics.csv"
PLDDT_JSON = MBL_DIR / "data" / "plddt" / "plddt_summary.json"
RESULTS  = MBL_DIR / "results"
RESULTS.mkdir(exist_ok=True)

CONFIDENCE_RANK = {"LOW": 0, "MEDIUM": 1, "HIGH": 2}

# The 6 variants that pass all three MEDIUM+ confidence filters
VALID_VARIANTS = {"NDM-1", "CcrA", "L1", "VIM-2", "IMP-1", "BcII"}


def load_data() -> list[dict]:
    kinetics = {r["variant"]: r for r in csv.DictReader(open(KINETICS))}
    plddt    = {r["variant"]: r for r in json.loads(PLDDT_JSON.read_text())}

    data = []
    for variant in VALID_VARIANTS:
        if variant not in kinetics or variant not in plddt:
            print(f"  WARNING: {variant} missing from kinetics or pLDDT summary — skipping")
            continue
        row = kinetics[variant]
        km   = float(row["km_nitrocefin_uM"])
        kcat = float(row["kcat_nitrocefin_s"])
        kcat_km = kcat / (km * 1e-6)

        data.append({
            "variant":        variant,
            "km_uM":          km,
            "log10_km":       math.log10(km),
            "kcat_km":        kcat_km,
            "log10_kcat_km":  math.log10(kcat_km),
            "plddt_overall":  float(plddt[variant]["plddt_overall"]),
            "plddt_cat":      float(plddt[variant]["plddt_cat"]),
            "seq_len":        int(plddt[variant]["seq_len"]),
        })
    return sorted(data, key=lambda x: x["log10_kcat_km"], reverse=True)


def spearman(xs: list[float], ys: list[float]) -> tuple[float, float]:
    from scipy.stats import spearmanr
    rho, pval = spearmanr(xs, ys)
    return float(rho), float(pval)


def scatter_plot(data: list[dict], x_key: str, y_key: str,
                 xlabel: str, ylabel: str, title: str, out_path: Path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return

    xs = [d[x_key] for d in data]
    ys = [d[y_key] for d in data]
    labels = [d["variant"] for d in data]

    rho, pval = spearman(xs, ys)
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.scatter(xs, ys, s=80, zorder=3)
    for x, y, lbl in zip(xs, ys, labels):
        ax.annotate(lbl, (x, y), fontsize=7, xytext=(4, 3), textcoords="offset points")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(f"{title}\nSpearman ρ = {rho:.3f}, p = {pval:.3f} (n={len(xs)})")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    print(f"  Plot → {out_path}")


def build_report(data: list[dict]) -> str:
    def row(pairs, metric):
        if len(pairs) < 4:
            return f"| {metric} | {len(pairs)} | — | — | too few points |"
        xs, ys = zip(*pairs)
        rho, p = spearman(list(xs), list(ys))
        interp = (
            "significant positive ✓" if rho > 0.5 and p < 0.05
            else "good agreement (p<0.1)" if rho > 0.5 and p < 0.1
            else "weak/no correlation" if abs(rho) < 0.3
            else "negative (unexpected)" if rho < -0.3
            else "moderate"
        )
        return f"| {metric} | {len(pairs)} | {rho:+.3f} | {p:.3f} | {interp} |"

    lines = [
        "# MBL pLDDT Validation — Spearman ρ Report",
        "",
        "Chai-1 holo predictions (protein + nitrocefin SMILES, apo of crystal structure).",
        "Variants: 6 with pdb_confidence, km_confidence, kcat_confidence all ≥ MEDIUM.",
        "",
        "## Correlation Results",
        "",
        "| Metric | n | Spearman ρ | p-value | Interpretation |",
        "|--------|---|------------|---------|----------------|",
        row([(d["plddt_cat"],     d["log10_kcat_km"]) for d in data], "pLDDT_cat     vs log₁₀(kcat/KM)"),
        row([(d["plddt_overall"], d["log10_kcat_km"]) for d in data], "pLDDT_overall vs log₁₀(kcat/KM)"),
        row([(d["plddt_cat"],     d["log10_km"])      for d in data], "pLDDT_cat     vs log₁₀(KM)"),
        "",
        "## Per-Variant Results",
        "",
        "| Variant | Seq len | pLDDT_overall | pLDDT_cat | kcat/KM (M⁻¹s⁻¹) | log₁₀(kcat/KM) |",
        "|---------|---------|--------------|-----------|-----------------|----------------|",
    ]
    for d in data:
        lines.append(
            f"| {d['variant']} | {d['seq_len']} | {d['plddt_overall']:.1f} | "
            f"{d['plddt_cat']:.1f} | {d['kcat_km']:.2e} | {d['log10_kcat_km']:.3f} |"
        )

    lines += [
        "",
        "## Notes",
        "",
        "- pLDDT_cat = mean pLDDT at Cα of zinc-coordinating residues",
        "  (identified from crystal structures; positions hardcoded in step6).",
        "- **Expected direction**: positive ρ — a more ordered/confident active site",
        "  (high pLDDT_cat) should correlate with higher catalytic efficiency (high kcat/KM).",
        "- Chai-1 settings: use_esm_embeddings=True, num_trunk_recycles=3,",
        "  num_diffn_timesteps=50, seed=42 — identical to RFD3 step4 for comparability.",
    ]
    return "\n".join(lines) + "\n"


def main():
    if not PLDDT_JSON.exists():
        print(f"pLDDT summary not found: {PLDDT_JSON}")
        print("Run step6_run_chai1_plddt.py first.")
        return

    data = load_data()
    if not data:
        print("No data loaded — check that step6 completed.")
        return

    print(f"Loaded {len(data)} variants\n")

    scatter_plot(data, "plddt_cat",     "log10_kcat_km",
                 "pLDDT_cat", "log₁₀(kcat/KM, M⁻¹s⁻¹)",
                 "pLDDT_cat vs log(kcat/KM)", RESULTS / "plddt_cat_kcat_km.png")
    scatter_plot(data, "plddt_overall", "log10_kcat_km",
                 "pLDDT_overall", "log₁₀(kcat/KM, M⁻¹s⁻¹)",
                 "pLDDT_overall vs log(kcat/KM)", RESULTS / "plddt_overall_kcat_km.png")
    scatter_plot(data, "plddt_cat",     "log10_km",
                 "pLDDT_cat", "log₁₀(KM, µM)",
                 "pLDDT_cat vs log(KM)", RESULTS / "plddt_cat_km.png")

    report = build_report(data)
    report_path = RESULTS / "plddt_report.md"
    report_path.write_text(report)
    print(f"\nReport → {report_path}")
    print("\n" + "=" * 60)
    print(report)

    csv_out = RESULTS / "plddt_data.csv"
    with open(csv_out, "w") as f:
        f.write("variant,seq_len,plddt_overall,plddt_cat,km_uM,kcat_km,log10_kcat_km\n")
        for d in data:
            f.write(f"{d['variant']},{d['seq_len']},{d['plddt_overall']},{d['plddt_cat']},"
                    f"{d['km_uM']},{d['kcat_km']:.4e},{d['log10_kcat_km']:.4f}\n")
    print(f"Data CSV → {csv_out}")


if __name__ == "__main__":
    main()
