#!/usr/bin/env python3
"""
Step 5: Spearman rank correlation between docking scores and kinetic parameters.

Computes:
  - ρ(Vina_dG,  log10 KM)       — negative expected
  - ρ(AD4Zn_dG, log10 KM)       — negative expected
  - ρ(Vina_dG,  log10 kcat/KM)  — negative expected (higher kcat/KM = more efficient)
  - ρ(AD4Zn_dG, log10 kcat/KM)  — negative expected

Three independent confidence columns gate inclusion:
  pdb_confidence  — is this the right crystal structure?
  km_confidence   — is the KM value well-reproduced?
  kcat_confidence — is the kcat value from direct measurement?

Usage:
    module load StdEnv/2023 python/3.10
    pip install --user scipy matplotlib
    python3 step5_spearman.py [--min-pdb-confidence  LOW|MEDIUM|HIGH]
                              [--min-km-confidence   LOW|MEDIUM|HIGH]
                              [--min-kcat-confidence LOW|MEDIUM|HIGH]
"""
import argparse
import csv
import json
import math
from pathlib import Path

MBL_DIR  = Path(__file__).resolve().parent
KINETICS = MBL_DIR / "mbl_kinetics.csv"
DOCK_DIR = MBL_DIR / "data" / "docking"
RESULTS  = MBL_DIR / "results"
RESULTS.mkdir(exist_ok=True)

CONFIDENCE_RANK = {"LOW": 0, "MEDIUM": 1, "HIGH": 2}


def load_data(min_pdb: str, min_km: str, min_kcat: str) -> list[dict]:
    min_pdb_r  = CONFIDENCE_RANK[min_pdb]
    min_km_r   = CONFIDENCE_RANK[min_km]
    min_kcat_r = CONFIDENCE_RANK[min_kcat]

    kinetics = {r["variant"]: r for r in csv.DictReader(open(KINETICS))}

    summary_path = DOCK_DIR / "docking_summary.json"
    if not summary_path.exists():
        raise FileNotFoundError(f"Run step4 first: {summary_path}")
    docking = json.loads(summary_path.read_text())

    data = []
    for variant, dock in docking.items():
        if variant not in kinetics:
            continue
        row = kinetics[variant]

        pdb_conf  = row.get("pdb_confidence",  "LOW").strip()
        km_conf   = row.get("km_confidence",   "LOW").strip()
        kcat_conf = row.get("kcat_confidence", "LOW").strip()

        # Gate on pdb and km confidence for all rows
        if CONFIDENCE_RANK.get(pdb_conf,  0) < min_pdb_r:
            continue
        if CONFIDENCE_RANK.get(km_conf,   0) < min_km_r:
            continue

        km   = dock.get("km_nitrocefin_uM")
        vina = dock.get("vina_dg")
        ad4  = dock.get("ad4zn_dg")
        if km is None or float(km) <= 0:
            continue

        # kcat/KM only if kcat_confidence also meets threshold
        kcat_str = row.get("kcat_nitrocefin_s", "").strip()
        kcat     = float(kcat_str) if kcat_str else None
        kcat_ok  = kcat is not None and CONFIDENCE_RANK.get(kcat_conf, 0) >= min_kcat_r

        kcat_km       = (kcat / (float(km) * 1e-6)) if kcat_ok else None
        log10_kcat_km = math.log10(kcat_km) if kcat_km else None

        data.append({
            "variant":       variant,
            "class":         row["class"],
            "pdb_conf":      pdb_conf,
            "km_conf":       km_conf,
            "kcat_conf":     kcat_conf,
            "km_uM":         float(km),
            "log10_km":      math.log10(float(km)),
            "kcat_s":        kcat,
            "kcat_km":       kcat_km,
            "log10_kcat_km": log10_kcat_km,
            "vina_dg":       float(vina) if vina is not None else None,
            "ad4zn_dg":      float(ad4)  if ad4  is not None else None,
        })
    return data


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
        print("  matplotlib not available — skipping plot")
        return

    pts = [(d[y_key], d[x_key], d["variant"]) for d in data
           if d[x_key] is not None and d[y_key] is not None]
    if not pts:
        return
    y_vals, score_vals, labels = zip(*pts)

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.scatter(score_vals, y_vals, s=80, zorder=3)
    for score, y, lbl in zip(score_vals, y_vals, labels):
        ax.annotate(lbl, (score, y), fontsize=7, xytext=(4, 3), textcoords="offset points")

    rho, pval = spearman(list(score_vals), list(y_vals))
    ax.set_xlabel(f"{xlabel} (kcal/mol)")
    ax.set_ylabel(ylabel)
    ax.set_title(f"{title}\nSpearman ρ = {rho:.3f}, p = {pval:.3f} (n={len(pts)})")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    print(f"  Plot → {out_path}")


def build_report(data: list[dict], min_pdb: str, min_km: str, min_kcat: str) -> str:
    vina_km_pairs  = [(d["vina_dg"],  d["log10_km"])      for d in data if d["vina_dg"]  is not None]
    ad4_km_pairs   = [(d["ad4zn_dg"], d["log10_km"])      for d in data if d["ad4zn_dg"] is not None]
    vina_eff_pairs = [(d["vina_dg"],  d["log10_kcat_km"]) for d in data
                      if d["vina_dg"] is not None and d["log10_kcat_km"] is not None]
    ad4_eff_pairs  = [(d["ad4zn_dg"], d["log10_kcat_km"]) for d in data
                      if d["ad4zn_dg"] is not None and d["log10_kcat_km"] is not None]

    def interp(rho, p):
        if rho < -0.5 and p < 0.05:
            return "significant negative ✓"
        if rho < -0.5 and p < 0.1:
            return "good agreement (p<0.1)"
        if abs(rho) < 0.3:
            return "weak/no correlation"
        if rho > 0.3:
            return "positive (unexpected)"
        return "moderate (check data)"

    lines = [
        "# MBL Docking Validation — Spearman ρ Report",
        "",
        "## Confidence filters applied",
        f"- pdb_confidence  ≥ **{min_pdb}**",
        f"- km_confidence   ≥ **{min_km}**",
        f"- kcat_confidence ≥ **{min_kcat}** (kcat/KM rows only)",
        f"- Variants passing pdb+km filter: **{len(data)}**",
        f"- Variants also passing kcat filter: **{sum(1 for d in data if d['log10_kcat_km'] is not None)}**",
        "",
        "## Correlation Results",
        "",
        "| Metric | n | Spearman ρ | p-value | Interpretation |",
        "|--------|---|------------|---------|----------------|",
    ]

    for pairs, metric in [
        (vina_km_pairs,  "Vina_dG  vs log₁₀(KM)"),
        (ad4_km_pairs,   "AD4Zn_dG vs log₁₀(KM)"),
        (vina_eff_pairs,  "Vina_dG  vs log₁₀(kcat/KM)"),
        (ad4_eff_pairs,   "AD4Zn_dG vs log₁₀(kcat/KM)"),
    ]:
        if len(pairs) >= 4:
            xs, ys = zip(*pairs)
            rho, p = spearman(list(xs), list(ys))
            lines.append(f"| {metric} | {len(pairs)} | {rho:+.3f} | {p:.3f} | {interp(rho, p)} |")
        else:
            lines.append(f"| {metric} | {len(pairs)} | — | — | too few points |")

    lines += [
        "",
        "## Per-Variant Results",
        "",
        "| Variant | Class | KM (µM) | kcat (s⁻¹) | kcat/KM (M⁻¹s⁻¹) | Vina_dG | AD4Zn_dG"
        " | pdb_conf | km_conf | kcat_conf |",
        "|---------|-------|---------|-----------|-----------------|---------|----------"
        "|----------|---------|-----------|",
    ]
    for d in sorted(data, key=lambda x: x["log10_km"]):
        vina = f"{d['vina_dg']:.2f}"  if d["vina_dg"]  is not None else "—"
        ad4  = f"{d['ad4zn_dg']:.2f}" if d["ad4zn_dg"] is not None else "—"
        kcat = f"{d['kcat_s']:.1f}"   if d["kcat_s"]   is not None else "—"
        eff  = f"{d['kcat_km']:.2e}"  if d["kcat_km"]  is not None else "—"
        lines.append(
            f"| {d['variant']} | {d['class']} | {d['km_uM']:.1f} | {kcat} | {eff} | "
            f"{vina} | {ad4} | {d['pdb_conf']} | {d['km_conf']} | {d['kcat_conf']} |"
        )

    lines += [
        "",
        "## Notes",
        "",
        "- **Expected sign**: negative ρ for both metrics.",
        "- **KM limitation**: KM conflates binding affinity with turnover rate.",
        "  kcat/KM is closer to a pure binding/TS-stabilisation measure.",
        "- **Cross-protein caveat**: absolute docking scores reflect pocket geometry",
        "  in addition to affinity; comparing scores across different receptors is noisy.",
        "- Verify MEDIUM/LOW kcat values against SKiD (doi:10.1038/s41597-025-05829-5).",
    ]
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--min-pdb-confidence",  choices=["LOW", "MEDIUM", "HIGH"], default="LOW")
    parser.add_argument("--min-km-confidence",   choices=["LOW", "MEDIUM", "HIGH"], default="LOW")
    parser.add_argument("--min-kcat-confidence", choices=["LOW", "MEDIUM", "HIGH"], default="LOW")
    args = parser.parse_args()

    data = load_data(args.min_pdb_confidence, args.min_km_confidence, args.min_kcat_confidence)
    if not data:
        print("No variants pass the confidence filters.")
        return

    n_kcat = sum(1 for d in data if d["log10_kcat_km"] is not None)
    print(f"Variants passing pdb+km filter: {len(data)}")
    print(f"  Also passing kcat filter:      {n_kcat}")

    scatter_plot(data, "vina_dg",  "log10_km",      "Vina_dG",  "log₁₀(KM, µM)",
                 "Vina vs log KM", RESULTS / "vina_spearman.png")
    scatter_plot(data, "ad4zn_dg", "log10_km",      "AD4Zn_dG", "log₁₀(KM, µM)",
                 "AD4Zn vs log KM", RESULTS / "ad4zn_spearman.png")
    scatter_plot(data, "vina_dg",  "log10_kcat_km", "Vina_dG",  "log₁₀(kcat/KM, M⁻¹s⁻¹)",
                 "Vina vs log(kcat/KM)", RESULTS / "vina_kcat_km_spearman.png")
    scatter_plot(data, "ad4zn_dg", "log10_kcat_km", "AD4Zn_dG", "log₁₀(kcat/KM, M⁻¹s⁻¹)",
                 "AD4Zn vs log(kcat/KM)", RESULTS / "ad4zn_kcat_km_spearman.png")

    report = build_report(data, args.min_pdb_confidence, args.min_km_confidence, args.min_kcat_confidence)
    report_path = RESULTS / "spearman_report.md"
    report_path.write_text(report)
    print(f"\nReport → {report_path}")
    print("\n" + "=" * 60)
    print(report)

    csv_out = RESULTS / "spearman_data.csv"
    with open(csv_out, "w") as f:
        f.write("variant,class,km_uM,log10_km,kcat_s,kcat_km,log10_kcat_km,"
                "vina_dg,ad4zn_dg,pdb_conf,km_conf,kcat_conf\n")
        for d in sorted(data, key=lambda x: x["log10_km"]):
            f.write(
                f"{d['variant']},{d['class']},{d['km_uM']},{d['log10_km']:.4f},"
                f"{d['kcat_s'] or ''},{d['kcat_km'] or ''},{d['log10_kcat_km'] or ''},"
                f"{d['vina_dg'] or ''},{d['ad4zn_dg'] or ''},{d['pdb_conf']},{d['km_conf']},{d['kcat_conf']}\n"
            )
    print(f"Data CSV → {csv_out}")


if __name__ == "__main__":
    main()
