#!/usr/bin/env python3
"""
Step 10 (Gemini variant): AI enzyme-specialist agent using Google Gemini.

Reads rfd3_full_summary.csv, calls the Gemini API, and saves a wet-lab
candidate recommendation report.

Requirements:
    pip install --user google-generativeai
    export GEMINI_API_KEY=...   (from aistudio.google.com — free tier)

Usage (login node is fine — no GPU needed):
    module load python/3.10
    export GEMINI_API_KEY=...
    python3 step10_ai_specialist_gemini.py
"""
import csv
import os
import sys
from pathlib import Path
from datetime import datetime

try:
    from google import genai
    from google.genai import types
except ImportError:
    sys.exit(
        "google-genai package not found.\n"
        "Run: pip install --user google-genai"
    )

# ── Config ────────────────────────────────────────────────────────────────────
RFD3_DIR    = Path(__file__).resolve().parent
OUT_DIR     = RFD3_DIR / "pipeline_outputs"
SUMMARY_CSV = OUT_DIR / "rfd3_full_summary.csv"
REPORT_OUT  = OUT_DIR / "ai_specialist_report_gemini.md"

MODEL      = "gemini-2.0-flash"
MAX_TOKENS = 2048

# ── Prompt ────────────────────────────────────────────────────────────────────

SYSTEM = (
    "You are a computational enzyme engineering specialist with deep expertise in "
    "zinc metalloenzyme design, protein structure prediction, and ligand docking. "
    "You review computationally designed enzyme variants for wet-lab validation, "
    "recommending candidates with rigorous metric-grounded justification and "
    "flagging trade-offs or risks clearly."
)

BACKGROUND = """\
## Background

Target enzyme: **6E6I** — a zinc-dependent enzyme. The design goal is new variants \
that correctly position a zinc-binding active site and bind the substrate HVS \
with high confidence and favorable docking energetics.

Two backbone strategies were explored with RFDiffusion3, followed by LigandMPNN \
(8 sequences per backbone) and Chai-1 structure prediction:

- **T100 active-site** (`rfd3_T100_*`): scaffolds built around the T100 active-site motif
- **Crossprotomer** (`rfd3_cp_*`): scaffolds using crossprotomer contacts

### Metric guide

| Column | Description | Direction |
|--------|-------------|-----------|
| conf_L | LigandMPNN ligand-residue confidence | ↑ higher = better |
| conf_all | LigandMPNN overall sequence confidence | ↑ |
| seq_rec | LigandMPNN sequence recovery | ↑ |
| pLDDT_all | Chai-1 mean pLDDT, all residues | ↑ |
| pLDDT_cat | Chai-1 pLDDT at 9 catalytic Cα residues | ↑ (most diagnostic) |
| RMSD_Cα | Kabsch Cα RMSD vs 6E6I catalytic shell (Å) | ↓ lower = better |
| RMSD_lig | Ligand RMSD vs 6E6I reference pose (Å) | ↓ |
| Vina_dG | AutoDock Vina binding ΔG (kcal/mol) | ↓ more negative = better |
| AD4Zn_dG | AD4Zn docking ΔG — Zn-aware force field (kcal/mol) | ↓ |
| Score | Equal-weight composite of 5 metrics (0–1): conf_L, pLDDT_cat, RMSD_Cα, RMSD_lig, Vina_dG | ↑ |
| TM | DeepTMHMM transmembrane helix count (all = 0, good) | 0 |
| Sol | Protein-Sol scaled solubility (>0.45 = soluble) | ↑ |
| pI | Isoelectric point | context-dependent |
| SAP_mn | Mean spatial aggregation propensity | ↓ |
| SAP_sf | Surface-mean SAP | ↓ |
| SAP_mx | Max-window SAP | ↓ |

All 32 designs have TM = 0 (no transmembrane helices). Solubility threshold = 0.45.

### Full results (32 designs, sorted by composite Score)

"""

TASK = """

## Task

Acting as an enzyme engineering specialist advising a wet-lab team:

1. **Recommend 4–6 candidates** for experimental validation. For each, cite the \
specific metric values that support the choice.
2. **Identify your top-2 primary candidates** — the ones to prioritize if only \
two expression constructs can be attempted.
3. **Note trade-offs or red flags** for every recommended candidate.
4. **Suggest 1–2 orthogonal backup candidates** that cover a different design strategy \
or backbone, in case the primaries fail expression or activity assays.
5. **Flag 2–3 designs to deprioritize** — not the bottom of the list, but ones that \
look deceptively strong on the composite score yet carry a specific hidden weakness.

Format the response as a structured markdown report with clear section headers.
"""


def csv_to_markdown(path: Path) -> str:
    rows = list(csv.DictReader(open(path)))
    cols = list(rows[0].keys())
    lines = [" | ".join(cols), " | ".join(["---"] * len(cols))]
    for r in rows:
        lines.append(" | ".join(r[c] for c in cols))
    return "\n".join(lines)


def main():
    api_key = os.environ.get("GEMINI_API_KEY")
    if not api_key:
        sys.exit(
            "GEMINI_API_KEY not set.\n"
            "Get a free key at aistudio.google.com, then:\n"
            "  export GEMINI_API_KEY=..."
        )

    if not SUMMARY_CSV.exists():
        sys.exit(f"Summary CSV not found: {SUMMARY_CSV}\nRun build_summary_table.py first.")

    table_md    = csv_to_markdown(SUMMARY_CSV)
    user_prompt = BACKGROUND + table_md + TASK

    print(f"Calling {MODEL} ...")
    client  = genai.Client(api_key=api_key)
    response = client.models.generate_content(
        model=MODEL,
        contents=user_prompt,
        config=types.GenerateContentConfig(
            system_instruction=SYSTEM,
            max_output_tokens=MAX_TOKENS,
        ),
    )
    report = response.text

    timestamp   = datetime.now().strftime("%Y-%m-%d %H:%M")
    full_report = (
        f"# RFD3 AI Enzyme Specialist Report (Gemini)\n\n"
        f"_Generated: {timestamp} | Model: {MODEL}_\n\n"
        f"{report}\n"
    )
    REPORT_OUT.write_text(full_report)
    print(f"\nReport saved → {REPORT_OUT}\n")
    print("─" * 70)
    print(report)


if __name__ == "__main__":
    main()
