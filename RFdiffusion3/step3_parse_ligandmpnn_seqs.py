#!/usr/bin/env python3
"""
Parse LigandMPNN .fa output files and create clean design FASTA files.

LigandMPNN writes one .fa per backbone in ligandmpnn/seqs/:
  rfd3_T100_m0.fa — first line is template (native ALA-heavy); lines 2-9 are designs
  rfd3_T100_m1.fa
  rfd3_cp_m0.fa
  rfd3_cp_m1.fa

Output:
  ligandmpnn/seqs/rfd3_T100_m0_designs.fasta  — 8 sequences with headers rfd3_T100_m0_s0 .. _s7
  ligandmpnn/seqs/rfd3_T100_m1_designs.fasta
  ligandmpnn/seqs/rfd3_cp_m0_designs.fasta
  ligandmpnn/seqs/rfd3_cp_m1_designs.fasta
  rfd3_all_designs.fasta  — combined 32 sequences for Chai-1 batch

Run on login node after LigandMPNN job completes:
    python3 step3_parse_ligandmpnn_seqs.py
"""
import json
import re
from pathlib import Path

RFD3_DIR = Path(__file__).resolve().parent
SEQS_DIR = RFD3_DIR / "ligandmpnn" / "seqs"

BACKBONE_NAMES = [
    "rfd3_T100_m0",
    "rfd3_T100_m1",
    "rfd3_cp_m0",
    "rfd3_cp_m1",
]

# LigandMPNN .fa filenames = PDB stem names = backbone names
FA_FILES = {name: SEQS_DIR / f"{name}.fa" for name in BACKBONE_NAMES}


def parse_fa(fa_path: Path) -> list[dict]:
    """
    Parse LigandMPNN FASTA output.
    Returns list of dicts: {seq, overall_confidence, ligand_confidence, seq_rec, is_template}
    """
    entries = []
    header, seq = None, None
    for line in fa_path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None and seq:
                entries.append(_parse_header(header, seq))
            header, seq = line[1:], ""
        elif header is not None:
            seq += line
    if header and seq:
        entries.append(_parse_header(header, seq))
    return entries


def _parse_header(header: str, seq: str) -> dict:
    is_template = "id=" not in header
    oc = _extract(header, r"overall_confidence=([\d.]+)")
    lc = _extract(header, r"ligand_confidence=([\d.]+)")
    sr = _extract(header, r"seq_rec=([\d.]+)")
    return {
        "seq": seq,
        "overall_confidence": float(oc) if oc else None,
        "ligand_confidence":  float(lc) if lc else None,
        "seq_rec":            float(sr) if sr else None,
        "is_template": is_template,
    }


def _extract(text: str, pattern: str):
    m = re.search(pattern, text)
    return m.group(1) if m else None


def main():
    all_entries = []
    missing = []

    for name, fa_path in FA_FILES.items():
        if not fa_path.exists():
            print(f"[MISSING] {fa_path}")
            missing.append(name)
            continue

        entries = parse_fa(fa_path)
        designs = [e for e in entries if not e["is_template"]]
        print(f"\n{name}: {len(entries)} total entries, {len(designs)} designed sequences")

        per_backbone_fasta = []
        for si, d in enumerate(designs):
            seq_id = f"{name}_s{si}"
            oc = d["overall_confidence"] or 0.0
            lc = d["ligand_confidence"]  or 0.0
            sr = d["seq_rec"]            or 0.0
            header = f">{seq_id} overall_confidence={oc:.4f} ligand_confidence={lc:.4f} seq_rec={sr:.4f}"
            per_backbone_fasta.append(header)
            per_backbone_fasta.append(d["seq"])
            all_entries.append((seq_id, d["seq"]))
            print(f"  {seq_id}: len={len(d['seq'])} conf_lig={lc:.3f}")

        out_fa = SEQS_DIR / f"{name}_designs.fasta"
        out_fa.write_text("\n".join(per_backbone_fasta) + "\n")
        print(f"  → {out_fa}")

    # Combined FASTA for Chai-1
    combined_fasta = RFD3_DIR / "rfd3_all_designs.fasta"
    lines = []
    for seq_id, seq in all_entries:
        lines.append(f">{seq_id}")
        lines.append(seq)
    combined_fasta.write_text("\n".join(lines) + "\n")
    print(f"\nCombined FASTA ({len(all_entries)} sequences) → {combined_fasta}")

    # Save LigandMPNN confidence scores for use in results_summary.csv
    lmpnn_scores = {}
    for name, fa_path in FA_FILES.items():
        if not fa_path.exists():
            continue
        entries = parse_fa(fa_path)
        designs = [e for e in entries if not e["is_template"]]
        for si, d in enumerate(designs):
            seq_id = f"{name}_s{si}"
            lmpnn_scores[seq_id] = {
                "conf_overall": d["overall_confidence"],
                "conf_ligand":  d["ligand_confidence"],
                "seq_rec":      d["seq_rec"],
            }
    scores_json = RFD3_DIR / "pipeline_outputs" / "lmpnn_scores.json"
    scores_json.parent.mkdir(exist_ok=True)
    scores_json.write_text(json.dumps(lmpnn_scores, indent=2))
    print(f"LigandMPNN scores → {scores_json}")

    if missing:
        print(f"\nWARNING: {len(missing)} backbone(s) missing LigandMPNN output: {missing}")
        print("Ensure LigandMPNN job completed successfully before proceeding.")


if __name__ == "__main__":
    main()
