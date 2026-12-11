#!/usr/bin/env python3
"""
Prepare JSON input files for LigandMPNN.

Creates:
  ligandmpnn/pdb_path_multi.json     — list of 4 backbone PDB paths
  ligandmpnn/fixed_residues_multi.json — dict: pdb_path → "A52 A92 ..."

Fixed positions derived from diffused_index_map in each backbone's JSON file.
All 11 guidepost positions are fixed for CP backbones (9 chain-C + D29 + B234).

Run on login node (no GPU needed):
    python3 step2_prepare_ligandmpnn_inputs.py
"""
import json
from pathlib import Path

RFD3_DIR   = Path(__file__).resolve().parent
BACKBONE_DIR = RFD3_DIR / "backbones"
LMPNN_DIR  = RFD3_DIR / "ligandmpnn"
LMPNN_DIR.mkdir(exist_ok=True)

# Backbone PDB paths (must exist after step1)
BACKBONES = {
    "rfd3_T100_m0": BACKBONE_DIR / "rfd3_T100_m0.pdb",
    "rfd3_T100_m1": BACKBONE_DIR / "rfd3_T100_m1.pdb",
    "rfd3_cp_m0":   BACKBONE_DIR / "rfd3_cp_m0.pdb",
    "rfd3_cp_m1":   BACKBONE_DIR / "rfd3_cp_m1.pdb",
}

# Source JSON files containing diffused_index_map
INDEX_JSONS = {
    "rfd3_T100_m0": RFD3_DIR / "rfd3_T100" / "6E6I_T100_rfd3_6E6I_active_site_rfd3_0_model_0.json",
    "rfd3_T100_m1": RFD3_DIR / "rfd3_T100" / "6E6I_T100_rfd3_6E6I_active_site_rfd3_0_model_1.json",
    "rfd3_cp_m0":   RFD3_DIR / "rfd3_crossprotomer" / "6E6I_cp_rfd3_6E6I_crossprotomer_rfd3_0_model_0.json",
    "rfd3_cp_m1":   RFD3_DIR / "rfd3_crossprotomer" / "6E6I_cp_rfd3_6E6I_crossprotomer_rfd3_0_model_1.json",
}


def parse_fixed_positions(index_json_path: Path) -> str:
    """
    Parse diffused_index_map from RFD3 JSON.
    Returns space-separated residue IDs for LigandMPNN fixed_residues_multi.
    E.g. "A52 A92 A108 A109 A110 A116 A161 A169 A184"
    """
    data = json.loads(index_json_path.read_text())
    dim  = data["diffused_index_map"]
    # Exclude ligand keys (HVS, ZN) — only protein positions
    protein_positions = [v for k, v in dim.items() if k not in ("HVS", "ZN")]
    # Sort by residue number for readability
    protein_positions.sort(key=lambda x: int(x[1:]))
    return " ".join(protein_positions)


def main():
    pdb_path_list = []
    fixed_residues_dict = {}

    for name, pdb_path in BACKBONES.items():
        if not pdb_path.exists():
            print(f"  [WARN] PDB not found: {pdb_path} — run step1 first")
            continue

        json_path = INDEX_JSONS[name]
        fixed = parse_fixed_positions(json_path)
        key   = str(pdb_path)

        pdb_path_list.append(key)
        fixed_residues_dict[key] = fixed
        print(f"  {name}: {fixed}")

    pdb_path_multi_out = LMPNN_DIR / "pdb_path_multi.json"
    fixed_res_out      = LMPNN_DIR / "fixed_residues_multi.json"

    pdb_path_multi_out.write_text(json.dumps(pdb_path_list, indent=2))
    fixed_res_out.write_text(json.dumps(fixed_residues_dict, indent=2))

    print(f"\nWrote: {pdb_path_multi_out}")
    print(f"Wrote: {fixed_res_out}")
    print(f"\n{len(pdb_path_list)} backbone(s) configured for LigandMPNN.")


if __name__ == "__main__":
    main()
