#!/usr/bin/env python3
"""
Build holo PDB inputs for LigandMPNN scoring.

For each LigY variant (WT, S222A, H223Q, R234K):
  - Protein: Phase 3 mutant crystal structure (5VN5 Chain C), renamed to Chain A
  - Ligand:  Phase 2 Vina best pose (pose_final.pdb), renamed to Chain B / resname LIG

Both sources are in the 5VN5 coordinate frame — no superposition needed.

Output: phase5_ligmpnn/holo_inputs/{variant}_holo.pdb
"""
from pathlib import Path

PHASE3    = Path(__file__).resolve().parent.parent / "phase3"
PHASE2    = Path(__file__).resolve().parent.parent / "phase2"
OUT_DIR   = Path(__file__).resolve().parent / "holo_inputs"
LIGAND_PDB = PHASE2 / "pose_final.pdb"

VARIANTS = {
    "LigY_WT":    PHASE3.parent / "phase1" / "5VN5_chainC_clean.pdb",
    "LigY_S222A": PHASE3 / "5VN5_chainC_S222A.pdb",
    "LigY_H223Q": PHASE3 / "5VN5_chainC_H223Q.pdb",
    "LigY_R234K": PHASE3 / "5VN5_chainC_R234K.pdb",
}


def rechain_protein(pdb_path: Path, new_chain: str = "A") -> list[str]:
    """Return ATOM/TER lines with chain relabeled to new_chain."""
    lines = []
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM") or line.startswith("TER"):
            line = line[:21] + new_chain + line[22:]
            lines.append(line)
    return lines


def rechain_ligand(pdb_path: Path, new_chain: str = "B", new_resname: str = "LIG") -> list[str]:
    """
    Return HETATM lines for the ligand with chain and resname relabeled.
    pose_final.pdb has ATOM records (Vina output convention) — treat all as HETATM.
    Skip H atoms.
    """
    lines = []
    serial = 1
    for line in pdb_path.read_text().splitlines():
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            continue
        atom_name = line[12:16].strip()
        if atom_name.startswith("H"):
            continue
        # Rebuild as HETATM with new chain and resname
        new_line = (
            f"HETATM{serial:>5}  {atom_name:<4}{new_resname:<3} "
            f"{new_chain}{1:>4}    "
            f"{line[30:54]}"
            f"  1.00  0.00          {atom_name[0]:>2}\n"
        )
        lines.append(new_line.rstrip())
        serial += 1
    return lines


OUT_DIR.mkdir(parents=True, exist_ok=True)

for variant, protein_pdb in VARIANTS.items():
    out_pdb = OUT_DIR / f"{variant}_holo.pdb"
    protein_lines = rechain_protein(protein_pdb, "A")
    ligand_lines  = rechain_ligand(LIGAND_PDB, "B", "LIG")

    with open(out_pdb, "w") as fh:
        fh.write("\n".join(protein_lines) + "\n")
        fh.write("TER\n")
        fh.write("\n".join(ligand_lines) + "\n")
        fh.write("END\n")

    n_prot = sum(1 for l in protein_lines if l.startswith("ATOM"))
    print(f"{variant}: {n_prot} protein ATOM + {len(ligand_lines)} ligand HETATM → {out_pdb.name}")

print("\nDone. Holo inputs ready for LigandMPNN scoring.")
