#!/usr/bin/env python3
"""
02b_update_mol2_coords.py
Transfer GAFF2 atom types + AM1-BCC charges from antechamber output
(which used the tsa_raw.mol2 vacuum geometry) to a new mol2 that places
TSA at the binding-site coordinates from chain_B_tsa.pdb.

The hardcoded atom index mapping (1-based mol2 index → chain_B_tsa.pdb name)
was derived from element + connectivity analysis of tsa_raw.mol2.

H atoms are repositioned by preserving their displacement vector relative to
their bonded heavy atom (from the vacuum mol2), then applying that vector to
the updated heavy-atom position in the binding-site frame.

Output: tsa_gaff2_site.mol2  (used by tleap to build the solvated system)
"""
import math
import re
from pathlib import Path

GAFF2_MOL2  = Path("/global/home/hpc4763/RFdiffusion2/namd_md/toppar/tsa_gaff2/tsa_gaff2.mol2")
RAW_MOL2    = Path("/global/home/hpc4763/RFdiffusion2/namd_md/toppar/tsa_hvs/tsa_raw.mol2")
SITE_PDB    = Path("/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_tsa/chain_B_tsa.pdb")
OUT_MOL2    = Path("/global/home/hpc4763/RFdiffusion2/namd_md/toppar/tsa_gaff2/tsa_gaff2_site.mol2")

# ── Hardcoded map: mol2 atom index (1-based) → chain_B_tsa.pdb atom name ─────
# Derived from element + connectivity of tsa_raw.mol2 vs tsa.str naming.
HEAVY_MAP = {
    1:  "O07",   # O  (o)     carboxylate O
    2:  "C06",   # C  (ce)    carboxylate C
    3:  "O08",   # O1 (o)     carboxylate O (alt)
    4:  "C04",   # C1 (c)     alpha-keto C
    5:  "O05",   # O2 (o)     alpha-keto O
    6:  "C03",   # C2 (ce)    alkene C (Ha-bearing)
    7:  "C02",   # C3 (c2)    alkene C (methyl-bearing)
    8:  "C01",   # C4 (c3)    methyl C
    9:  "C09",   # C5 (c3)    sp3 CH2
    10: "C10",   # C6 (c3)    gem-diol C (sp3, quaternary)
    11: "O11",   # O3 (oh)    gem-diol OH1
    12: "O12",   # O4 (oh)    gem-diol OH2
    13: "C12",   # C7 (ca)    ipso ring C
    14: "C13",   # C8 (ca)    ring ortho-1
    15: "C14",   # C9 (ca)    ring meta-1
    16: "C15",   # C10(ca)    ring para
    17: "C16",   # C11(ca)    ring meta-2
    18: "C17",   # C12(ca)    ring ortho-2
}

# ── Parse chain_B_tsa.pdb → {atom_name: (x,y,z)} ─────────────────────────────
site_coords = {}
with open(SITE_PDB) as f:
    for line in f:
        if line.startswith(("ATOM", "HETATM")):
            name = line[12:16].strip()
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            site_coords[name] = (x, y, z)

print(f"Binding-site heavy atoms loaded: {sorted(site_coords.keys())}")

# ── Fix O11 bond length: still at C=O distance (1.268 Å), extend to sp3 C-OH ─
# O11 was the original C=O oxygen; fix_chain_B_tsa.py kept it at its crystal
# position. The GAFF2 oh-c3 equilibrium is ~1.43 Å; set it explicitly here.
TARGET_CO_SP3 = 1.43  # Å
C10 = site_coords["C10"]
O11 = site_coords["O11"]
vec = tuple(O11[i] - C10[i] for i in range(3))
cur_len = math.sqrt(sum(v*v for v in vec))
unit = tuple(v / cur_len for v in vec)
O11_fixed = tuple(C10[i] + unit[i] * TARGET_CO_SP3 for i in range(3))
print(f"\nO11 bond length correction: {cur_len:.3f} Å → {TARGET_CO_SP3:.3f} Å")
print(f"  old O11: {O11}")
print(f"  new O11: {tuple(round(x,3) for x in O11_fixed)}")
site_coords["O11"] = O11_fixed

# ── Parse tsa_raw.mol2 → original (vacuum) atom coordinates ──────────────────
def parse_mol2_atoms(path):
    """Return list of (name, x, y, z) in mol2 order (1-indexed)."""
    atoms, in_atom = [], False
    with open(path) as f:
        for line in f:
            if "@<TRIPOS>ATOM" in line:
                in_atom = True; continue
            if "@<TRIPOS>" in line and in_atom:
                break
            if in_atom and line.strip():
                p = line.split()
                atoms.append((p[1], float(p[2]), float(p[3]), float(p[4])))
    return atoms

def parse_mol2_bonds(path):
    """Return list of (idx1, idx2) 1-based bond pairs."""
    bonds, in_bond = [], False
    with open(path) as f:
        for line in f:
            if "@<TRIPOS>BOND" in line:
                in_bond = True; continue
            if "@<TRIPOS>" in line and in_bond:
                break
            if in_bond and line.strip():
                p = line.split()
                bonds.append((int(p[1]), int(p[2])))
    return bonds

raw_atoms = parse_mol2_atoms(RAW_MOL2)
raw_bonds = parse_mol2_bonds(RAW_MOL2)

# Build neighbor map for H atoms
neighbors = {i+1: [] for i in range(len(raw_atoms))}
for a, b in raw_bonds:
    neighbors[a].append(b)
    neighbors[b].append(a)

# ── Parse tsa_gaff2.mol2 (antechamber output) — read full text ───────────────
gaff2_text = GAFF2_MOL2.read_text()

# ── Build new coordinates for each atom ──────────────────────────────────────
# Atom sections in mol2: split by @<TRIPOS> blocks
atom_section_re = re.compile(
    r"(@<TRIPOS>ATOM\n)(.*?)(?=@<TRIPOS>|\Z)", re.DOTALL
)
match = atom_section_re.search(gaff2_text)
atom_lines = match.group(2).strip().splitlines()

new_atom_lines = []
for i, line in enumerate(atom_lines):
    idx = i + 1  # 1-based
    parts = line.split()
    if idx in HEAVY_MAP:
        # Use binding-site coordinates
        pdb_name = HEAVY_MAP[idx]
        if pdb_name not in site_coords:
            raise ValueError(f"Atom {pdb_name} not found in {SITE_PDB}")
        x, y, z = site_coords[pdb_name]
        raw_x, raw_y, raw_z = raw_atoms[idx-1][1:]
        print(f"  [{idx:2d}] {parts[1]:5s} ({parts[5]:4s}) {pdb_name:5s}: "
              f"vacuum({raw_x:.3f},{raw_y:.3f},{raw_z:.3f}) → "
              f"site({x:.3f},{y:.3f},{z:.3f})")
    else:
        # H atom: find bonded heavy atom, preserve relative displacement
        bonded_heavy = [n for n in neighbors[idx] if n <= 18]
        if not bonded_heavy:
            # Fallback: keep vacuum coordinates
            x, y, z = raw_atoms[idx-1][1:]
            print(f"  [{idx:2d}] {parts[1]:5s} ({parts[5]:4s}) H fallback to vacuum")
        else:
            hvy_idx   = bonded_heavy[0]                       # 1-based index
            old_hvy   = raw_atoms[hvy_idx - 1][1:]            # vacuum heavy coords
            new_hvy   = site_coords[HEAVY_MAP[hvy_idx]]       # site heavy coords
            old_h     = raw_atoms[idx - 1][1:]                # vacuum H coords
            # displacement in vacuum frame
            dx = old_h[0] - old_hvy[0]
            dy = old_h[1] - old_hvy[1]
            dz = old_h[2] - old_hvy[2]
            x  = new_hvy[0] + dx
            y  = new_hvy[1] + dy
            z  = new_hvy[2] + dz

    # Rewrite the line preserving all non-coordinate fields
    new_line = (f"{int(parts[0]):7d} {parts[1]:<8s}"
                f"{x:10.4f}{y:10.4f}{z:10.4f} "
                f"{parts[5]:<8s}{parts[6]:<5s}{parts[7]:<8s}{parts[8]:>10s}")
    new_atom_lines.append(new_line)

# ── Reconstruct mol2 text with updated atom section ──────────────────────────
new_atom_block = match.group(1) + "\n".join(new_atom_lines) + "\n"
new_text = atom_section_re.sub(new_atom_block, gaff2_text, count=1)

OUT_MOL2.write_text(new_text)
print(f"\nWritten: {OUT_MOL2}")

# ── Verification: check gem-diol distances in updated mol2 ───────────────────
def dist(a, b):
    return math.sqrt(sum((ai-bi)**2 for ai, bi in zip(a, b)))

C10_site = site_coords["C10"]
O11_site = site_coords["O11"]
O12_site = site_coords["O12"]
C09_site = site_coords["C09"]
C12_site = site_coords["C12"]

print("\n=== Gem-diol geometry in updated mol2 (from chain_B_tsa.pdb) ===")
print(f"  C10-O11: {dist(C10_site, O11_site):.3f} Å  (target ~1.43 Å)")
print(f"  C10-O12: {dist(C10_site, O12_site):.3f} Å  (target ~1.43 Å)")
print(f"  C10-C09: {dist(C10_site, C09_site):.3f} Å  (target ~1.53 Å)")
print(f"  C10-C12: {dist(C10_site, C12_site):.3f} Å  (target ~1.51 Å)")
print(f"  O11-O12: {dist(O11_site, O12_site):.3f} Å  (>2.0 Å required)")
