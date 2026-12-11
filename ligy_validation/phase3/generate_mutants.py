#!/usr/bin/env python3
"""
Phase 3: Generate three point-mutant structures from 5VN5_chainC_clean.pdb
  - S222A : Ser222 → Ala  (remove OG; rename residue)
  - H223Q : His223 → Gln  (replace imidazole ring with amide chain)
  - R234K : Arg234 → Lys  (truncate guanidinium; extend amine)

Each output PDB keeps:
  - All Chain C ATOM records with the mutation applied
  - ZN HETATM (Chain C residue 400)

Run: conda run -p ~/anaconda3/envs/deep python ligy_validation/phase3/generate_mutants.py
"""
import math
import numpy as np
from pathlib import Path
from copy import deepcopy

PHASE1 = Path(__file__).resolve().parent.parent / "phase1"
PHASE3 = Path(__file__).resolve().parent
SRC    = PHASE1 / "5VN5_chainC_clean.pdb"


# ── PDB atom representation ───────────────────────────────────────────────────
def parse_pdb(path):
    atoms = []
    for line in Path(path).read_text().splitlines():
        if line.startswith(("ATOM","HETATM")):
            atoms.append({
                "record":  line[:6].rstrip(),
                "serial":  int(line[6:11]),
                "name":    line[12:16],          # keep exact spacing
                "altloc":  line[16],
                "resname": line[17:20],
                "chain":   line[21],
                "resnum":  int(line[22:26]),
                "icode":   line[26],
                "x":       float(line[30:38]),
                "y":       float(line[38:46]),
                "z":       float(line[46:54]),
                "occ":     line[54:60],
                "bfac":    line[60:66],
                "elem":    line[76:78] if len(line) >= 78 else "  ",
                "charge":  line[78:80] if len(line) >= 80 else "  ",
            })
    return atoms

def write_pdb(atoms, path, serial_start=1):
    lines = []
    serial = serial_start
    for a in atoms:
        line = (
            f"{a['record']:<6}{serial:>5} {a['name']:<4}{a['altloc']}"
            f"{a['resname']:<3} {a['chain']}{a['resnum']:>4}{a['icode']}"
            f"   {a['x']:>8.3f}{a['y']:>8.3f}{a['z']:>8.3f}"
            f"{a['occ']}{a['bfac']}          {a['elem']}{a['charge']}"
        )
        lines.append(line)
        serial += 1
    lines += ["TER", "END"]
    Path(path).write_text("\n".join(lines) + "\n")
    print(f"Wrote {len(atoms)} atoms → {path}")

def atom_xyz(atom):
    return np.array([atom["x"], atom["y"], atom["z"]])

def set_xyz(atom, xyz):
    a = dict(atom)
    a["x"], a["y"], a["z"] = float(xyz[0]), float(xyz[1]), float(xyz[2])
    return a

def get_atom(atoms, resnum, name_strip):
    """Return first atom matching resnum and stripped name."""
    for a in atoms:
        if a["resnum"] == resnum and a["name"].strip() == name_strip:
            return a
    return None

def new_atom(template, name_4char, resname, xyz, elem="C "):
    """Duplicate a template atom with new name/coords/element."""
    a = dict(template)
    a["name"]    = name_4char          # 4-char PDB field e.g. " CD "
    a["resname"] = resname
    a["x"], a["y"], a["z"] = float(xyz[0]), float(xyz[1]), float(xyz[2])
    a["elem"]    = elem
    a["charge"]  = "  "
    return a

def extend(p_from, p_to, bond_len):
    """Place a new atom by extending beyond p_to at bond_len in the p_from→p_to direction."""
    v = p_to - p_from
    v = v / np.linalg.norm(v)
    return p_to + v * bond_len

def place_sp2_pair(p_c, p_prev, bond_len_1, bond_len_2, angle_deg=120):
    """
    Place two atoms (A and B) on an sp2 carbon p_c, given the direction from p_prev.
    A is along the extended p_prev→p_c axis; B is rotated angle_deg away in the plane.
    Returns (A_xyz, B_xyz).
    """
    forward = p_c - p_prev
    forward = forward / np.linalg.norm(forward)

    # Build a perpendicular in an arbitrary plane
    ref = np.array([1, 0, 0]) if abs(forward[0]) < 0.9 else np.array([0, 1, 0])
    perp = np.cross(forward, ref)
    perp = perp / np.linalg.norm(perp)

    ang = math.radians(angle_deg / 2)
    # Two directions rotated ± ang from the forward axis (sp2 trigonal planar)
    dir_a = math.cos(ang) * forward + math.sin(ang) * perp
    dir_b = math.cos(ang) * forward - math.sin(ang) * perp

    return p_c + dir_a * bond_len_1, p_c + dir_b * bond_len_2


# ── Load source ───────────────────────────────────────────────────────────────
src_atoms = parse_pdb(SRC)


# ╔══════════════════════════════════════════════════════════════════════════════
# ║ Mutation 1: S222A — Ser222 → Ala
# ║ Action: remove OG (and its hydrogen HG); rename residue SER → ALA
# ╚══════════════════════════════════════════════════════════════════════════════
def make_S222A(atoms):
    out = []
    remove_names = {"OG", "HG"}      # hydroxyl O and its H
    for a in atoms:
        if a["resnum"] == 222:
            if a["name"].strip() in remove_names:
                continue
            a = dict(a)
            a["resname"] = "ALA"
        out.append(a)
    return out

# ╔══════════════════════════════════════════════════════════════════════════════
# ║ Mutation 2: H223Q — His223 → Gln
# ║ Action: replace imidazole ring (CG,ND1,CE1,NE2,CD2 + their H)
# ║         with amide chain (CG, CD, OE1, NE2)
# ║         Gln CG reuses His CG coordinates.
# ║         CD is placed extending CB→CG; OE1 and NE2 placed in sp2 plane.
# ╚══════════════════════════════════════════════════════════════════════════════
IMIDAZOLE_NAMES = {"CG","ND1","CE1","NE2","CD2","HD1","HD2","HE1"}

def make_H223Q(atoms):
    # Get key positions from His223
    cb  = atom_xyz(get_atom(atoms, 223, "CB"))
    cg  = atom_xyz(get_atom(atoms, 223, "CG"))   # reuse as Gln CG

    # CD: extend CB→CG direction, sp3 offset, bond 1.52 Å
    cd_xyz = extend(cb, cg, 1.52)

    # OE1 (C=O, 1.23 Å) and NE2 (C-N, 1.33 Å) in sp2 plane at CD
    oe1_xyz, ne2_xyz = place_sp2_pair(cd_xyz, cg,
                                       bond_len_1=1.23,
                                       bond_len_2=1.33,
                                       angle_deg=120)

    out = []
    for a in atoms:
        if a["resnum"] == 223:
            a = dict(a)
            a["resname"] = "GLN"
            strip = a["name"].strip()
            if strip in IMIDAZOLE_NAMES:
                continue                      # drop imidazole atoms
            out.append(a)
        else:
            out.append(a)

    # Find template atom (CB of 223) for metadata fields
    tmpl = get_atom(atoms, 223, "CB")

    # Insert Gln side-chain atoms after CB
    insert_after = max(i for i, a in enumerate(out)
                       if a["resnum"] == 223 and a["name"].strip() == "CB")

    gln_atoms = [
        new_atom(tmpl, " CG ", "GLN", cg,     "C "),
        new_atom(tmpl, " CD ", "GLN", cd_xyz,  "C "),
        new_atom(tmpl, " OE1", "GLN", oe1_xyz, "O "),
        new_atom(tmpl, " NE2", "GLN", ne2_xyz, "N "),
    ]
    for i, ga in enumerate(gln_atoms):
        out.insert(insert_after + 1 + i, ga)

    return out


# ╔══════════════════════════════════════════════════════════════════════════════
# ║ Mutation 3: R234K — Arg234 → Lys
# ║ Action: keep CB, CG, CD (same positions); rename NE → CE; add NZ;
# ║         remove CZ, NH1, NH2 and all their H atoms.
# ╚══════════════════════════════════════════════════════════════════════════════
ARG_REMOVE = {"CZ","NH1","NH2","HE","HH11","HH12","HH21","HH22"}

def make_R234K(atoms):
    ne_xyz  = atom_xyz(get_atom(atoms, 234, "NE"))
    cd_xyz  = atom_xyz(get_atom(atoms, 234, "CD"))
    nz_xyz  = extend(cd_xyz, ne_xyz, 1.47)      # extend CD→NE direction for NZ

    tmpl = get_atom(atoms, 234, "CD")
    out  = []
    for a in atoms:
        if a["resnum"] == 234:
            a = dict(a)
            a["resname"] = "LYS"
            strip = a["name"].strip()
            if strip in ARG_REMOVE:
                continue
            if strip == "NE":                   # rename NE → CE
                a["name"] = " CE "
                a["elem"] = "C "
            out.append(a)
        else:
            out.append(a)

    # Append NZ
    insert_after = max(i for i, a in enumerate(out)
                       if a["resnum"] == 234 and a["name"].strip() == "CE")
    nz = new_atom(tmpl, " NZ ", "LYS", nz_xyz, "N ")
    out.insert(insert_after + 1, nz)

    return out


# ── Generate and write ────────────────────────────────────────────────────────
mutations = {
    "S222A": make_S222A,
    "H223Q": make_H223Q,
    "R234K": make_R234K,
}

for mut_name, fn in mutations.items():
    mutant = fn(deepcopy(src_atoms))
    out_path = PHASE3 / f"5VN5_chainC_{mut_name}.pdb"
    write_pdb(mutant, out_path)

    # Quick sanity check
    res_check = {222: None, 223: None, 234: None}
    for a in mutant:
        if a["resnum"] in res_check and a["name"].strip() == "CA":
            res_check[a["resnum"]] = a["resname"]
    print(f"  {mut_name} residue names: "
          f"222={res_check[222]}  223={res_check[223]}  234={res_check[234]}")

    # Verify mutation-specific atoms
    present = {a["name"].strip() for a in mutant if a["resnum"] == int(mut_name[1:4])}
    if mut_name == "S222A":
        assert "OG" not in present, "OG should be removed"
        assert "CB" in present,     "CB must stay"
    elif mut_name == "H223Q":
        assert "ND1" not in present, "ND1 should be removed"
        assert "CD" in present,      "CD must be added"
        assert "OE1" in present,     "OE1 must be added"
        assert "NE2" in present,     "NE2 must be present"
    elif mut_name == "R234K":
        assert "CZ"  not in present, "CZ should be removed"
        assert "NH1" not in present, "NH1 should be removed"
        assert "CE"  in present,     "CE must be present"
        assert "NZ"  in present,     "NZ must be added"
    print(f"  Assertions passed for {mut_name} ✓\n")

print("Phase 3 complete.")
