#!/usr/bin/env python3
"""
Fix chain_B_tsa.pdb for T100_d0_s3 (and any design).

Two bugs in the original build_tsa_from_hvs.py:
  1. In chain_B.pdb the phenyl-ketone C is named "C09" (not "C10") because
     chain_B.pdb uses 6E6I-crystal atom numbering, which is different from
     hvs.mol2 / hvs_top.rtf naming.  The script mistakenly read hvs_coords['C10']
     (the ipso ring C) as the gem-diol carbon.
  2. O12 was therefore placed bridging ipso (C10) and ortho-2 (C16), giving
     an arene oxide instead of a gem-diol.

This script:
  - Reads chain_B.pdb (chain_B / 6E6I-crystal atom names).
  - Renames every heavy atom to the mol2/RTF names (required by tsa.str / psfgen).
  - Places O12 correctly at the sp2-plane normal of the true phenyl-ketone C
    (chain_B "C09" → mol2 "C10").
  - Writes a corrected chain_B_tsa.pdb with mol2 atom names.

Usage:
    conda run -n rfd3 python fix_chain_B_tsa.py [system_dir] [output_path]

    system_dir   : e.g. systems/T100_d0_s3   (contains chain_B.pdb)
    output_path  : where to write chain_B_tsa.pdb  (default: same dir)
"""

import sys
import os
import math

# ── Name mapping: chain_B.pdb atom name → mol2/RTF atom name ─────────────────
CHAIN_B_TO_MOL2 = {
    'C01': 'C03',   # alkene CH (=C02 in mol2)
    'C02': 'C04',   # alpha-keto C (=O05)
    'C03': 'C06',   # carboxylate C (COO-)
    'C04': 'C02',   # sp2 branch (methyl + alkene + sp3-CH2)
    'C06': 'C09',   # sp3 CH2
    'C09': 'C10',   # phenyl-ketone C  ← THIS is the gem-diol carbon
    'C10': 'C12',   # ipso aromatic C
    'C12': 'C13',   # ring ortho-1
    'C13': 'C14',   # ring meta-1
    'C14': 'C15',   # ring para
    'C15': 'C16',   # ring meta-2
    'C16': 'C17',   # ring ortho-2
    'C17': 'C01',   # methyl CH3
    'O05': 'O05',   # alpha-keto O (same)
    'O07': 'O07',   # carboxylate O (same)
    'O08': 'O08',   # carboxylate O (same)
    'O11': 'O11',   # phenyl-ketone O → gem-diol OH1 (same)
}

def dist(a, b):
    return math.sqrt(sum((ai-bi)**2 for ai, bi in zip(a, b)))

def sub(a, b):
    return tuple(ai-bi for ai, bi in zip(a, b))

def norm(v):
    return math.sqrt(sum(x*x for x in v))

def unit(v):
    n = norm(v); return tuple(x/n for x in v)

def cross(u, v):
    return (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])

def dot(u, v):
    return sum(a*b for a, b in zip(u, v))

def add(a, b):
    return tuple(ai+bi for ai, bi in zip(a, b))

def scale(v, s):
    return tuple(x*s for x in v)

# ── Parse chain_B.pdb ─────────────────────────────────────────────────────────
system_dir  = sys.argv[1] if len(sys.argv) > 1 else '.'
output_path = sys.argv[2] if len(sys.argv) > 2 else os.path.join(system_dir, 'chain_B_tsa.pdb')

chain_b_pdb = os.path.join(system_dir, 'chain_B.pdb')
if not os.path.exists(chain_b_pdb):
    print(f"ERROR: {chain_b_pdb} not found"); sys.exit(1)

raw_lines  = []   # original HETATM lines in order
cb_coords  = {}   # chain_B name → (x,y,z)

with open(chain_b_pdb) as f:
    for line in f:
        if line.startswith(('ATOM','HETATM')):
            name = line[12:16].strip()
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            cb_coords[name] = (x, y, z)
            raw_lines.append(line.rstrip())

print(f"Loaded {len(cb_coords)} heavy atoms from {chain_b_pdb}")

# ── Identify key atoms (using chain_B.pdb naming) ─────────────────────────────
# chain_B 'C09' = mol2 C10 = phenyl-ketone C = gem-diol carbon
# chain_B 'O11' = mol2 O11 = ketone O → gem-diol OH1
# chain_B 'C06' = mol2 C09 = sp3 CH2  (one neighbour of gem-diol C)
# chain_B 'C10' = mol2 C12 = ipso ring C (other neighbour of gem-diol C)
GEM_C  = cb_coords['C09']   # gem-diol carbon (mol2 C10)
OH1    = cb_coords['O11']   # ketone O → gem-diol OH1 (mol2 O11)
SP3_C  = cb_coords['C06']   # sp3 CH2 neighbour (mol2 C09)
IPSO_C = cb_coords['C10']   # ipso ring C (mol2 C12)

print(f"\nGem-diol C (chain_B C09 / mol2 C10): {GEM_C}")
print(f"  dist to O11 (should be ~1.27 Å C=O): {dist(GEM_C,OH1):.3f} Å")
print(f"  dist to C06 (should be ~1.49 Å C-C):  {dist(GEM_C,SP3_C):.3f} Å")
print(f"  dist to C10 (should be ~1.44 Å C-C):  {dist(GEM_C,IPSO_C):.3f} Å")

# ── Place O12: 4th tetrahedral position of gem-diol C ────────────────────────
# sp2 plane: SP3_C – GEM_C – OH1  (the carbonyl is in this plane)
# Normal to that plane, on the opposite side from IPSO_C → gem-diol OH2 position
v_sp3  = unit(sub(SP3_C,  GEM_C))
v_oh1  = unit(sub(OH1,    GEM_C))
v_ipso = unit(sub(IPSO_C, GEM_C))

n = unit(cross(v_sp3, v_oh1))
# Place O12 on the same side as the ring (away from the methyl/C01 region).
# cross(v_sp3, v_oh1) already points toward the ring when dot > 0 with v_ipso;
# flip only when it points away (toward methyl), which would create a C01-O12 clash.
if dot(n, v_ipso) < 0:
    n = tuple(-x for x in n)

O12 = add(GEM_C, scale(n, 1.43))

print(f"\nO12 (new gem-diol OH2) placed at: ({O12[0]:.3f}, {O12[1]:.3f}, {O12[2]:.3f})")
print(f"  dist to gem-diol C (mol2 C10): {dist(O12, GEM_C):.3f} Å  (target 1.43 Å)")
print(f"  dist to O11 (gem-OH1):         {dist(O12, OH1):.3f} Å")
print(f"  dist to ipso C (mol2 C12):     {dist(O12, IPSO_C):.3f} Å  (must be >2 Å)")
print(f"  dist to sp3 CH2 (mol2 C09):    {dist(O12, SP3_C):.3f} Å  (must be >2 Å)")

# Safety check
for name, pos in cb_coords.items():
    d = dist(O12, pos)
    if d < 1.8:
        print(f"  WARNING: O12 is {d:.3f} Å from {name} — may clash!")

# ── Write corrected chain_B_tsa.pdb (mol2 atom names) ───────────────────────
# Determine last serial number
last_serial = max(int(l[6:11]) for l in raw_lines if l.startswith(('ATOM','HETATM')))

out_lines = []
for line in raw_lines:
    cb_name = line[12:16].strip()
    mol2_name = CHAIN_B_TO_MOL2.get(cb_name, cb_name)
    # Reformat atom name field (4 chars, left-padded)
    padded = f" {mol2_name:<3}" if len(mol2_name) < 4 else mol2_name[:4]
    # Overwrite cols 12-15 and ensure residue name is TSA
    newline = line[:12] + padded + ' TSA' + line[20:]
    out_lines.append(newline)

# Append O12 line
o12_serial = last_serial + 1
o12_line = (f"HETATM{o12_serial:5d}  O12 TSA B   1    "
            f"{O12[0]:8.3f}{O12[1]:8.3f}{O12[2]:8.3f}"
            f"  1.00  0.00           O")
out_lines.append(o12_line)
out_lines.append("END")

with open(output_path, 'w') as f:
    for l in out_lines:
        f.write(l + '\n')

print(f"\nWritten {len([l for l in out_lines if l.startswith(('ATOM','HETATM'))])} heavy atoms → {output_path}")
print("\nVerification — all atoms with mol2 names:")
for l in out_lines:
    if l.startswith(('ATOM','HETATM')):
        print(f"  {l[12:16]}  x={l[30:38].strip()} y={l[38:46].strip()} z={l[46:54].strip()}")

print("\nNext steps:")
print("  1. Rebuild PSF: vmd -dispdev text -e build_tsa_system.tcl -args T100_d0_s3")
print("  2. Re-submit TSA-MD replicates with new PSF + correct chain_B_tsa.pdb")
