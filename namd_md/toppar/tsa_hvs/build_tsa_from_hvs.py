#!/usr/bin/env python3
"""
Build TSA mol2 and chain_B_tsa.pdb by modifying HVS at C10 (the gem-diol carbon).

HVS C10 = HOPDA C6 = phenyl-adjacent α-keto carbon (paper's attacked carbon).
TSA modification:
  C10: sp2 C.2 (C=O11) → sp3 C.3 (C(OH)(OH))
  O11: double bond keto → single bond hydroxyl (O.3), add H11
  O12: new gem-diol oxygen (O.3), bonded to C10, add H12

Inputs:
  hvs.mol2         — original HVS mol2 (28 atoms, named C01-C17, O05/07/08/11, H/H1-H10)
  chain_B.pdb      — HVS heavy atoms in active-site position (17 atoms, from system)

Outputs (written to same directory as this script):
  tsa_cgenff.mol2  — TSA mol2 for CGenFF submission (HVS-consistent naming)
  chain_B_tsa.pdb  — TSA heavy atoms in active-site position (18 atoms: 17 HVS + O12)

Usage:
  python3 build_tsa_from_hvs.py <chain_B_pdb> [output_dir]
  e.g.: python3 build_tsa_from_hvs.py \\
    /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3/chain_B.pdb \\
    /global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3
"""
import sys
import os
import re
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
HVS_MOL2   = os.path.join(SCRIPT_DIR, "..", "hvs.mol2")

chain_B_pdb = sys.argv[1] if len(sys.argv) > 1 else None
out_dir     = sys.argv[2] if len(sys.argv) > 2 else SCRIPT_DIR

if not chain_B_pdb or not os.path.exists(chain_B_pdb):
    print(f"ERROR: chain_B.pdb not found: {chain_B_pdb}")
    sys.exit(1)

# ── 1. Parse chain_B.pdb (HVS heavy atoms, in active-site coordinates) ────────
hvs_coords = {}   # name → (x, y, z)
with open(chain_B_pdb) as f:
    for line in f:
        if not (line.startswith('ATOM') or line.startswith('HETATM')):
            continue
        name = line[12:16].strip()
        x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        hvs_coords[name] = np.array([x, y, z])

print(f"HVS heavy atoms loaded: {len(hvs_coords)}")
if 'C10' not in hvs_coords:
    print("ERROR: C10 not found in chain_B.pdb")
    print("  Available atoms:", sorted(hvs_coords.keys()))
    sys.exit(1)

# ── 2. Compute position for new O12 (gem-diol second OH at C10) ───────────────
# C10 is currently bonded to: C09, O11, C12  (3 bonds, sp2)
# In the TSA, C10 is sp3 with 4 bonds: C09, O11, C12, O12 (new)
# Position O12 at ~1.43 A from C10 in the 4th tetrahedral direction

C10 = hvs_coords['C10']
C09 = hvs_coords['C09']
O11 = hvs_coords['O11']
C12 = hvs_coords['C12']

# Unit vectors of existing 3 bonds from C10 (sp2: C09, O11, C12 all in-plane)
v1 = (C09 - C10) / np.linalg.norm(C09 - C10)
v2 = (O11 - C10) / np.linalg.norm(O11 - C10)
v3 = (C12 - C10) / np.linalg.norm(C12 - C10)

# For sp2→sp3 conversion: the 4th bond points perpendicular to the sp2 plane.
# Normal to the plane defined by C09-C10-O11:
n = np.cross(v1, v2)
n /= np.linalg.norm(n)
# Choose the side pointing away from C12 (solvent-accessible)
if np.dot(n, v3) > 0:
    n = -n   # flip so n is on opposite side from C12

O12_pos = C10 + 1.43 * n    # C-O single bond ~1.43 A

print(f"C10 position: {C10}")
print(f"O12 position: {O12_pos}  (dist to C10: {np.linalg.norm(O12_pos - C10):.3f} A)")
print(f"Bond angle C09-C10-O12: {np.degrees(np.arccos(np.clip(np.dot(v1, n), -1, 1))):.1f} deg (should be ~109°)")
print(f"Bond angle O11-C10-O12: {np.degrees(np.arccos(np.clip(np.dot(v2, n), -1, 1))):.1f} deg (should be ~109°)")

# ── 3. Write chain_B_tsa.pdb (18 heavy atoms) ─────────────────────────────────
out_pdb = os.path.join(out_dir, "chain_B_tsa.pdb")

# Preserve all lines from chain_B.pdb, append O12
pdb_lines = []
with open(chain_B_pdb) as f:
    for line in f:
        if line.strip() == 'END':
            continue
        pdb_lines.append(line.rstrip())

# Find last serial number
last_serial = max(int(l[6:11]) for l in pdb_lines if l.startswith(('ATOM','HETATM')))
last_resnum = 1   # HVS is always residue 1

o12_serial = last_serial + 1
o12_line = (f"HETATM{o12_serial:5d}  O12 TSA B   1    "
            f"{O12_pos[0]:8.3f}{O12_pos[1]:8.3f}{O12_pos[2]:8.3f}"
            f"  1.00  0.00           O")
pdb_lines.append(o12_line)
pdb_lines.append("END")

# Also rename residue from HVS to TSA in all lines
pdb_out = []
for line in pdb_lines:
    if line.startswith(('ATOM','HETATM')):
        line = line[:17] + 'TSA' + line[20:]
    pdb_out.append(line)

with open(out_pdb, 'w') as f:
    f.write('\n'.join(pdb_out) + '\n')
print(f"\nWritten: {out_pdb}  ({len([l for l in pdb_out if l.startswith(('ATOM','HETATM'))])} HETATM lines)")

# ── 4. Build tsa_cgenff.mol2 from hvs.mol2 ────────────────────────────────────
# Read hvs.mol2
with open(HVS_MOL2) as f:
    mol2_txt = f.read()

sections = mol2_txt.split('@<TRIPOS>')
atom_lines = [s for s in sections if s.startswith('ATOM')][0].strip().split('\n')[1:]
bond_lines  = [s for s in sections if s.startswith('BOND')][0].strip().split('\n')[1:]

# Parse atoms
atoms = []
for l in atom_lines:
    parts = l.split()
    if len(parts) < 9: continue
    atoms.append({
        'idx':  int(parts[0]),
        'name': parts[1],
        'x':    float(parts[2]),
        'y':    float(parts[3]),
        'z':    float(parts[4]),
        'type': parts[5],
        'mol':  parts[6],
        'res':  parts[7],
        'q':    parts[8],
    })

# Build name→idx map
name_to_idx = {a['name']: a['idx'] for a in atoms}
idx_to_atom = {a['idx']: a for a in atoms}

# Modify C10: C.2 → C.3 (sp2 keto → sp3 gem-diol)
for a in atoms:
    if a['name'] == 'C10':
        a['type'] = 'C.3'
        a['q']    = '0.1953'   # similar to gem-diol sp3 C (approximate; CGenFF will refine)
        # Update coordinates from chain_B.pdb (actual active-site position)
        a['x'], a['y'], a['z'] = C10

# Modify O11: O.co2 → O.3 (keto → hydroxyl)
for a in atoms:
    if a['name'] == 'O11':
        a['type'] = 'O.3'
        a['q']    = '-0.3608'
        a['x'], a['y'], a['z'] = O11

# Update all conserved atom coordinates to active-site positions from chain_B.pdb
for a in atoms:
    if a['name'] in hvs_coords:
        pos = hvs_coords[a['name']]
        a['x'], a['y'], a['z'] = pos

# Add new atom O12 (gem-diol 2nd OH)
new_idx = max(a['idx'] for a in atoms) + 1
atoms.append({
    'idx':  new_idx,
    'name': 'O12',
    'x':    O12_pos[0],
    'y':    O12_pos[1],
    'z':    O12_pos[2],
    'type': 'O.3',
    'mol':  '1',
    'res':  'TSA',
    'q':    '-0.3608',
})
print(f"O12 added as atom {new_idx}")

# Add H11 (on O11) and H12 (on O12) — place ~0.96 A from O in a reasonable direction
def place_h(O_pos, C_pos, length=0.96):
    """Place H on O pointing away from C."""
    v = O_pos - C_pos
    v /= np.linalg.norm(v)
    return O_pos + length * v

H11_pos = place_h(O11, C10)
H12_pos = place_h(O12_pos, C10)

# Find last H atom to determine new indices
h_idx_start = new_idx + 1
atoms.append({'idx': h_idx_start,   'name': 'H11', 'x': H11_pos[0], 'y': H11_pos[1], 'z': H11_pos[2],
              'type': 'H', 'mol': '1', 'res': 'TSA', 'q': '0.2131'})
atoms.append({'idx': h_idx_start+1, 'name': 'H12', 'x': H12_pos[0], 'y': H12_pos[1], 'z': H12_pos[2],
              'type': 'H', 'mol': '1', 'res': 'TSA', 'q': '0.2131'})

# Parse bonds and modify
bonds = []
for l in bond_lines:
    parts = l.split()
    if len(parts) < 4: continue
    bonds.append({'idx': int(parts[0]), 'a1': int(parts[1]), 'a2': int(parts[2]), 'type': parts[3]})

# Change C10-O11 bond from double (2) to single (1)
c10_idx = name_to_idx['C10']
o11_idx = name_to_idx['O11']
for b in bonds:
    if set([b['a1'], b['a2']]) == set([c10_idx, o11_idx]):
        b['type'] = '1'
        print(f"  Bond {b['idx']}: C10-O11 changed from double to single")

# Add new bonds: C10-O12, O11-H11, O12-H12
next_bond_idx = max(b['idx'] for b in bonds) + 1
bonds.append({'idx': next_bond_idx,   'a1': c10_idx,        'a2': new_idx,         'type': '1'})  # C10-O12
bonds.append({'idx': next_bond_idx+1, 'a1': o11_idx,        'a2': h_idx_start,     'type': '1'})  # O11-H11
bonds.append({'idx': next_bond_idx+2, 'a1': new_idx,        'a2': h_idx_start+1,   'type': '1'})  # O12-H12
print(f"  Added bonds: C10-O12, O11-H11, O12-H12")

# ── 5. Write tsa_cgenff.mol2 ──────────────────────────────────────────────────
out_mol2 = os.path.join(SCRIPT_DIR, "tsa_cgenff.mol2")

lines_out = [
    "@<TRIPOS>MOLECULE",
    "TSA",
    f" {len(atoms)} {len(bonds)} 0 0 0",
    "SMALL",
    "GASTEIGER",
    "",
    "@<TRIPOS>ATOM",
]
for a in atoms:
    # Force consistent residue name TSA throughout
    lines_out.append(
        f"{a['idx']:>7}  {a['name']:<8}{a['x']:>10.4f}{a['y']:>10.4f}{a['z']:>10.4f}"
        f" {a['type']:<8} 1  TSA      {a['q']}"
    )
lines_out.append("@<TRIPOS>BOND")
for b in bonds:
    lines_out.append(f"{b['idx']:>6}{b['a1']:>6}{b['a2']:>6} {b['type']}")

with open(out_mol2, 'w') as f:
    f.write('\n'.join(lines_out) + '\n')

print(f"\nWritten: {out_mol2}")
print(f"  Total atoms: {len(atoms)}  ({sum(1 for a in atoms if a['type'].startswith('C'))} C, "
      f"{sum(1 for a in atoms if a['type'].startswith('O'))} O, "
      f"{sum(1 for a in atoms if a['type'].startswith('H'))} H)")
print(f"  Total bonds: {len(bonds)}")
print(f"\nNext steps:")
print(f"  1. Submit {out_mol2} to paramchem.org → save as tsa.str")
print(f"  2. chain_B_tsa.pdb is at: {out_pdb}")
