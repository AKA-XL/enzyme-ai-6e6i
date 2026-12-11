#!/usr/bin/env python3
"""
06_prepare_keto_tsa.py

Convert tsa_raw.mol2 (gem-diol TSA, 31 atoms) to tsa_keto_raw.mol2 (keto TSA, 28 atoms)
by removing the gem-diol second OH and converting the remaining C-OH to C=O.

Changes relative to tsa_raw.mol2:
  Remove atom 12 (O12, second gem-diol OH oxygen)
  Remove atom 25 (H  on O11 — O11 becomes C=O, so its H is removed)
  Remove atom 26 (H  on O12)
  Atom 10  C.3 → C.2  (keto carbon, sp2)
  Atom 11  O.3 → O.2  (keto oxygen, sp2)
  Bond 10–11: 1 → 2   (C–O single → C=O double)
"""

import os

INPUT  = '/global/home/hpc4763/RFdiffusion2/namd_md/toppar/tsa_hvs/tsa_raw.mol2'
OUTPUT = '/global/home/hpc4763/RFdiffusion2/namd_md/toppar/tsa_keto/tsa_keto_raw.mol2'

REMOVE_ATOMS = {12, 25, 26}
MODIFY_ATOM_TYPES = {10: 'C.2', 11: 'O.2'}
MODIFY_BOND_TYPE  = {(10, 11): '2'}   # keyed by (min,max) atom pair

# ── parse mol2 ─────────────────────────────────────────────────────────────────
def parse_mol2(path):
    sections = {}
    current = None
    with open(path) as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('@<TRIPOS>'):
                current = line[9:]
                sections[current] = []
            elif current is not None:
                sections[current].append(line)
    return sections

secs = parse_mol2(INPUT)

# ── atoms ──────────────────────────────────────────────────────────────────────
atoms = []
for line in secs.get('ATOM', []):
    if not line.strip():
        continue
    p = line.split()
    atoms.append({
        'id':   int(p[0]),
        'name': p[1],
        'x': p[2], 'y': p[3], 'z': p[4],
        'type': p[5],
        'subst_id': p[6],
        'subst_name': p[7],
        'charge': p[8] if len(p) > 8 else '0.0000',
    })

# Apply type modifications before filtering
for a in atoms:
    if a['id'] in MODIFY_ATOM_TYPES:
        a['type'] = MODIFY_ATOM_TYPES[a['id']]

kept_atoms = [a for a in atoms if a['id'] not in REMOVE_ATOMS]

# Build old→new atom id map
old2new = {a['id']: i + 1 for i, a in enumerate(kept_atoms)}

# ── bonds ──────────────────────────────────────────────────────────────────────
bonds = []
for line in secs.get('BOND', []):
    if not line.strip():
        continue
    p = line.split()
    bonds.append({'id': int(p[0]), 'a1': int(p[1]), 'a2': int(p[2]), 'type': p[3]})

kept_bonds = []
for b in bonds:
    if b['a1'] in REMOVE_ATOMS or b['a2'] in REMOVE_ATOMS:
        continue
    pair = (min(b['a1'], b['a2']), max(b['a1'], b['a2']))
    if pair in MODIFY_BOND_TYPE:
        b = dict(b)
        b['type'] = MODIFY_BOND_TYPE[pair]
    kept_bonds.append(b)

# ── write output mol2 ──────────────────────────────────────────────────────────
n_atoms = len(kept_atoms)
n_bonds = len(kept_bonds)

with open(OUTPUT, 'w') as f:
    f.write('@<TRIPOS>MOLECULE\n')
    f.write('*****\n')
    f.write(f' {n_atoms} {n_bonds} 0 0 0\n')
    f.write('SMALL\n')
    f.write('GASTEIGER\n\n')

    f.write('@<TRIPOS>ATOM\n')
    for a in kept_atoms:
        new_id = old2new[a['id']]
        f.write(f"{'':>6}{new_id} {a['name']:<4}     "
                f"{a['x']:>10} {a['y']:>10} {a['z']:>10} "
                f"{a['type']:<8} {a['subst_id']} "
                f" {a['subst_name']:<6}   {a['charge']}\n")

    f.write('@<TRIPOS>UNITY_ATOM_ATTR\n')
    f.write('1 1\n')
    f.write('charge -1\n')

    f.write('@<TRIPOS>BOND\n')
    for i, b in enumerate(kept_bonds, start=1):
        f.write(f"{'':>5}{i} {'':>4}{old2new[b['a1']]} {'':>4}{old2new[b['a2']]} "
                f"  {b['type']}\n")

print(f"Written: {OUTPUT}")
print(f"  Atoms: {n_atoms} (was 31, removed {31 - n_atoms})")
print(f"  Bonds: {n_bonds} (was 31, removed {31 - n_bonds})")

# Verify the keto C=O bond
for b in kept_bonds:
    a1 = old2new.get(10)
    a2 = old2new.get(11)
    if (old2new[b['a1']] == a1 and old2new[b['a2']] == a2) or \
       (old2new[b['a1']] == a2 and old2new[b['a2']] == a1):
        print(f"  C=O bond: atoms {a1}-{a2}  type={b['type']}  (should be 2)")
