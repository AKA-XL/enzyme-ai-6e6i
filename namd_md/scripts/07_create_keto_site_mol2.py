#!/usr/bin/env python3
"""
07_create_keto_site_mol2.py

Merge binding-site coordinates (from tsa_gaff2_site.mol2, minus the gem-diol atoms)
with GAFF2 atom types and AM1-BCC charges (from antechamber output tsa_keto_gaff2.mol2)
to produce tsa_keto_site.mol2.

Atom correspondence (antechamber keto output atom N → original site mol2 atom):
  N = 1–11  → site mol2 atoms 1–11  (no shift)
  N = 12–23 → site mol2 atoms 13–24 (skip atom 12 = O4, gem-diol OH)
  N = 24–28 → site mol2 atoms 27–31 (skip atoms 25=H6, 26=H7)
"""

KETO_GAFF2   = '/global/home/hpc4763/RFdiffusion2/namd_md/toppar/tsa_keto/tsa_keto_gaff2.mol2'
SITE_GEMDIOL = '/global/home/hpc4763/RFdiffusion2/namd_md/toppar/tsa_gaff2/tsa_gaff2_site.mol2'
OUTPUT       = '/global/home/hpc4763/RFdiffusion2/namd_md/toppar/tsa_keto/tsa_keto_site.mol2'

# Atoms kept from the gem-diol site mol2, in order (1-indexed)
KEPT_ORIG = list(range(1, 12)) + list(range(13, 25)) + list(range(27, 32))

def parse_mol2_atoms(path):
    atoms = []
    in_atom = False
    with open(path) as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('@<TRIPOS>ATOM'):
                in_atom = True
                continue
            if line.startswith('@<TRIPOS>') and in_atom:
                break
            if in_atom and line.strip():
                p = line.split()
                atoms.append({
                    'id':    int(p[0]),
                    'name':  p[1],
                    'x':     p[2], 'y': p[3], 'z': p[4],
                    'type':  p[5],
                    'subst_id':   p[6],
                    'subst_name': p[7],
                    'charge': p[8] if len(p) > 8 else '0.0000',
                })
    return atoms

def parse_mol2_bonds(path):
    bonds = []
    in_bond = False
    with open(path) as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('@<TRIPOS>BOND'):
                in_bond = True
                continue
            if line.startswith('@<TRIPOS>') and in_bond:
                break
            if in_bond and line.strip():
                p = line.split()
                bonds.append({'id': int(p[0]), 'a1': int(p[1]),
                               'a2': int(p[2]), 'type': p[3]})
    return bonds

# Load antechamber keto output (types + charges)
keto_atoms = parse_mol2_atoms(KETO_GAFF2)
keto_bonds = parse_mol2_bonds(KETO_GAFF2)

# Load gem-diol site mol2 (binding-site coordinates)
site_atoms = parse_mol2_atoms(SITE_GEMDIOL)
# Build index by original atom id
site_by_id = {a['id']: a for a in site_atoms}

assert len(keto_atoms) == len(KEPT_ORIG), \
    f"Atom count mismatch: keto={len(keto_atoms)}, expected={len(KEPT_ORIG)}"

# Build merged atom list: coords from site mol2, type+charge from keto gaff2
merged_atoms = []
for i, keto_a in enumerate(keto_atoms):
    orig_id = KEPT_ORIG[i]
    site_a  = site_by_id[orig_id]
    merged_atoms.append({
        'id':         i + 1,
        'name':       keto_a['name'],
        'x':          site_a['x'],
        'y':          site_a['y'],
        'z':          site_a['z'],
        'type':       keto_a['type'],
        'subst_id':   '1',
        'subst_name': 'TSA',
        'charge':     keto_a['charge'],
    })

n_atoms = len(merged_atoms)
n_bonds = len(keto_bonds)

with open(OUTPUT, 'w') as f:
    f.write('@<TRIPOS>MOLECULE\n')
    f.write('TSA\n')
    f.write(f'   {n_atoms}    {n_bonds}     1     0     0\n')
    f.write('SMALL\n')
    f.write('bcc\n\n\n')

    f.write('@<TRIPOS>ATOM\n')
    for a in merged_atoms:
        f.write(f"      {a['id']} {a['name']:<10} "
                f"{float(a['x']):>10.4f} {float(a['y']):>10.4f} {float(a['z']):>10.4f} "
                f"{a['type']:<8} {a['subst_id']}    {a['subst_name']}    "
                f" {float(a['charge']):>10.6f}\n")

    f.write('@<TRIPOS>BOND\n')
    for b in keto_bonds:
        f.write(f"     {b['id']}     {b['a1']}     {b['a2']} {b['type']:<4}\n")

    f.write('@<TRIPOS>SUBSTRUCTURE\n')
    f.write('     1 TSA         1 TEMP              0 ****  ****    0 ROOT\n')

print(f"Written: {OUTPUT}")
print(f"  {n_atoms} atoms, {n_bonds} bonds")
print("\nFirst 12 atoms (types + site coords):")
for a in merged_atoms[:12]:
    print(f"  {a['id']:>3} {a['name']:<6} type={a['type']:<8} "
          f"x={float(a['x']):7.3f} y={float(a['y']):7.3f} z={float(a['z']):7.3f} "
          f"q={float(a['charge']):+.4f}")
