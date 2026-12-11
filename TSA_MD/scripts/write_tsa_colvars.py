#!/usr/bin/env python3
"""
Generate colvars configuration for a TSA MD system.

TSA atom names (HVS-consistent, from build_tsa_from_hvs.py):
  O05  — α-keto arm oxygen (coordinates Zn, same position as HVS O05)
  O07  — carboxylate arm oxygen (coordinates Zn, same as HVS O07)
  O11  — gem-diol OH-1 (was HVS keto C=O, now C-OH sp3)
  O12  — gem-diol OH-2 (new oxygen, added at C10 tetrahedral position)

Zn–bidentate restraints: Zn→O05 at 2.1 Å, Zn→O07 at 2.1 Å (k=20 kcal/mol/Å²)
TSA RMSD colvar: heavy-atom RMSD relative to initial pose (monitoring only)

Usage: python3 write_tsa_colvars.py <design_name>
  e.g.: python3 write_tsa_colvars.py T100_d0_s3
"""
import sys, os, re

NAMD_MD = "/global/home/hpc4763/RFdiffusion2/namd_md"

DESIGN  = sys.argv[1]
SYSDIR  = f"{NAMD_MD}/systems/6E6I_{DESIGN}_tsa"
OUT_COL = f"{SYSDIR}/tsa_colvars.conf"

PSF = f"{SYSDIR}/ionized.psf"

if not os.path.exists(PSF):
    print(f"ERROR: {PSF} not found. Run build_tsa_system.tcl first.")
    sys.exit(1)

# ── Parse PSF for atom numbers ────────────────────────────────────────────────
def parse_psf_atoms(psf_path):
    """Return dict: (segname, resnum, name) → psf_atom_index (1-based)."""
    atoms = {}
    in_atoms = False
    idx = 0
    with open(psf_path) as f:
        for line in f:
            if '!NATOM' in line:
                in_atoms = True; continue
            if in_atoms:
                if line.strip() == '' or '!' in line:
                    if idx > 0: break
                    continue
                parts = line.split()
                if len(parts) < 5: continue
                try:
                    atoms[(parts[1], parts[2], parts[4])] = int(parts[0])
                    idx += 1
                except (ValueError, IndexError):
                    continue
    return atoms

print(f"Parsing PSF: {PSF}")
atoms = parse_psf_atoms(PSF)

def find_atom(seg, name_pattern):
    for (s, r, n), idx in atoms.items():
        if s == seg and re.fullmatch(name_pattern, n):
            return idx, r
    return None, None

# Zn atom
zn_idx, _ = find_atom('ZNS', 'ZN')
if not zn_idx:
    print("ERROR: ZN atom not found in PSF segment ZNS")
    sys.exit(1)

# TSA bidentate oxygens (HVS-consistent names)
O05_idx, _ = find_atom('TSA', 'O05')   # α-keto arm (same position as HVS O05)
O07_idx, _ = find_atom('TSA', 'O07')   # carboxylate arm (same as HVS O07)
O08_idx, _ = find_atom('TSA', 'O08')   # carboxylate arm alt (HVS O08, if present)
O11_idx, _ = find_atom('TSA', 'O11')   # gem-diol OH-1
O12_idx, _ = find_atom('TSA', 'O12')   # gem-diol OH-2 (new)

# All TSA oxygens for verification
tsa_oxygens = [(n, i) for (s, r, n), i in atoms.items()
               if s == 'TSA' and n.startswith('O')]
tsa_oxygens.sort(key=lambda x: x[1])

print(f"\n  Zn atom number (ZNS): {zn_idx}")
print(f"  TSA O05 (α-keto arm):     {O05_idx}")
print(f"  TSA O07 (carboxylate arm): {O07_idx}")
print(f"  TSA O08 (carboxylate arm): {O08_idx}")
print(f"  TSA O11 (gem-diol OH-1):   {O11_idx}")
print(f"  TSA O12 (gem-diol OH-2):   {O12_idx}")
print(f"\n  All TSA oxygens in PSF: {tsa_oxygens}")
print(f"\n  IMPORTANT: Verify O05 and O07 (or O08) are the Zn-coordinating oxygens.")
print(f"  Check ionized.pdb: Zn–O05 and Zn–O07 should each be ~2.1–2.7 Å.\n")

# Determine carboxylate arm: prefer O07, fall back to O08
Ocoo_idx  = O07_idx if O07_idx else O08_idx
Ocoo_name = 'O07' if O07_idx else 'O08'

# Zn–His NE2 atoms (coordinating His; found from existing zn_colvars.conf)
orig_colvars = f"{NAMD_MD}/systems/6E6I_{DESIGN}/zn_colvars.conf"

# ── Generate colvars file ──────────────────────────────────────────────────────
lines = [
    "# TSA MD colvars — Zn-His + Zn-substrate bidentate + TSA RMSD",
    f"# Design: {DESIGN}",
    f"# Zn atom: ZNS ZN = atom {zn_idx}",
    f"# TSA bidentate: O05 (α-keto arm, atom {O05_idx}) + {Ocoo_name} (carboxylate arm, atom {Ocoo_idx})",
    "",
]

# Copy Zn–His restraints from original colvars
if os.path.exists(orig_colvars):
    with open(orig_colvars) as f:
        orig = f.read()
    orig_zn = re.search(r'atomNumbers\s+(\d+)', orig)
    if orig_zn and orig_zn.group(1) != str(zn_idx):
        print(f"  NOTE: Zn atom number changed {orig_zn.group(1)} → {zn_idx} in TSA system")
        # Replace old Zn atom number with new one
        orig = orig.replace(f"atomNumbers {orig_zn.group(1)}", f"atomNumbers {zn_idx}")
    lines += [
        "# ── Zn–His restraints (copied from original HVS colvars) ──────────────",
        orig.strip(),
        "",
    ]
else:
    print(f"  WARNING: {orig_colvars} not found. Write Zn–His restraints manually.")
    lines += [
        "# WARNING: original zn_colvars.conf not found.",
        "# Add Zn-His restraints here manually.",
        "",
    ]

# Zn–substrate bidentate monitoring colvars
lines += [
    "# ── Zn–TSA bidentate distance monitoring ─────────────────────────────────",
    "# These track the bidentate coordination (not restrained if colvar-only).",
    "",
]

if O05_idx:
    lines += [
        "colvar {",
        "  name Zn_TSA_Oketo",
        "  distance {",
        f"    group1 {{ atomNumbers {zn_idx} }}",
        f"    group2 {{ atomNumbers {O05_idx} }}",
        "  }",
        "}",
        "",
    ]
else:
    lines += ["# WARNING: TSA O05 (α-keto arm) not found in PSF — check atom names", ""]

if Ocoo_idx:
    lines += [
        "colvar {",
        "  name Zn_TSA_Ocoo",
        "  distance {",
        f"    group1 {{ atomNumbers {zn_idx} }}",
        f"    group2 {{ atomNumbers {Ocoo_idx} }}",
        "  }",
        "}",
        "",
    ]
else:
    lines += ["# WARNING: TSA O07/O08 (carboxylate arm) not found in PSF — check atom names", ""]

# Harmonic restraints keeping bidentate coordination
if O05_idx and Ocoo_idx:
    lines += [
        "# ── Zn–substrate bidentate restraints (k=20 kcal/mol/Ų) ───────────────",
        "harmonic {",
        "  colvars Zn_TSA_Oketo Zn_TSA_Ocoo",
        "  forceConstant 20.0",
        "  centers 2.1 2.1",
        "}",
        "",
    ]

# TSA heavy-atom RMSD colvar
tsa_heavy = sorted(
    [(n, i) for (s, r, n), i in atoms.items() if s == 'TSA' and not n.startswith('H')],
    key=lambda x: x[1]
)
tsa_atom_nums = ' '.join(str(i) for _, i in tsa_heavy)

lines += [
    "# ── TSA heavy-atom RMSD (monitoring only) ────────────────────────────────",
    "colvar {",
    "  name TSA_RMSD",
    "  rmsd {",
    f"    atoms {{ atomNumbers {tsa_atom_nums} }}",
    "    refPositionsFile ionized.pdb",
    "    refPositionsCol O",
    "    refPositionsColValue 1",
    "  }",
    "}",
    "",
]

with open(OUT_COL, 'w') as f:
    f.write('\n'.join(lines) + '\n')

print(f"Written: {OUT_COL}")
print(f"  TSA heavy atoms in RMSD colvar: {len(tsa_heavy)}")
print(f"  Atom list: {tsa_atom_nums}")
