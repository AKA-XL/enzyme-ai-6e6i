#!/usr/bin/env python3
"""
Generate a Grid Parameter File (GPF) for the 6E6I Chain C AD4Zn receptor
and run autogrid4 to produce grid maps for Vina --scoring ad4 docking.

Grid box: centred on Zn2+ at (60.819, 82.950, -29.158), 24x24x24 Å (same
as existing Vina runs, now in 6E6I crystal frame rather than 5VN5).

Atom types in GPF must cover all ligand (HVS) atom types:
  C, A (aromatic C), OA, HD, Zn, Zd
  + electrostatics (e) and desolvation (d) maps always required.

Usage:
    python make_gpf_and_run_autogrid.py
"""

import subprocess
from pathlib import Path

REPO     = Path(__file__).parent
AUTOGRID = Path("/global/home/hpc4763/bin/autogrid_install/bin/autogrid4")
PARAMDAT = REPO / "AD4.1_bound_Zd.dat"
RECEPTOR = REPO / "6E6I_chainC_AD4Zn.pdbqt"
GPF_OUT  = REPO / "receptor_ad4zn.gpf"
GLG_OUT  = REPO / "receptor_ad4zn.glg"

# Box centred on Zn2+ in 6E6I chain C frame
ZN_CENTER = (60.819, 82.950, -29.158)
BOX_POINTS = 40          # 40 pts × 0.6 Å spacing = 24 Å per side
SPACING    = 0.600        # Å

# HVS ligand atom types (read from 6E6I HVS atoms)
# C, OA, OD (carboxylate O with formal charge), HD, A (aromatic C if any)
# Also include Zd map so dummy atoms score the ligand OA atoms
LIGAND_TYPES = ["C", "A", "OA", "HD", "Zd"]

cx, cy, cz = ZN_CENTER

gpf_lines = [
    f"npts {BOX_POINTS} {BOX_POINTS} {BOX_POINTS}",
    f"parameter_file {PARAMDAT}",
    "gridfld receptor_ad4zn.maps.fld",
    "spacing 0.600",
    f"receptor_types C A N NA OA SA HD Zn Zd",
    f"ligand_types {' '.join(LIGAND_TYPES)}",
    f"receptor {RECEPTOR}",
    f"gridcenter {cx:.3f} {cy:.3f} {cz:.3f}",
    "smooth 0.5",
]
# Map for each ligand type + electrostatics + desolvation
for ltype in LIGAND_TYPES:
    gpf_lines.append(f"map receptor_ad4zn.{ltype}.map")
gpf_lines += [
    "elecmap receptor_ad4zn.e.map",
    "dsolvmap receptor_ad4zn.d.map",
    "dielectric -0.1465",
]

GPF_OUT.write_text("\n".join(gpf_lines) + "\n")
print(f"Written: {GPF_OUT}")
print("\nGPF contents:")
print(GPF_OUT.read_text())

# Run autogrid4
print(f"\nRunning: {AUTOGRID} -p {GPF_OUT} -l {GLG_OUT}")
result = subprocess.run(
    [str(AUTOGRID), "-p", str(GPF_OUT), "-l", str(GLG_OUT)],
    cwd=str(REPO),
    capture_output=True, text=True
)
print(result.stdout[-1000:] if result.stdout else "")
print(result.stderr[-500:] if result.stderr else "")

if result.returncode == 0:
    maps = list(REPO.glob("receptor_ad4zn.*.map"))
    print(f"\nSuccess! {len(maps)} map files generated:")
    for m in sorted(maps):
        print(f"  {m.name}  ({m.stat().st_size//1024} KB)")
else:
    print(f"\nautogrid4 exited with code {result.returncode}")
    print("Check:", GLG_OUT)
