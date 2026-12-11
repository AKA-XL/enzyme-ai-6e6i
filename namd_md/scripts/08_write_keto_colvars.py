#!/usr/bin/env python3
"""
08_write_keto_colvars.py
Write keto_colvars.conf for the ground-state (keto-TSA) system.
Only Zn–His36/141/188 NE2 harmonic distance restraints.
"""

import MDAnalysis as mda

PRMTOP  = '/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_keto/system.prmtop'
PDB     = '/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_keto/system.pdb'
OUTCONF = '/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3_keto/keto_colvars.conf'

u = mda.Universe(PRMTOP, PDB)

def serial(resname, atomname, resid=None):
    q = f'resname {resname} and name {atomname}'
    if resid is not None:
        q += f' and resid {resid}'
    sel = u.select_atoms(q)
    if len(sel) == 0:
        raise ValueError(f'Not found: {q}')
    return int(sel[0].index + 1)

zn   = serial('ZN',  'ZN')
h36  = serial('HID', 'NE2', resid=36)
h141 = serial('HID', 'NE2', resid=141)
h188 = serial('HID', 'NE2', resid=188)

print(f"Zn={zn}  His36-NE2={h36}  His141-NE2={h141}  His188-NE2={h188}")

conf = f"""\
# keto_colvars.conf — Zn–His distance restraints for keto-TSA NAC simulation
# Zn: atom {zn}  |  His36 NE2: {h36}  His141 NE2: {h141}  His188 NE2: {h188}

colvar {{
  name zn_his36
  distance {{
    group1 {{ atomNumbers {zn} }}
    group2 {{ atomNumbers {h36} }}
  }}
}}

colvar {{
  name zn_his141
  distance {{
    group1 {{ atomNumbers {zn} }}
    group2 {{ atomNumbers {h141} }}
  }}
}}

colvar {{
  name zn_his188
  distance {{
    group1 {{ atomNumbers {zn} }}
    group2 {{ atomNumbers {h188} }}
  }}
}}

harmonic {{
  colvars zn_his36 zn_his141 zn_his188
  forceConstant 20.0
  centers 2.1 2.1 2.1
}}
"""

with open(OUTCONF, 'w') as f:
    f.write(conf)

print(f"Written: {OUTCONF}")
