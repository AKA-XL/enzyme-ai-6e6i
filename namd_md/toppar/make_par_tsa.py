#!/usr/bin/env python3
"""
Build par_tsa.prm by appending the TSA-specific ANGLES, DIHEDRALS, IMPROPERS
from tsa.str onto the par_all36_cgenff.prm base.

Why not just load tsa.str directly in NAMD:
  NAMD reads .str files only via the 'parameters' keyword if they contain
  raw BONDS/ANGLES/... sections. The 'read param card flex append' / END
  wrappers in tsa.str confuse NAMD's parameter reader. The safe approach is
  to extract the parameter block and append it to the base CGenFF .prm.

Usage: python3 make_par_tsa.py
"""
import os, re

TOPPAR = os.path.dirname(os.path.abspath(__file__))
CGENFF = os.path.join(TOPPAR, "par_all36_cgenff.prm")
TSA_STR = os.path.join(TOPPAR, "tsa_hvs", "tsa.str")
OUT    = os.path.join(TOPPAR, "par_tsa.prm")

# ── 1. Extract parameter block from tsa.str (line-by-line) ───────────────────
# tsa.str has two blocks: 'read rtf card append...END' and 'read param card...END'
# We want BONDS/ANGLES/DIHEDRALS/IMPROPERS from the parameter block only.

param_lines = []
in_param_block = False
with open(TSA_STR) as f:
    for line in f:
        stripped = line.strip()
        if re.match(r'read\s+param\s+card', stripped, re.IGNORECASE):
            in_param_block = True
            continue
        if in_param_block:
            if stripped in ('END', 'RETURN'):
                break
            param_lines.append(line.rstrip())

tsa_params = '\n'.join(param_lines).strip()
print(f"Extracted TSA parameters ({len(param_lines)} lines)")
if not param_lines:
    print("ERROR: Could not find 'read param card' block in tsa.str")
    raise SystemExit(1)

# ── 2. Append to CGenFF base ──────────────────────────────────────────────────
with open(CGENFF) as f:
    cgenff_txt = f.read()

# Remove END/RETURN from base file so we can append
cgenff_body = cgenff_txt.rstrip()
if cgenff_body.endswith('RETURN'):
    cgenff_body = cgenff_body[:-6].rstrip()
if cgenff_body.endswith('END'):
    cgenff_body = cgenff_body[:-3].rstrip()

out_txt = (
    cgenff_body + "\n\n"
    "! ────────────────────────────────────────────────────────────────────────\n"
    "! TSA-specific parameters (from CGenFF paramchem.org, appended below)\n"
    "! All penalties <= 21 — acceptable analogy quality\n"
    "! ────────────────────────────────────────────────────────────────────────\n\n"
    + tsa_params + "\n\nEND\nRETURN\n"
)

with open(OUT, 'w') as f:
    f.write(out_txt)

print(f"Written: {OUT}")
print(f"  CGenFF base: {len(cgenff_txt.splitlines())} lines")
print(f"  + TSA params: {len(tsa_params.splitlines())} lines")
print(f"  = par_tsa.prm: {len(out_txt.splitlines())} lines")
