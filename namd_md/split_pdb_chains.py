#!/usr/bin/env python3
"""
Split input.pdb (chains A/B/C) into chain-specific files for psfgen.
Also renames chain-B HVS atoms from Chai-1 convention to 6E6I/mol2 convention.

Usage: python3 split_pdb_chains.py <input.pdb> <out_dir>
Writes: <out_dir>/chain_A.pdb, chain_B.pdb, chain_C.pdb, zn_coord.txt
"""

import sys, os

# Chai-1 HVS atom names  →  6E6I/mol2/hvs.str atom names
# Mapping: Nth C in Chai-1 sequential → Nth C in mol2-sequential (skipping O positions)
# mol2 C ordering: C01,C02,C03,C04,C06,C09,C10,C12,C13,C14,C15,C16,C17
# mol2 O ordering: O05,O07,O08,O11
HVS_ATOM_MAP = {
    'C1_1': 'C01', 'C2_1': 'C02', 'C3_1': 'C03', 'C4_1': 'C04',
    'C5_1': 'C06', 'C6_1': 'C09', 'C7_1': 'C10', 'C8_1': 'C12',
    'C9_1': 'C13', 'C10_': 'C14', 'C11_': 'C15', 'C12_': 'C16', 'C13_': 'C17',
    'O1_1': 'O05', 'O2_1': 'O07', 'O3_1': 'O08', 'O4_1': 'O11',
}

def main():
    if len(sys.argv) < 3:
        print(f"Usage: {sys.argv[0]} input.pdb out_dir")
        sys.exit(1)

    src   = sys.argv[1]
    sdir  = sys.argv[2]
    os.makedirs(sdir, exist_ok=True)

    chains = {'A': [], 'B': [], 'C': []}
    with open(src) as f:
        for line in f:
            rec = line[:6].strip()
            if rec in ("ATOM", "HETATM", "TER", "END"):
                ch = line[21] if len(line) > 21 else ' '
                if ch == 'B' and rec == 'HETATM':
                    pdb_name = line[12:16].strip()
                    new_name = HVS_ATOM_MAP.get(pdb_name, pdb_name)
                    padded = f" {new_name:<3s}" if len(new_name) < 4 else new_name[:4]
                    line = line[:12] + padded + line[16:]
                if ch in chains:
                    chains[ch].append(line)

    for ch, lines in chains.items():
        out = os.path.join(sdir, f"chain_{ch}.pdb")
        with open(out, 'w') as f:
            f.writelines(lines)
            if not lines or not lines[-1].startswith("END"):
                f.write("END\n")
        heavy = sum(1 for l in lines if l[:6].strip() in ('ATOM', 'HETATM'))
        print(f"  chain_{ch}.pdb: {heavy} heavy atoms")

    # Write ZN coordinates to zn_coord.txt for Tcl to read
    zn_lines = [l for l in chains['C'] if l[:6].strip() == 'HETATM' and l[12:16].strip() == 'ZN']
    zn_out = os.path.join(sdir, "zn_coord.txt")
    if zn_lines:
        parts = zn_lines[0].split()
        # PDB fields 7/8/9 (1-indexed) are X/Y/Z
        x, y, z = parts[6], parts[7], parts[8]
        with open(zn_out, 'w') as f:
            f.write(f"{x} {y} {z}\n")
        print(f"  ZN coords: {x} {y} {z}")
    else:
        print("  WARNING: no ZN atom found in chain C")
        open(zn_out, 'w').write("0.0 0.0 0.0\n")

if __name__ == "__main__":
    main()
