#!/usr/bin/env python3
"""
07b_fix_keto_site_geometry.py

Fix tsa_keto_site.mol2: correct H-atom coordinates and C6=O3 sp2 geometry.

Problem: 07_create_keto_site_mol2.py mapped H coordinates by index from the
gem-diol site mol2 (31 atoms), but antechamber reordered H atoms in the keto
mol2 (28 atoms). Every H atom has the wrong coordinate.

Fix (local-rotation approach):
  1. Keep heavy atoms 1-17 from the existing site mol2 (correct binding-site coords).
  2. For each H atom, find its bonded heavy atom j and j's heavy neighbors.
  3. Use Kabsch on j's LOCAL heavy-neighbor vectors (vac → site) to get local Rj.
  4. Place H: H_site = j_site + Rj @ (H_vac - j_vac)
  5. Override O3 (atom 11) with proper sp2 C=O geometry.
"""

import numpy as np

VACUUM_MOL2 = '/global/home/hpc4763/RFdiffusion2/namd_md/toppar/tsa_keto/tsa_keto_gaff2.mol2'
SITE_MOL2   = '/global/home/hpc4763/RFdiffusion2/namd_md/toppar/tsa_keto/tsa_keto_site.mol2'
OUT_MOL2    = '/global/home/hpc4763/RFdiffusion2/namd_md/toppar/tsa_keto/tsa_keto_site.mol2'

C6_IDX = 10   # 1-indexed: C6 keto carbonyl C
O3_IDX = 11   # 1-indexed: O3 keto carbonyl O
C5_IDX = 9    # bonded to C6
C7_IDX = 12   # bonded to C6
CO_BOND = 1.23  # Å, ideal sp2 C=O


# ── Mol2 parser ───────────────────────────────────────────────────────────────
def parse_mol2(path):
    atoms = {}; bonds = []; raw_lines = []; section = None
    with open(path) as f:
        for line in f:
            raw_lines.append(line)
            s = line.strip()
            if s.startswith('@<TRIPOS>ATOM'): section = 'ATOM'; continue
            if s.startswith('@<TRIPOS>BOND'): section = 'BOND'; continue
            if s.startswith('@'):             section = None;   continue
            if section == 'ATOM' and s:
                p = s.split()
                atoms[int(p[0])] = {
                    'name': p[1], 'x': float(p[2]), 'y': float(p[3]),
                    'z': float(p[4]), 'type': p[5],
                    'charge': float(p[-1]),
                    'subst': p[6] if len(p) > 6 else '1',
                    'subst_name': p[7] if len(p) > 7 else 'TSA',
                }
            if section == 'BOND' and s:
                bonds.append(s)
    return atoms, bonds, raw_lines


def pos(d, idx):
    return np.array([d[idx]['x'], d[idx]['y'], d[idx]['z']])


vac_atoms, bonds, _         = parse_mol2(VACUUM_MOL2)
site_atoms, _,    raw       = parse_mol2(SITE_MOL2)

assert len(vac_atoms) == len(site_atoms) == 28

# ── Build adjacency list from bond section ────────────────────────────────────
adj = {i: [] for i in range(1, 29)}
for b in bonds:
    p = b.split()
    a, bb = int(p[1]), int(p[2])
    adj[a].append(bb)
    adj[bb].append(a)

heavy_set = set(range(1, 18))

# ── Kabsch rotation for ≥2 point correspondences ─────────────────────────────
def kabsch_R(P, Q):
    """Rotation R that best maps rows of P to rows of Q (centered)."""
    if P.shape[0] == 0:
        return np.eye(3)
    p_mean = P.mean(0); q_mean = Q.mean(0)
    Pc = P - p_mean;    Qc = Q - q_mean
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, d])
    return Vt.T @ D @ U.T


# ── Build corrected coordinates ───────────────────────────────────────────────
new_pos = {}

# Heavy atoms: keep site coordinates exactly
for i in heavy_set:
    new_pos[i] = pos(site_atoms, i)

# H atoms: local rotation at bonded carbon using 1-hop AND 2-hop heavy neighbors
# (2-hop neighbors are essential for methyl groups where the only 1-hop
# neighbor is a single carbon — without them the rotation is underdetermined
# around the C–C axis, producing H-H clashes on adjacent groups)
for i in range(18, 29):
    heavy_nbrs_of_i = [n for n in adj[i] if n in heavy_set]
    if not heavy_nbrs_of_i:
        print(f"WARNING: H atom {i} has no bonded heavy atom")
        new_pos[i] = pos(vac_atoms, i)
        continue
    j = heavy_nbrs_of_i[0]

    # 1-hop heavy neighbors of j
    h1 = [n for n in adj[j] if n in heavy_set]
    # 2-hop heavy neighbors (neighbors of h1, excluding j itself)
    h2 = [n for k in h1 for n in adj[k] if n in heavy_set and n != j and n not in h1]

    ref_atoms = list(dict.fromkeys(h1 + h2))   # unique, preserve order

    if ref_atoms:
        P = np.array([pos(vac_atoms, k)  - pos(vac_atoms, j)  for k in ref_atoms])
        Q = np.array([pos(site_atoms, k) - pos(site_atoms, j) for k in ref_atoms])
        R_j = kabsch_R(P, Q)
    else:
        R_j = np.eye(3)

    h_vac_vec = pos(vac_atoms, i) - pos(vac_atoms, j)
    new_pos[i] = pos(site_atoms, j) + R_j @ h_vac_vec


# ── Fix C6=O3 sp2 geometry ────────────────────────────────────────────────────
c5 = new_pos[C5_IDX]; c6 = new_pos[C6_IDX]; c7 = new_pos[C7_IDX]
v1 = (c5 - c6) / np.linalg.norm(c5 - c6)
v2 = (c7 - c6) / np.linalg.norm(c7 - c6)
bisector = v1 + v2
bisector /= np.linalg.norm(bisector)
o3_new = c6 - bisector * CO_BOND

def angle_deg(a, b, c):
    v1 = a - b; v2 = c - b
    return np.degrees(np.arccos(np.clip(
        np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)), -1, 1)))

print(f"C5-C6-O3: {angle_deg(c5, c6, o3_new):.1f}°  (ideal ~120°)")
print(f"C7-C6-O3: {angle_deg(c7, c6, o3_new):.1f}°  (ideal ~120°)")
print(f"C6=O3:    {np.linalg.norm(o3_new - c6):.3f} Å  (ideal {CO_BOND})")
new_pos[O3_IDX] = o3_new


# ── Check C-H bond lengths ────────────────────────────────────────────────────
print("\nC–H bond lengths after local rotation:")
bonded_set = set()
for b in bonds:
    p = b.split(); bonded_set.add((min(int(p[1]),int(p[2])), max(int(p[1]),int(p[2]))))

for i in range(18, 29):
    for j in adj[i]:
        if j in heavy_set:
            d = np.linalg.norm(new_pos[i] - new_pos[j])
            name_h = vac_atoms[i]['name']; name_c = vac_atoms[j]['name']
            flag = "  ← WARN" if d > 1.5 or d < 0.9 else ""
            print(f"  {name_c}–{name_h}: {d:.3f} Å{flag}")


# ── Verify no severe non-bonded clashes ───────────────────────────────────────
idxs = sorted(new_pos.keys())
clashes = []
for ii in range(len(idxs)):
    for jj in range(ii+1, len(idxs)):
        a, b = idxs[ii], idxs[jj]
        if (min(a,b), max(a,b)) in bonded_set: continue
        d = np.linalg.norm(new_pos[a] - new_pos[b])
        if d < 1.5:
            clashes.append((a, vac_atoms[a]['name'], b, vac_atoms[b]['name'], d))

if clashes:
    print(f"\nRemaining close contacts < 1.5 Å:")
    for c in clashes:
        print(f"  {c[0]}({c[1]}) – {c[2]}({c[3]}): {c[4]:.3f} Å")
else:
    print(f"\nNo close contacts < 1.5 Å remaining. ✓")


# ── Write corrected mol2 ──────────────────────────────────────────────────────
out_lines = []
section = None

for line in raw:
    s = line.strip()
    if s.startswith('@<TRIPOS>ATOM'): section = 'ATOM'; out_lines.append(line); continue
    if s.startswith('@<TRIPOS>BOND'): section = 'BOND'; out_lines.append(line); continue
    if s.startswith('@'):             section = None;   out_lines.append(line); continue

    if section == 'ATOM' and s:
        p = s.split()
        idx = int(p[0])
        a = site_atoms[idx]
        np_ = new_pos[idx]
        new_line = (f"{idx:7d} {a['name']:<8s}"
                    f"{np_[0]:10.4f} {np_[1]:10.4f} {np_[2]:10.4f} "
                    f"{a['type']:<8s} {a['subst']:<4s} {a['subst_name']:<8s}"
                    f"{a['charge']:10.4f}\n")
        out_lines.append(new_line)
    else:
        out_lines.append(line)

with open(OUT_MOL2, 'w') as f:
    f.writelines(out_lines)

print(f"\nWritten: {OUT_MOL2}")
