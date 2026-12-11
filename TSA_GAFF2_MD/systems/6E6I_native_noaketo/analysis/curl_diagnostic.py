#!/usr/bin/env python3
"""
curl_diagnostic.py — the actual readout of the no-aketo control experiment.

Question: does native's productive NAC geometry depend on the zn_tsa_aketo
restraint (k=50, r0=2.5 A)? If the restraint is what holds the alpha-keto
oxygen out of the way, then removing it should make native "curl" the way
cp_d1_s3 does: Zn-O2 drifting to ~5 A, O2 folding to ~3.7 A from C6 and
entering the 77-137 deg attack cone, displacing apical water.

Reference values measured from rep1 of the existing runs:
                      Zn-O2    O2-C6   angle O2-C6-O3   waters in cone   bite O-O2
  native (restrained)  3.02     5.38        94.6              2.13          2.61
  cp_d1_s3 (free)      5.32     3.73        83.0              0.80          3.55

Run with no arguments to analyse all three systems side by side.
"""
import numpy as np, MDAnalysis as mda, os, sys, warnings
warnings.filterwarnings('ignore')

SYSTEMS = [
    ('native_restrained', '/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_native/system.prmtop',
     '/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/6E6I_native', 5172),
    ('native_NOaketo',    '/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_native/system.prmtop',
     '/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/6E6I_native_noaketo', 5172),
    ('cp_d1_s3',          '/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_cp_d1_s3_keto/system.prmtop',
     '/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/cp_d1_s3_keto', 3695),
]
STRIDE = 10
CONE_LO, CONE_HI = 77.0, 137.0

def ang(a, b, c):
    v1, v2 = a - b, c - b
    return np.degrees(np.arccos(np.clip(
        np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12), -1, 1)))

hdr = (f"{'system':20s} {'rep':>3s} {'Zn-O2':>7s} {'O2-C6':>7s} {'ang O2-C6-O3':>13s} "
       f"{'bite O-O2':>10s} {'wat in cone':>11s} {'O2 in cone':>11s}")
print(hdr); print('-' * len(hdr))

for name, top, base, coo_serial in SYSTEMS:
    for rep in (1, 2, 3):
        dcds = [f'{base}/rep{rep}/prod.dcd']
        ext = f'{base}/rep{rep}/prod_ext.dcd'
        if os.path.exists(ext): dcds.append(ext)
        if not os.path.exists(dcds[0]):
            print(f"{name:20s} {rep:3d}   (no prod.dcd yet)"); continue
        u = mda.Universe(top, *dcds)
        C6 = u.select_atoms('resname TSA and name C6')[0]
        O3 = u.select_atoms('resname TSA and name O3')[0]
        O2 = u.select_atoms('resname TSA and name O2')[0]
        O  = u.select_atoms(f'bynum {coo_serial}')[0]
        ZN = u.select_atoms('resname ZN')[0]
        wat = u.select_atoms('resname WAT and name O')
        n0 = int(np.ceil(len(u.trajectory) * 0.10))
        zo2, o2c6, o2a, bite, ncone, o2in, nf = [], [], [], [], 0, 0, 0
        for ts in u.trajectory[n0::STRIDE]:
            zo2.append(np.linalg.norm(O2.position - ZN.position))
            o2c6.append(np.linalg.norm(O2.position - C6.position))
            a = ang(O2.position, C6.position, O3.position); o2a.append(a)
            bite.append(np.linalg.norm(O.position - O2.position))
            if CONE_LO <= a <= CONE_HI and np.linalg.norm(O2.position - C6.position) < 5.0:
                o2in += 1
            d = np.linalg.norm(wat.positions - C6.position, axis=1)
            for i in np.where(d < 5.0)[0]:
                if CONE_LO <= ang(wat.positions[i], C6.position, O3.position) <= CONE_HI:
                    ncone += 1
            nf += 1
        print(f"{name:20s} {rep:3d} {np.mean(zo2):7.2f} {np.mean(o2c6):7.2f} {np.mean(o2a):13.1f} "
              f"{np.mean(bite):10.2f} {ncone/nf:11.2f} {100*o2in/nf:10.0f}%")

print("\nInterpretation: if native_NOaketo lands near the cp_d1_s3 row (Zn-O2 ~5 A,")
print("O2-C6 ~3.7 A, waters in cone <1), the 2.8% native benchmark was restraint-generated")
print("and the native-vs-design f_NAC comparison must be rebuilt on a matched restraint set.")
