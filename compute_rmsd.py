#!/usr/bin/env python3
import numpy as np
from pathlib import Path

REF_PDB  = Path('/mnt/d/RFdiffusion2/pipeline_outputs/6E6I_chainC_final_clean.pdb')
PRED_DIR = Path('/mnt/d/RFdiffusion2/pipeline_outputs/esm_fold_predictions_T100')

# Guidepost pairs: (design_chain, design_resnum) <-> (ref_chain, ref_resnum)
# Derived element-wise from TRB con_hal_pdb_idx / con_ref_pdb_idx
MAP = {
    'd0': [
        (('A',10),('C',6)),   (('A',36),('C',8)),   (('A',69),('C',72)),
        (('A',141),('C',179)),(('A',62),('C',190)),  (('A',188),('C',223)),
        (('A',11),('C',282)), (('A',214),('C',285)), (('A',215),('C',286)),
    ],
    'd1': [
        (('A',55),('C',6)),   (('A',236),('C',8)),  (('A',122),('C',72)),
        (('A',28),('C',179)), (('A',226),('C',190)), (('A',58),('C',223)),
        (('A',21),('C',282)), (('A',82),('C',285)),  (('A',83),('C',286)),
    ],
}

def parse_ca(pdb_path):
    coords = {}
    for line in Path(pdb_path).read_text().splitlines():
        if (line.startswith('ATOM') or line.startswith('HETATM')) and line[12:16].strip() == 'CA':
            ch  = line[21]
            res = int(line[22:26])
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            coords[(ch, res)] = xyz
    return coords

def kabsch_rmsd(P, Q):
    p0, q0 = P.mean(0), Q.mean(0)
    P_, Q_ = P - p0, Q - q0
    H = P_.T @ Q_
    U, S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    diff = (P_ @ R.T) - Q_
    return float(np.sqrt((diff**2).sum() / len(P)))

ref_coords = parse_ca(REF_PDB)

results = []
for pdb in sorted(PRED_DIR.glob('6E6I_T100_*.pdb')):
    seq_id   = pdb.stem
    scaffold = 'd0' if '_d0_' in seq_id else 'd1'
    pairs    = MAP[scaffold]

    pred_coords = parse_ca(pdb)
    design_pts, ref_pts, missing = [], [], []
    for (dc, dr), (rc, rr) in pairs:
        if (dc, dr) in pred_coords and (rc, rr) in ref_coords:
            design_pts.append(pred_coords[(dc, dr)])
            ref_pts.append(ref_coords[(rc, rr)])
        else:
            missing.append('%s%d' % (dc, dr))

    if len(design_pts) < 4:
        results.append((seq_id, float('nan'), 'missing: ' + ','.join(missing)))
        continue

    rmsd = kabsch_rmsd(np.array(design_pts), np.array(ref_pts))
    results.append((seq_id, rmsd, 'n=%d' % len(design_pts)))

print('Active-site Ca RMSD after Kabsch superposition on 9 catalytic residues')
print('Reference: 6E6I_chainC_final_clean.pdb\n')
print('%-24s  %10s  %s' % ('Seq ID', 'RMSD (A)', 'note'))
print('-' * 52)
for seq_id, rmsd, note in sorted(results, key=lambda x: x[1]):
    flag = '  <-- PASS' if rmsd < 2.0 else ''
    print('%-24s  %10.2f  %s%s' % (seq_id, rmsd, note, flag))
