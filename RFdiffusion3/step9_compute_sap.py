#!/usr/bin/env python3
"""
SAP (Spatial Aggregation Propensity) for RFD3 Chai-1 predictions.
Adapted from /global/home/hpc4763/RFdiffusion2/compute_sap.py.

Same algorithm and parameters as RFD2 run:
  CUTOFF_ANG=8.0, SURFACE_RCUT=0.20, HOTSPOT_SAP=5.0
  Black & Mould (1991) hydrophobicity, normalised to Phe = 1.0
  rSASA from freesasa (Chain A only)

Outputs:
  RFdiffusion3/pipeline_outputs/sap_results.csv
"""
import csv
import sys
import numpy as np
from pathlib import Path

import freesasa
freesasa.setVerbosity(freesasa.silent)

RFD3_DIR = Path(__file__).resolve().parent
PRED_DIR = RFD3_DIR / "chai1_predictions"
OUT_DIR  = RFD3_DIR / "pipeline_outputs"
OUT_CSV  = OUT_DIR / "sap_results.csv"

HYDROPHOBICITY = {
    'ALA': 0.616, 'ARG': 0.000, 'ASN': 0.236, 'ASP': 0.028,
    'CYS': 0.680, 'GLN': 0.251, 'GLU': 0.043, 'GLY': 0.501,
    'HIS': 0.165, 'ILE': 0.943, 'LEU': 0.943, 'LYS': 0.283,
    'MET': 0.738, 'PHE': 1.000, 'PRO': 0.711, 'SER': 0.359,
    'THR': 0.450, 'TRP': 0.878, 'TYR': 0.880, 'VAL': 0.825,
}

CUTOFF_ANG   = 8.0
SURFACE_RCUT = 0.20
HOTSPOT_SAP  = 5.0
WINDOW_SIZE  = 5


def parse_chain_a(pdb_path):
    residues = {}
    for line in Path(pdb_path).read_text().splitlines():
        if not line.startswith("ATOM") or line[21] != 'A':
            continue
        resnum  = int(line[22:26])
        resname = line[17:20].strip()
        aname   = line[12:16].strip()
        xyz     = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        if resnum not in residues:
            residues[resnum] = {'resname': resname, 'resnum': resnum,
                                'ca': None, 'cb': None}
        if aname == 'CA':
            residues[resnum]['ca'] = xyz
        elif aname == 'CB':
            residues[resnum]['cb'] = xyz
    return [residues[k] for k in sorted(residues)]


def cb_or_ca(res):
    return res['cb'] if res['cb'] is not None else res['ca']


def compute_sap(pdb_path):
    pdb_path = Path(pdb_path)
    struct = freesasa.Structure(str(pdb_path))
    result = freesasa.calc(struct)
    areas  = result.residueAreas()
    rsasa_map = {}
    for chain, res_dict in areas.items():
        if chain != 'A':
            continue
        for rnum_str, area in res_dict.items():
            try:
                rsasa_map[int(rnum_str)] = min(float(area.relativeTotal), 1.0)
            except (ValueError, TypeError):
                pass

    residues = parse_chain_a(pdb_path)
    residues = [r for r in residues if cb_or_ca(r) is not None]
    if not residues:
        raise ValueError(f"No usable Chain A residues in {pdb_path.name}")

    resnums = np.array([r['resnum'] for r in residues])
    cb_arr  = np.array([cb_or_ca(r) for r in residues])
    hydros  = np.array([HYDROPHOBICITY.get(r['resname'], 0.0) for r in residues])
    rsasas  = np.array([rsasa_map.get(r['resnum'], 0.0) for r in residues])

    diff    = cb_arr[:, None, :] - cb_arr[None, :, :]
    dist_sq = (diff**2).sum(-1)
    within  = dist_sq <= (CUTOFF_ANG ** 2)
    h_r     = hydros * rsasas
    sap     = (within * h_r[None, :]).sum(-1)

    mean_sap = float(sap.mean())
    surface_mask = rsasas >= SURFACE_RCUT
    surface_sap  = sap[surface_mask]
    surface_mean = float(surface_sap.mean()) if surface_mask.any() else 0.0

    n = len(sap)
    if n >= WINDOW_SIZE:
        wins     = np.convolve(sap, np.ones(WINDOW_SIZE)/WINDOW_SIZE, mode='valid')
        best_idx = int(np.argmax(wins))
        max_win_sap = float(wins[best_idx])
        max_win_res = int(resnums[best_idx])
    else:
        max_win_sap = mean_sap
        max_win_res = int(resnums[0])

    hotspot_mask    = (sap >= HOTSPOT_SAP) & surface_mask
    n_hotspot       = int(hotspot_mask.sum())
    hotspot_resnums = resnums[hotspot_mask].tolist()

    return {
        'mean_sap':         round(mean_sap, 3),
        'surface_mean_sap': round(surface_mean, 3),
        'max_window_sap':   round(max_win_sap, 3),
        'max_window_res':   max_win_res,
        'n_hotspot':        n_hotspot,
        'hotspot_resnums':  hotspot_resnums,
    }


def get_run_key(seq_id):
    if "_T100_" in seq_id: return "rfd3_t100"
    if "_cp_"   in seq_id: return "rfd3_crossprotomer"
    return "rfd3_unknown"


def main():
    pdbs = sorted(PRED_DIR.glob("*.pdb"))
    if not pdbs:
        print(f"No PDB files in {PRED_DIR}. Run Chai-1 first.")
        sys.exit(1)

    OUT_DIR.mkdir(exist_ok=True)
    rows = []
    for pdb in pdbs:
        seq_id = pdb.stem
        print(f"  {seq_id} ...", end=" ", flush=True)
        try:
            r = compute_sap(pdb)
            print(f"mean={r['mean_sap']:.3f}  surf={r['surface_mean_sap']:.3f}  "
                  f"maxW={r['max_window_sap']:.3f}@res{r['max_window_res']}  "
                  f"hot={r['n_hotspot']}")
            rows.append({
                'seq_id':           seq_id,
                'run':              get_run_key(seq_id),
                'mean_sap':         r['mean_sap'],
                'surface_mean_sap': r['surface_mean_sap'],
                'max_window_sap':   r['max_window_sap'],
                'max_window_res':   r['max_window_res'],
                'n_hotspot':        r['n_hotspot'],
                'hotspot_resnums':  ','.join(map(str, r['hotspot_resnums'])),
            })
        except Exception as e:
            print(f"ERROR: {e}")
            rows.append({'seq_id': seq_id, 'run': get_run_key(seq_id),
                         'mean_sap': None, 'surface_mean_sap': None,
                         'max_window_sap': None, 'max_window_res': None,
                         'n_hotspot': None, 'hotspot_resnums': None})

    rows.sort(key=lambda r: (r['surface_mean_sap'] is None,
                              r['surface_mean_sap'] if r['surface_mean_sap'] is not None else 999))

    fieldnames = ['seq_id', 'run', 'mean_sap', 'surface_mean_sap',
                  'max_window_sap', 'max_window_res', 'n_hotspot', 'hotspot_resnums']
    with open(OUT_CSV, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)

    print(f"\nSAP results → {OUT_CSV}")
    print(f"\n{'Rank':<5} {'seq_id':<28} {'run':<20} "
          f"{'mean_SAP':>9} {'surf_SAP':>9} {'maxW_SAP':>9} {'n_hot':>6}")
    print("─" * 85)
    for i, r in enumerate(rows, 1):
        ms = f"{r['mean_sap']:.3f}" if r['mean_sap'] is not None else 'ERR'
        ss = f"{r['surface_mean_sap']:.3f}" if r['surface_mean_sap'] is not None else 'ERR'
        mw = f"{r['max_window_sap']:.3f}" if r['max_window_sap'] is not None else 'ERR'
        nh = str(r['n_hotspot']) if r['n_hotspot'] is not None else 'ERR'
        print(f"{i:<5} {r['seq_id']:<28} {r['run']:<20} {ms:>9} {ss:>9} {mw:>9} {nh:>6}")


if __name__ == "__main__":
    main()
