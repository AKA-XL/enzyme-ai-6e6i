#!/usr/bin/env python3
"""Aggregate per-design analysis CSVs into one summary CSV.
Output: /global/home/hpc4763/RFdiffusion2/namd_md/analysis_summary.csv
"""
import os, csv, re
import numpy as np

NAMD_MD  = "/global/home/hpc4763/RFdiffusion2/namd_md"
SYSBASE  = f"{NAMD_MD}/systems"
OUT_CSV  = f"{NAMD_MD}/analysis_summary.csv"

def read_csv(path):
    """Return (headers, list-of-dicts)."""
    with open(path, newline='') as f:
        reader = csv.DictReader(f)
        rows = list(reader)
    return reader.fieldnames, rows

def col_arr(rows, key):
    return np.array([float(r[key]) for r in rows])

def col_arr_idx(rows, idx):
    keys = list(rows[0].keys())
    return np.array([float(r[keys[idx]]) for r in rows]), keys[idx]

# ── Discover designs ──────────────────────────────────────────────────────────
entries = sorted(d for d in os.listdir(SYSBASE) if d.startswith("6E6I_"))
designs = [e.replace("6E6I_", "") for e in entries]

# ── Column layout ─────────────────────────────────────────────────────────────
HEADER = [
    # identity
    "design", "type", "dimer_id", "seq_id",
    "n_residues", "n_frames",
    # thermodynamics
    "temp_mean_K",      "temp_std_K",
    "pressure_mean_bar","pressure_std_bar",
    "potential_mean_kcalmol","potential_std_kcalmol",
    "density_mean_gcc", "density_std_gcc",
    # backbone RMSD
    "rmsd_mean_A",      "rmsd_std_A",
    "rmsd_max_A",       "rmsd_final_A",
    "rmsd_plateau_mean_A",          # mean over last 25 ns
    # per-residue RMSF
    "rmsf_mean_A",      "rmsf_std_A",
    "rmsf_max_A",       "rmsf_max_resid",
    "rmsf_znhis_mean_A",            # mean RMSF of 3 Zn-His residues
    # radius of gyration
    "rg_mean_A",        "rg_std_A",
    "rg_final_A",
    # DSSP
    "helix_mean_pct",   "helix_std_pct",
    "sheet_mean_pct",   "sheet_std_pct",
    "coil_turn_mean_pct",
    # Zn coordination (n_zn_his = number of His restrained; pairs = C(n,2))
    "n_zn_his",
    "zn_pair1_label",  "zn_pair1_mean_deg",  "zn_pair1_std_deg",
    "zn_pair2_label",  "zn_pair2_mean_deg",  "zn_pair2_std_deg",
    "zn_pair3_label",  "zn_pair3_mean_deg",  "zn_pair3_std_deg",
]

rows_out = []

for des in designs:
    sysdir = f"{SYSBASE}/6E6I_{des}"
    anadir = f"{sysdir}/analysis"
    row    = {k: "" for k in HEADER}

    # ── identity ──────────────────────────────────────────────────────────────
    m = re.match(r'^(T100|cp)_(d\d)_(s\d)$', des)
    row["design"]   = des
    row["type"]     = m.group(1)  if m else ""
    row["dimer_id"] = m.group(2)  if m else ""
    row["seq_id"]   = m.group(3)  if m else ""

    # ── thermodynamics ────────────────────────────────────────────────────────
    thermo_f = f"{anadir}/thermo.csv"
    if os.path.exists(thermo_f):
        _, thermo = read_csv(thermo_f)
        # skip step=0 (initial, pre-production zero)
        thermo = [r for r in thermo if float(r['step']) > 0]
        temps   = col_arr(thermo, 'temp_K')
        pres    = col_arr(thermo, 'pressure_bar')
        pot     = col_arr(thermo, 'potential_kcalmol')
        dens    = col_arr(thermo, 'density_gcc')
        row["temp_mean_K"]           = f"{temps.mean():.3f}"
        row["temp_std_K"]            = f"{temps.std():.3f}"
        row["pressure_mean_bar"]     = f"{pres.mean():.3f}"
        row["pressure_std_bar"]      = f"{pres.std():.3f}"
        row["potential_mean_kcalmol"]= f"{pot.mean():.2f}"
        row["potential_std_kcalmol"] = f"{pot.std():.2f}"
        row["density_mean_gcc"]      = f"{dens.mean():.6f}"
        row["density_std_gcc"]       = f"{dens.std():.6f}"

    # ── RMSD ──────────────────────────────────────────────────────────────────
    rmsd_f = f"{anadir}/rmsd.csv"
    if os.path.exists(rmsd_f):
        _, rmsd = read_csv(rmsd_f)
        # skip frame 0 (RMSD=0 to reference)
        rmsd1 = [r for r in rmsd if int(r['frame']) > 0]
        if not rmsd1:
            rmsd1 = rmsd
        rvals  = col_arr(rmsd1, 'rmsd_A')
        times  = col_arr(rmsd1, 'time_ns')
        n_f    = len(rmsd)
        row["n_frames"]              = str(n_f)
        row["rmsd_mean_A"]           = f"{rvals.mean():.4f}"
        row["rmsd_std_A"]            = f"{rvals.std():.4f}"
        row["rmsd_max_A"]            = f"{rvals.max():.4f}"
        row["rmsd_final_A"]          = f"{rvals[-1]:.4f}"
        plat = rvals[times >= 25.0]
        row["rmsd_plateau_mean_A"]   = f"{plat.mean():.4f}" if len(plat) else ""

    # ── RMSF ─────────────────────────────────────────────────────────────────
    rmsf_f = f"{anadir}/rmsf.csv"
    if os.path.exists(rmsf_f):
        _, rmsf = read_csv(rmsf_f)
        rvals  = col_arr(rmsf, 'rmsf_A')
        resids = np.array([int(r['resid']) for r in rmsf])
        row["n_residues"]  = str(len(rvals))
        row["rmsf_mean_A"] = f"{rvals.mean():.4f}"
        row["rmsf_std_A"]  = f"{rvals.std():.4f}"
        row["rmsf_max_A"]  = f"{rvals.max():.4f}"
        row["rmsf_max_resid"] = str(resids[np.argmax(rvals)])
        # Zn-coordinating His RMSF — read from colvars
        colvars_f = f"{sysdir}/zn_colvars.conf"
        znhis_resids = set()
        if os.path.exists(colvars_f):
            with open(colvars_f) as cf:
                content = cf.read()
            for m2 in re.finditer(r'(?:His|HSD|HSE|HSP)(\d+)', content, re.IGNORECASE):
                znhis_resids.add(int(m2.group(1)))
        znhis_rmsf = [rvals[i] for i, rid in enumerate(resids) if rid in znhis_resids]
        row["rmsf_znhis_mean_A"] = f"{np.mean(znhis_rmsf):.4f}" if znhis_rmsf else ""

    # ── Rg ───────────────────────────────────────────────────────────────────
    rg_f = f"{anadir}/rg.csv"
    if os.path.exists(rg_f):
        _, rg = read_csv(rg_f)
        rg1 = [r for r in rg if int(r['frame']) > 0]
        if not rg1: rg1 = rg
        rgv = col_arr(rg1, 'rg_A')
        row["rg_mean_A"]  = f"{rgv.mean():.4f}"
        row["rg_std_A"]   = f"{rgv.std():.4f}"
        row["rg_final_A"] = f"{rgv[-1]:.4f}"

    # ── DSSP ─────────────────────────────────────────────────────────────────
    dssp_f = f"{anadir}/dssp_content.csv"
    if os.path.exists(dssp_f):
        _, dssp = read_csv(dssp_f)
        hel  = col_arr(dssp, 'helix_frac') * 100
        sht  = col_arr(dssp, 'sheet_frac') * 100
        trn  = col_arr(dssp, 'turn_frac')  * 100
        coi  = col_arr(dssp, 'coil_frac')  * 100
        row["helix_mean_pct"]    = f"{hel.mean():.2f}"
        row["helix_std_pct"]     = f"{hel.std():.2f}"
        row["sheet_mean_pct"]    = f"{sht.mean():.2f}"
        row["sheet_std_pct"]     = f"{sht.std():.2f}"
        row["coil_turn_mean_pct"]= f"{(trn + coi).mean():.2f}"

    # ── Zn angles ─────────────────────────────────────────────────────────────
    zna_f = f"{anadir}/zn_angles.csv"
    if os.path.exists(zna_f):
        hdrs, zna = read_csv(zna_f)
        # columns: frame, time_ns, pair1[, pair2[, pair3]]
        pair_cols = [h for h in hdrs if h not in ('frame', 'time_ns')]
        # derive n_zn_his from number of pairs: C(n,2)=k → n = (1+sqrt(1+8k))/2
        k = len(pair_cols)
        n_his = {0: 1, 1: 2, 3: 3}.get(k, k)  # 0 pairs→1 His, 1 pair→2 His, 3 pairs→3 His
        row["n_zn_his"] = str(n_his)
        for pi, label in enumerate(pair_cols[:3], start=1):
            ang = col_arr(zna, label)
            row[f"zn_pair{pi}_label"]    = label
            row[f"zn_pair{pi}_mean_deg"] = f"{ang.mean():.3f}"
            row[f"zn_pair{pi}_std_deg"]  = f"{ang.std():.3f}"

    rows_out.append(row)
    print(f"  {des:<18}  RMSD {row['rmsd_mean_A']} Å  RMSF {row['rmsf_mean_A']} Å"
          f"  Rg {row['rg_mean_A']} Å  helix {row['helix_mean_pct']}%")

with open(OUT_CSV, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=HEADER)
    w.writeheader()
    w.writerows(rows_out)

print(f"\n✅  Written: {OUT_CSV}  ({len(rows_out)} designs × {len(HEADER)} columns)")
