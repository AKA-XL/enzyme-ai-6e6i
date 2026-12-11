#!/usr/bin/env python3
"""
Merge all RFD3 pipeline results into one summary CSV + printed table.

Columns (in order):
  rank, seq_id, run,
  conf_overall, conf_ligand, seq_rec,          ← LigandMPNN
  pLDDT_all, pLDDT_cat,                        ← Chai-1
  RMSD_Ca, RMSD_lig,                           ← RMSD
  Vina_dG, AD4Zn_dG,                          ← docking
  composite_score,                              ← composite
  PredHel,                                     ← TMHMM
  scaled_sol, pI,                              ← Protein-Sol
  mean_SAP, surf_SAP, maxW_SAP                 ← SAP

Output: pipeline_outputs/rfd3_full_summary.csv
"""
import csv
import json
import re
from pathlib import Path

OUT_DIR = Path("/global/home/hpc4763/RFdiffusion2/RFdiffusion3/pipeline_outputs")
CHAI_DIR = Path("/global/home/hpc4763/RFdiffusion2/RFdiffusion3/chai1_predictions")

# ── Load each source ──────────────────────────────────────────────────────────

# 1. LigandMPNN scores  {seq_id: {conf_overall, conf_ligand, seq_rec}}
lmpnn = json.loads((OUT_DIR / "lmpnn_scores.json").read_text())

# 2. Chai-1 pLDDT  [{seq_id, plddt_overall, plddt_catalytic}]
plddt_list = json.loads((CHAI_DIR / "plddt_summary.json").read_text())
plddt = {r["seq_id"]: r for r in plddt_list}

# 3. RMSD  CSV: seq_id, ca_rmsd, lig_rmsd, ...
rmsd = {}
for row in csv.DictReader(open(OUT_DIR / "rmsd_results.csv")):
    rmsd[row["seq_id"]] = row

# 4. Vina  {seq_id: {vina_dg, status}}
vina = json.loads((OUT_DIR / "vina_docking" / "vina_summary.json").read_text())

# 5. AD4Zn  {seq_id: {vina_ad4zn, status, Zn_pred}}
ad4zn = json.loads((OUT_DIR / "vina_docking_ad4zn" / "ad4zn_summary.json").read_text())

# 6. Composite rank  CSV: rank, seq_id, run, score
ranked = {}
for row in csv.DictReader(open(OUT_DIR / "results_ranked.csv")):
    ranked[row["seq_id"]] = row

# 7. TMHMM  tab-separated: seq_id <tab> len=... PredHel=N ...
tmhmm = {}
for line in (OUT_DIR / "tmhmm_results.txt").read_text().splitlines():
    if line.startswith("#") or not line.strip():
        continue
    parts = line.split()
    sid = parts[0]
    pred_hel = 0
    for p in parts:
        if p.startswith("PredHel="):
            pred_hel = int(p.split("=")[1])
    tmhmm[sid] = pred_hel

# 8. Protein-Sol  CSV: seq_id, scaled_sol, percent_sol, pI
proteinsol = {}
for row in csv.DictReader(open(OUT_DIR / "proteinsol_results.csv")):
    proteinsol[row["seq_id"]] = row

# 9. SAP  CSV: seq_id, run, mean_SAP, surf_SAP, maxW_SAP, n_hot, maxW_res
sap = {}
for row in csv.DictReader(open(OUT_DIR / "sap_results.csv")):
    sap[row["seq_id"]] = row

# ── Merge ─────────────────────────────────────────────────────────────────────
seq_ids = list(lmpnn.keys())

rows = []
for sid in seq_ids:
    rk   = ranked.get(sid, {})
    lm   = lmpnn.get(sid, {})
    pl   = plddt.get(sid, {})
    rm   = rmsd.get(sid, {})
    vn   = vina.get(sid, {})
    a4   = ad4zn.get(sid, {})
    tm   = tmhmm.get(sid, None)
    ps   = proteinsol.get(sid, {})
    sp   = sap.get(sid, {})

    rows.append({
        "rank":          rk.get("rank", ""),
        "seq_id":        sid,
        "run":           rk.get("run", ""),
        # LigandMPNN
        "conf_overall":  round(float(lm["conf_overall"]), 4) if lm.get("conf_overall") else "",
        "conf_ligand":   round(float(lm["conf_ligand"]),  4) if lm.get("conf_ligand")  else "",
        "seq_rec":       round(float(lm["seq_rec"]),      4) if lm.get("seq_rec")       else "",
        # Chai-1
        "pLDDT_all":     pl.get("plddt_overall", ""),
        "pLDDT_cat":     pl.get("plddt_catalytic", ""),
        # RMSD
        "RMSD_Ca":       round(float(rm["ca_rmsd"]),  2) if rm.get("ca_rmsd")  else "",
        "RMSD_lig":      round(float(rm["lig_rmsd"]), 2) if rm.get("lig_rmsd") else "",
        # Docking
        "Vina_dG":       round(float(vn["vina_dg"]),      2) if vn.get("vina_dg")      else "",
        "AD4Zn_dG":      round(float(a4["vina_ad4zn"]),   3) if a4.get("vina_ad4zn")   else "",
        # Composite
        "composite_score": rk.get("score", ""),
        # TMHMM
        "PredHel":       tm if tm is not None else "",
        # Protein-Sol
        "scaled_sol":    round(float(ps["scaled_sol"]), 3) if ps.get("scaled_sol") else "",
        "pI":            round(float(ps["pI"]),         2) if ps.get("pI")         else "",
        # SAP  (CSV uses lowercase: mean_sap, surface_mean_sap, max_window_sap)
        "mean_SAP":      round(float(sp["mean_sap"]),         3) if sp.get("mean_sap")         else "",
        "surf_SAP":      round(float(sp["surface_mean_sap"]), 3) if sp.get("surface_mean_sap") else "",
        "maxW_SAP":      round(float(sp["max_window_sap"]),   3) if sp.get("max_window_sap")   else "",
    })

# Sort by composite rank
rows.sort(key=lambda r: int(r["rank"]) if str(r["rank"]).isdigit() else 999)

# ── Write CSV ─────────────────────────────────────────────────────────────────
out_csv = OUT_DIR / "rfd3_full_summary.csv"
fields = list(rows[0].keys())
with open(out_csv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    w.writerows(rows)
print(f"Full summary → {out_csv}  ({len(rows)} designs)")

# ── Print table ───────────────────────────────────────────────────────────────
H = (f"{'Rk':>3}  {'seq_id':<26}  {'conf_L':>6}  {'pLDDT_c':>7}  "
     f"{'RMSDca':>6}  {'RMSDlg':>6}  {'Vina':>6}  {'AD4Zn':>6}  "
     f"{'score':>6}  {'sol':>5}  {'SAP_mn':>6}  {'TM':>2}")
print(H)
print("─" * len(H))
for r in rows:
    print(
        f"{r['rank']:>3}  {r['seq_id']:<26}  "
        f"{str(r['conf_ligand']):>6}  {str(r['pLDDT_cat']):>7}  "
        f"{str(r['RMSD_Ca']):>6}  {str(r['RMSD_lig']):>6}  "
        f"{str(r['Vina_dG']):>6}  {str(r['AD4Zn_dG']):>6}  "
        f"{str(r['composite_score']):>6}  {str(r['scaled_sol']):>5}  "
        f"{str(r['mean_SAP']):>6}  {str(r['PredHel']):>2}"
    )
