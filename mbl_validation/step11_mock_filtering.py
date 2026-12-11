#!/usr/bin/env python3
"""
Step 11: Mock filtering pipeline — sequence-only start, no prior structure knowledge.

Pipeline (records pass/fail at each step):
  Step 1 — pLDDT gate   : pLDDT_cat >= 90
  Step 2 — RMSD gate    : RMSD_cat <= 4.0 Å AND RMSD_lig <= 6.0 Å vs B1 consensus
  Step 3 — Vina ranking : dock nitrocefin to Chai-1 predicted structure;
                           top-3 by Vina score checked against true top-3 by kcat/KM

Variants (10 total, BcII excluded):
  NDM-1, CcrA, VIM-2, IMP-1, L1         — Chai-1 from step 6
  NDM-4, VIM-1, SPM-1, GIM-1, VIM-4    — Chai-1 from step 10

SPM-1 note: mononuclear in 2FHX crystal (3 catalytic positions identified vs 6
for the rest); RMSD_cat computed over those 3 positions vs consensus[0,1,3].

Usage:
    python3 step11_mock_filtering.py
"""

import csv
import json
import math
import subprocess
import tempfile
from pathlib import Path

import numpy as np

# ── Paths ──────────────────────────────────────────────────────────────────────
MBL_DIR     = Path(__file__).resolve().parent
PLDDT_DIR   = MBL_DIR / "data" / "plddt"
STRUCT_DIR  = MBL_DIR / "data" / "structures"
CONS_DIR    = MBL_DIR / "data" / "consensus"
LIG_DIR     = MBL_DIR / "data" / "ligand"
MOCK_DIR    = MBL_DIR / "data" / "mock_docking"
RESULTS_DIR = MBL_DIR / "results"
KINETICS    = MBL_DIR / "mbl_kinetics.csv"
MOCK_DIR.mkdir(parents=True, exist_ok=True)
RESULTS_DIR.mkdir(exist_ok=True)

NITROCEFIN_PDBQT = LIG_DIR / "nitrocefin.pdbqt"
OBABEL = "/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/openbabel/3.1.1/bin/obabel"
VINA   = "/global/home/hpc4763/bin/vina_1.2.7"
BOX_SIZE       = 25
EXHAUSTIVENESS = 16
NUM_MODES      = 9

# ── Filtering thresholds ───────────────────────────────────────────────────────
PLDDT_THRESHOLD   = 90.0
RMSD_CAT_MAX      = 4.0   # Å
RMSD_LIG_MAX      = 6.0   # Å

# ── Variant catalogue ──────────────────────────────────────────────────────────
# cat_pos     : 1-indexed Chai-1 residue numbers of Zn-coordinating residues
#               (verified from crystal Zn coordination at ≤3.5 Å)
# cons_idx    : which of the 6 consensus positions to compare against
#               (all 6 for standard binuclear; [0,1,3] for SPM-1 mononuclear)
# kcat_conf   : kinetics confidence for step-3 interpretation
ALL_VARIANTS = {
    "NDM-1": {"cat_pos": [78, 80, 82, 147, 166, 208], "cons_idx": [0,1,2,3,4,5], "kcat_conf": "HIGH"},
    "CcrA":  {"cat_pos": [78, 80, 82, 141, 160, 202], "cons_idx": [0,1,2,3,4,5], "kcat_conf": "MEDIUM"},
    "VIM-2": {"cat_pos": [83, 85, 87, 148, 167, 209], "cons_idx": [0,1,2,3,4,5], "kcat_conf": "HIGH"},
    "IMP-1": {"cat_pos": [76, 78, 80, 138, 157, 196], "cons_idx": [0,1,2,3,4,5], "kcat_conf": "MEDIUM"},
    "L1":    {"cat_pos": [83, 85, 87,  88, 159, 224], "cons_idx": [0,1,2,3,4,5], "kcat_conf": "HIGH"},
    "NDM-4": {"cat_pos": [80, 82, 84, 149, 168, 210], "cons_idx": [0,1,2,3,4,5], "kcat_conf": "LOW"},
    "VIM-1": {"cat_pos": [88, 90, 92, 153, 172, 214], "cons_idx": [0,1,2,3,4,5], "kcat_conf": "LOW"},
    "SPM-1": {"cat_pos": [74, 76, 154],               "cons_idx": [0,1,3],        "kcat_conf": "LOW"},
    "GIM-1": {"cat_pos": [77, 79, 81, 139, 158, 200], "cons_idx": [0,1,2,3,4,5], "kcat_conf": "LOW"},
    "VIM-4": {"cat_pos": [83, 85, 87, 148, 167, 209], "cons_idx": [0,1,2,3,4,5], "kcat_conf": "LOW"},
}

AA3TO1 = {
    'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E',
    'GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F',
    'PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M',
}


# ── Structure parsers ──────────────────────────────────────────────────────────

def parse_chai1_ca(pdb_path: Path):
    coords, seen = {}, {}
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            rn = int(line[22:26])
            coords[rn] = np.array([float(line[30:38]),
                                   float(line[38:46]),
                                   float(line[46:54])])
            if rn not in seen:
                seen[rn] = AA3TO1.get(line[17:20].strip(), "X")
    seq = "".join(seen[r] for r in sorted(coords))
    return coords, seq


def parse_chai1_lig(pdb_path: Path) -> np.ndarray:
    pts = []
    for line in pdb_path.read_text().splitlines():
        if line.startswith("HETATM"):
            pts.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(pts) if pts else np.zeros((0, 3))


def parse_crystal_ca(pdb_path: Path):
    coords, seen = {}, {}
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM") and line[21] == "A" and line[12:16].strip() == "CA":
            rn = int(line[22:26])
            coords[rn] = np.array([float(line[30:38]),
                                   float(line[38:46]),
                                   float(line[46:54])])
            if rn not in seen:
                seen[rn] = AA3TO1.get(line[17:20].strip(), "X")
    rns = sorted(coords)
    seq = "".join(seen[r] for r in rns)
    return rns, coords, seq


# ── Algorithms ─────────────────────────────────────────────────────────────────

def kabsch(P: np.ndarray, Q: np.ndarray):
    cP, cQ = P.mean(0), Q.mean(0)
    H = (P - cP).T @ (Q - cQ)
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    t = cQ - R @ cP
    return R, t


def apply_rt(R, t, pts):
    return (R @ pts.T).T + t


def nw_align(s1: str, s2: str, match=1, mismatch=0, gap=-1):
    m, n = len(s1), len(s2)
    sc = np.zeros((m+1, n+1)); tr = np.zeros((m+1, n+1), dtype=np.int8)
    for i in range(1, m+1): sc[i,0] = i*gap; tr[i,0] = 1
    for j in range(1, n+1): sc[0,j] = j*gap; tr[0,j] = 2
    for i in range(1, m+1):
        for j in range(1, n+1):
            d = sc[i-1,j-1] + (match if s1[i-1]==s2[j-1] else mismatch)
            u, l = sc[i-1,j]+gap, sc[i,j-1]+gap
            best = max(d, u, l); sc[i,j] = best
            tr[i,j] = 0 if best==d else (1 if best==u else 2)
    pairs, i, j = [], m, n
    while i>0 or j>0:
        if tr[i,j]==0: pairs.append((i-1,j-1)); i-=1; j-=1
        elif tr[i,j]==1: i-=1
        else: j-=1
    return list(reversed(pairs))


def align_chai1_to_ndm1(chai1_ca: dict, chai1_seq: str,
                          ref_rns: list, ref_coords: dict, ref_seq: str):
    """Kabsch-align Chai-1 backbone to NDM-1/3SPU crystal. Returns (R, t)."""
    pairs = nw_align(chai1_seq, ref_seq)
    P, Q = [], []
    for i, j in pairs:
        r_chai = i + 1
        r_ref  = ref_rns[j]
        if r_chai in chai1_ca and r_ref in ref_coords:
            P.append(chai1_ca[r_chai])
            Q.append(ref_coords[r_ref])
    if len(P) < 10:
        return None, None
    return kabsch(np.array(P), np.array(Q))


# ── RMSD computation ───────────────────────────────────────────────────────────

def compute_rmsd_cat(variant: str, chai1_ca: dict, R, t,
                     consensus_cat: np.ndarray) -> float | None:
    info = ALL_VARIANTS[variant]
    aligned = []
    ref_pts  = []
    for pos, cidx in zip(info["cat_pos"], info["cons_idx"]):
        if pos not in chai1_ca:
            continue
        aligned.append(apply_rt(R, t, chai1_ca[pos]))
        ref_pts.append(consensus_cat[cidx])
    if not aligned:
        return None
    return float(np.sqrt(np.mean(np.sum(
        (np.array(aligned) - np.array(ref_pts)) ** 2, axis=1
    ))))


def compute_rmsd_lig(chai1_lig: np.ndarray, R, t,
                     consensus_lig: np.ndarray) -> float | None:
    if len(chai1_lig) == 0 or consensus_lig is None:
        return None
    if len(chai1_lig) != len(consensus_lig):
        return None
    aligned = apply_rt(R, t, chai1_lig)
    return float(np.sqrt(np.mean(np.sum((aligned - consensus_lig) ** 2, axis=1))))


# ── Vina docking ───────────────────────────────────────────────────────────────

def prepare_receptor_pdbqt(variant: str, chai1_pdb: Path) -> Path | None:
    """Strip HETATM from Chai-1 PDB and convert protein-only to PDBQT."""
    vdir = MOCK_DIR / variant
    vdir.mkdir(exist_ok=True)
    prot_pdb  = vdir / "receptor.pdb"
    prot_pdbqt = vdir / "receptor_vina.pdbqt"

    # Write protein-only PDB (ATOM records only)
    atom_lines = [l for l in chai1_pdb.read_text().splitlines()
                  if l.startswith("ATOM") or l.startswith("TER") or l.startswith("END")]
    prot_pdb.write_text("\n".join(atom_lines) + "\n")

    r = subprocess.run(
        [OBABEL, str(prot_pdb), "-opdbqt", "-xr", "-h",
         "--partialcharge", "gasteiger", "-O", str(prot_pdbqt)],
        capture_output=True, text=True,
    )
    if not prot_pdbqt.exists():
        print(f"    [obabel ERROR] {r.stderr[:200]}")
        return None
    return prot_pdbqt


def get_box_center(variant: str, chai1_ca: dict) -> list[float]:
    """Centroid of catalytic Cα in Chai-1 frame (original coords, not aligned)."""
    pts = [chai1_ca[p] for p in ALL_VARIANTS[variant]["cat_pos"] if p in chai1_ca]
    center = np.mean(pts, axis=0)
    return center.tolist()


def run_vina(variant: str, chai1_pdb: Path, chai1_ca: dict) -> float | None:
    vdir = MOCK_DIR / variant

    receptor_pdbqt = prepare_receptor_pdbqt(variant, chai1_pdb)
    if receptor_pdbqt is None:
        return None

    center = get_box_center(variant, chai1_ca)
    cx, cy, cz = center

    out_pdbqt = vdir / "vina_out.pdbqt"
    log_path  = vdir / "vina_log.txt"

    r = subprocess.run(
        [VINA,
         "--receptor", str(receptor_pdbqt),
         "--ligand",   str(NITROCEFIN_PDBQT),
         "--center_x", f"{cx:.3f}", "--center_y", f"{cy:.3f}", "--center_z", f"{cz:.3f}",
         "--size_x",   str(BOX_SIZE), "--size_y", str(BOX_SIZE), "--size_z", str(BOX_SIZE),
         "--exhaustiveness", str(EXHAUSTIVENESS),
         "--num_modes", str(NUM_MODES),
         "--out", str(out_pdbqt)],
        capture_output=True, text=True,
    )
    log_path.write_text(r.stdout + r.stderr)

    for line in r.stdout.splitlines():
        if line.strip().startswith("1 "):
            try:
                score = float(line.split()[1])
                print(f"    Vina: {score:.2f} kcal/mol")
                return score
            except (IndexError, ValueError):
                pass
    print(f"    [Vina parse failed] returncode={r.returncode}")
    return None


# ── Kinetics loader ────────────────────────────────────────────────────────────

def load_kinetics() -> dict:
    kin = {}
    for row in csv.DictReader(open(KINETICS)):
        v = row["variant"]
        if v not in ALL_VARIANTS:
            continue
        km   = float(row["km_nitrocefin_uM"])
        kcat = float(row["kcat_nitrocefin_s"])
        kin[v] = {
            "kcat_km":      kcat / (km * 1e-6),
            "log_kcat_km":  math.log10(kcat / (km * 1e-6)),
            "km_conf":      row["km_confidence"],
            "kcat_conf":    row["kcat_confidence"],
            "class":        row["class"],
        }
    return kin


def load_plddt() -> dict:
    """Merge plddt_summary.json (step 6) and plddt_summary_new.json (step 10)."""
    out = {}
    for fname in ("plddt_summary.json", "plddt_summary_new.json"):
        p = PLDDT_DIR / fname
        if p.exists():
            for rec in json.loads(p.read_text()):
                out[rec["variant"]] = rec
    return out


# ── Report builder ─────────────────────────────────────────────────────────────

def build_report(results: list[dict], kin: dict) -> str:
    PASS = "PASS"
    lines = [
        "# Mock Filtering Pipeline — Results",
        "",
        "Consensus: NDM-1, CcrA, VIM-2, IMP-1 (B1 binuclear crystal structures).",
        "Thresholds: pLDDT_cat ≥ 90 | RMSD_cat ≤ 4.0 Å | RMSD_lig ≤ 6.0 Å",
        "",
        "## Step-by-step filter table",
        "",
        "| Variant | Class | pLDDT_cat | Step1 | RMSD_cat(Å) | RMSD_lig(Å) | Step2 | Vina(kcal/mol) | Step3 |",
        "|---------|-------|-----------|-------|-------------|-------------|-------|---------------|-------|",
    ]

    for r in results:
        v      = r["variant"]
        cls    = kin[v]["class"] if v in kin else "?"
        plddt  = f"{r['plddt_cat']:.1f}" if r["plddt_cat"] is not None else "—"
        s1     = PASS if r["step1_pass"] else f"FAIL(pLDDT={plddt})"
        rcat   = f"{r['rmsd_cat']:.2f}" if r["rmsd_cat"] is not None else "—"
        rlig   = f"{r['rmsd_lig']:.2f}" if r["rmsd_lig"] is not None else "—"
        s2     = PASS if r["step2_pass"] else (
            "FAIL(cat)" if (r["rmsd_cat"] or 0) > RMSD_CAT_MAX else
            "FAIL(lig)" if (r["rmsd_lig"] or 0) > RMSD_LIG_MAX else "FAIL"
        )
        vina   = f"{r['vina_score']:.2f}" if r["vina_score"] is not None else ("—" if not r["step2_pass"] else "ERR")
        s3     = str(r.get("vina_rank", "—")) if r["step2_pass"] and r["vina_score"] is not None else "—"
        lines.append(f"| {v} | {cls} | {plddt} | {s1} | {rcat} | {rlig} | {s2} | {vina} | {s3} |")

    # Survivors for Vina ranking
    survivors = [r for r in results if r["step2_pass"] and r["vina_score"] is not None]
    survivors_b1 = [r for r in survivors if kin.get(r["variant"], {}).get("class") == "B1"]

    lines += ["", "## Step 3: Vina ranking vs true kcat/KM", ""]

    def rank_table(subset, label):
        if not subset:
            return [f"*{label}: no survivors*"]
        ranked_vina = sorted(subset, key=lambda r: r["vina_score"])
        ranked_kin  = sorted(subset, key=lambda r: -kin[r["variant"]]["log_kcat_km"])
        tbl = [
            f"### {label}",
            "",
            f"| Rank | By Vina score | Vina(kcal/mol) | kcat/KM(M⁻¹s⁻¹) | By kcat/KM | kcat/KM(M⁻¹s⁻¹) | kcat_conf |",
            f"|------|--------------|--------------|-----------------|-----------|-----------------|-----------|",
        ]
        for i, (rv, rk) in enumerate(zip(ranked_vina, ranked_kin), 1):
            vv   = rv["variant"]
            vk   = rk["variant"]
            mark = "✓" if vv == vk else "✗"
            kv   = kin[vv]["kcat_km"]
            kk   = kin[vk]["kcat_km"]
            conf = kin[vk]["kcat_conf"]
            tbl.append(f"| {i} {mark} | **{vv}** | {rv['vina_score']:.2f} | {kv:.2e} | **{vk}** | {kk:.2e} | {conf} |")

        top3_vina = {r["variant"] for r in ranked_vina[:3]}
        top3_kin  = {r["variant"] for r in ranked_kin[:3]}
        overlap   = len(top3_vina & top3_kin)
        tbl += ["", f"Top-3 overlap: **{overlap}/3** variants match between Vina and kcat/KM rankings."]
        return tbl

    lines += rank_table(survivors, "All survivors")
    if any(kin.get(r["variant"], {}).get("class") == "B3" for r in survivors):
        lines += [""]
        lines += rank_table(survivors_b1, "B1 survivors only (L1 excluded)")

    lines += [
        "",
        "## Notes",
        "",
        "- RMSD_cat and RMSD_lig computed vs consensus template in NDM-1/3SPU reference frame.",
        "- SPM-1: mononuclear in 2FHX crystal; RMSD_cat over 3 positions (Zn1-His1, Zn1-His2,",
        "  Zn2-His) vs consensus[0,1,3].",
        "- L1 (B3): expected to fail Step 2 due to class-level structural divergence from B1 consensus.",
        "- Variants with LOW kcat_confidence (NDM-4, VIM-1, SPM-1, GIM-1, VIM-4): Step 3",
        "  true ranking is based on less reliable kcat estimates — interpret with caution.",
        "- Vina docked to Chai-1 predicted structures (holo, protein-only receptor).",
        f"  Box: {BOX_SIZE}×{BOX_SIZE}×{BOX_SIZE} Å centred on catalytic Cα centroid,",
        f"  exhaustiveness={EXHAUSTIVENESS}.",
    ]
    return "\n".join(lines) + "\n"


# ── Main ───────────────────────────────────────────────────────────────────────

def main():
    # Load reference frame (NDM-1/3SPU crystal)
    ref_rns, ref_coords, ref_seq = parse_crystal_ca(STRUCT_DIR / "3SPU.pdb")

    # Load consensus template
    tmpl_path = CONS_DIR / "consensus_template.json"
    if not tmpl_path.exists():
        print(f"Consensus template not found — run step9 first."); return
    tmpl = json.loads(tmpl_path.read_text())
    consensus_cat = np.array(tmpl["consensus_cat"])   # (6, 3)
    consensus_lig = np.array(tmpl["consensus_lig"]) if tmpl["consensus_lig"] else None

    # Load kinetics and pLDDT
    kin    = load_kinetics()
    plddt  = load_plddt()

    print(f"Loaded {len(kin)} kinetics entries, {len(plddt)} pLDDT entries")
    print(f"Consensus: {tmpl['n_cat_structures']} structures, "
          f"{tmpl['n_lig_structures']} ligand structures\n")

    results = []

    for variant in ALL_VARIANTS:
        chai1_pdb = PLDDT_DIR / f"{variant}.pdb"
        print(f"[{variant}]")

        # Check Chai-1 PDB exists
        if not chai1_pdb.exists():
            print(f"  Chai-1 PDB not found — skipping (run step 6/10 first)")
            results.append({"variant": variant, "plddt_cat": None,
                            "step1_pass": False, "step1_reason": "no_pdb",
                            "rmsd_cat": None, "rmsd_lig": None,
                            "step2_pass": False, "vina_score": None})
            continue

        # ── Step 1: pLDDT gate ─────────────────────────────────────────────────
        plddt_rec   = plddt.get(variant, {})
        plddt_cat   = plddt_rec.get("plddt_cat")
        plddt_overall = plddt_rec.get("plddt_overall")
        step1_pass  = (plddt_cat is not None and plddt_cat >= PLDDT_THRESHOLD)
        flag_s1 = "✓" if step1_pass else f"✗ pLDDT_cat={plddt_cat}"
        print(f"  Step1  pLDDT_overall={plddt_overall}  pLDDT_cat={plddt_cat}  → {flag_s1}")

        rec = {"variant": variant, "plddt_cat": plddt_cat,
               "plddt_overall": plddt_overall,
               "step1_pass": step1_pass, "rmsd_cat": None,
               "rmsd_lig": None, "step2_pass": False, "vina_score": None}

        if not step1_pass:
            results.append(rec); continue

        # ── Step 2: RMSD gate ──────────────────────────────────────────────────
        chai1_ca, chai1_seq = parse_chai1_ca(chai1_pdb)
        chai1_lig = parse_chai1_lig(chai1_pdb)

        R, t = align_chai1_to_ndm1(chai1_ca, chai1_seq, ref_rns, ref_coords, ref_seq)
        if R is None:
            print(f"  Step2  alignment failed — skipping")
            results.append(rec); continue

        rmsd_cat = compute_rmsd_cat(variant, chai1_ca, R, t, consensus_cat)
        rmsd_lig = compute_rmsd_lig(chai1_lig, R, t, consensus_lig)

        n_cat = len(ALL_VARIANTS[variant]["cat_pos"])
        cat_note = f"({n_cat} pos)" if n_cat < 6 else ""
        lig_note = f"— no lig" if rmsd_lig is None else ""
        fail_reason = []
        if rmsd_cat is not None and rmsd_cat > RMSD_CAT_MAX:
            fail_reason.append(f"RMSD_cat={rmsd_cat:.2f}>{RMSD_CAT_MAX}")
        if rmsd_lig is not None and rmsd_lig > RMSD_LIG_MAX:
            fail_reason.append(f"RMSD_lig={rmsd_lig:.2f}>{RMSD_LIG_MAX}")
        step2_pass = (rmsd_cat is not None and rmsd_cat <= RMSD_CAT_MAX and
                      rmsd_lig is not None and rmsd_lig <= RMSD_LIG_MAX)

        flag_s2  = "✓" if step2_pass else f"✗ {'; '.join(fail_reason)}"
        rcat_str = f"{rmsd_cat:.2f}" if rmsd_cat is not None else "N/A"
        rlig_str = f"{rmsd_lig:.2f}" if rmsd_lig is not None else "N/A"
        print(f"  Step2  RMSD_cat={rcat_str} Å{cat_note}  "
              f"RMSD_lig={rlig_str} Å{lig_note}  → {flag_s2}")

        rec.update({"rmsd_cat": round(rmsd_cat, 3) if rmsd_cat else None,
                    "rmsd_lig": round(rmsd_lig, 3) if rmsd_lig else None,
                    "step2_pass": step2_pass})

        if not step2_pass:
            results.append(rec); continue

        # ── Step 3: Vina docking ───────────────────────────────────────────────
        print(f"  Step3  running Vina ...")
        score = run_vina(variant, chai1_pdb, chai1_ca)
        rec["vina_score"] = round(score, 3) if score is not None else None
        results.append(rec)
        print()

    # Assign Vina ranks among survivors
    survivors = [r for r in results if r["step2_pass"] and r["vina_score"] is not None]
    survivors.sort(key=lambda r: r["vina_score"])
    for rank, r in enumerate(survivors, 1):
        r["vina_rank"] = rank

    # ── Report ─────────────────────────────────────────────────────────────────
    report = build_report(results, kin)
    rpt_path = RESULTS_DIR / "mock_filtering_report.md"
    rpt_path.write_text(report)
    print("\n" + "=" * 60)
    print(report)
    print(f"Report → {rpt_path}")

    # JSON summary
    (RESULTS_DIR / "mock_filtering_summary.json").write_text(
        json.dumps({"thresholds": {"plddt_cat_min": PLDDT_THRESHOLD,
                                   "rmsd_cat_max": RMSD_CAT_MAX,
                                   "rmsd_lig_max": RMSD_LIG_MAX},
                    "results": results}, indent=2)
    )


if __name__ == "__main__":
    main()
