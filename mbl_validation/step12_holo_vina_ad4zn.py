#!/usr/bin/env python3
"""
Step 12: Vina and AD4Zn docking on Chai-1 holo structures for the 6 original
MBL variants (NDM-1, CcrA, VIM-2, IMP-1, L1, BcII).

Motivation: the original step-4/5 validation docked into crystal (apo) structures.
Diffusion candidates only have Chai-1 holo predictions, so this step calibrates
Spearman ρ under the exact same conditions used in the real pipeline.

Vina:
  - Receptor: Chai-1 holo PDB (protein ATOM records only, obabel -xr Gasteiger)
  - Box centre: catalytic Cα centroid in Chai-1 frame

AD4Zn (Zn transplant):
  - Align crystal structure Cα → Chai-1 Cα via NW + Kabsch
  - Apply same R,t to crystal ZN positions → transplanted Zn in Chai-1 frame
  - Find Zd dummies from Chai-1 protein N/O/S atoms ≤ 2.8 Å from transplanted Zn
  - Receptor = Chai-1 protein PDBQT + transplanted Zn + Zd records
  - Box centre: transplanted Zn centroid

Outputs:
  data/holo_docking/{variant}/  (receptor PDBQTs, logs, maps)
  results/holo_docking_summary.json
  results/holo_docking_report.md  (printed to stdout as well)
"""

import csv
import json
import math
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

# ── Paths ──────────────────────────────────────────────────────────────────────
MBL_DIR    = Path(__file__).resolve().parent
PLDDT_DIR  = MBL_DIR / "data" / "plddt"
STRUCT_DIR = MBL_DIR / "data" / "structures"
LIG_DIR    = MBL_DIR / "data" / "ligand"
DOCK_DIR   = MBL_DIR / "data" / "holo_docking"
RESULTS    = MBL_DIR / "results"
KINETICS   = MBL_DIR / "mbl_kinetics.csv"
ORIG_DOCK  = MBL_DIR / "data" / "docking" / "docking_summary.json"
DOCK_DIR.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(exist_ok=True)

NITROCEFIN_PDBQT = LIG_DIR / "nitrocefin.pdbqt"
LIG_TYPES_FILE   = LIG_DIR / "nitrocefin_atom_types.txt"
PARAMDAT = Path("/global/home/hpc4763/RFdiffusion2/pipeline_outputs/AD4.1_bound_Zd.dat")
OBABEL   = "/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcc12/openbabel/3.1.1/bin/obabel"
VINA     = "/global/home/hpc4763/bin/vina_1.2.7"
AUTOGRID = "/global/home/hpc4763/bin/autogrid_install/bin/autogrid4"

BOX_SIZE       = 25
EXHAUSTIVENESS = 16
NUM_MODES      = 9
ZD_DIST        = 2.8   # Å: coordination cutoff
ZD_PLACE       = 2.0   # Å: Zd offset from Zn
ZN_SITE_CUTOFF = 20.0  # Å: filter crystal Zn to active site ones

# ── Variant catalogue ──────────────────────────────────────────────────────────
# cat_pos: 1-indexed Chai-1 residue numbers (verified in step 6)
VARIANTS = {
    "NDM-1": {"pdb_id": "3SPU", "cat_pos": [78, 80, 82, 147, 166, 208]},
    "CcrA":  {"pdb_id": "1ZNB", "cat_pos": [78, 80, 82, 141, 160, 202]},
    "VIM-2": {"pdb_id": "1KO3", "cat_pos": [83, 85, 87, 148, 167, 209]},
    "IMP-1": {"pdb_id": "1DDK", "cat_pos": [76, 78, 80, 138, 157, 196]},
    "L1":    {"pdb_id": "1SML", "cat_pos": [83, 85, 87,  88, 159, 224]},
    "BcII":  {"pdb_id": "1BMC", "cat_pos": [72, 74, 135]},
}

AA3TO1 = {
    'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E',
    'GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F',
    'PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M',
}


# ── Parsers ────────────────────────────────────────────────────────────────────

def parse_chai1_ca(pdb_path: Path):
    """Return ({resnum: Cα_xyz}, seq) from Chai-1 ATOM records."""
    coords, seen = {}, {}
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            rn = int(line[22:26])
            coords[rn] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            if rn not in seen:
                seen[rn] = AA3TO1.get(line[17:20].strip(), "X")
    seq = "".join(seen[r] for r in sorted(coords))
    return coords, seq


def parse_crystal_ca(pdb_path: Path):
    """Return (rns, {resnum: Cα_xyz}, seq) for chain A."""
    coords, seen = {}, {}
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM") and line[21] == "A" and line[12:16].strip() == "CA":
            rn = int(line[22:26])
            coords[rn] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            if rn not in seen:
                seen[rn] = AA3TO1.get(line[17:20].strip(), "X")
    rns = sorted(coords)
    seq = "".join(seen[r] for r in rns)
    return rns, coords, seq


def parse_crystal_zn(pdb_path: Path, ca_centroid: np.ndarray) -> list[np.ndarray]:
    """Return list of ZN xyz within ZN_SITE_CUTOFF of ca_centroid."""
    zn_xyzs = []
    for line in pdb_path.read_text().splitlines():
        if line.startswith("HETATM") and line[12:16].strip() in {"ZN", "ZN1", "ZN2"}:
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            if np.linalg.norm(xyz - ca_centroid) <= ZN_SITE_CUTOFF:
                zn_xyzs.append(xyz)
    return zn_xyzs


def parse_chai1_heavy_atoms(pdb_path: Path) -> list[tuple[str, np.ndarray]]:
    """Return [(element, xyz)] for all ATOM records (all heavy atoms)."""
    atoms = []
    for line in pdb_path.read_text().splitlines():
        if line.startswith("ATOM"):
            elem = line[76:78].strip() if len(line) >= 78 else line[12:16].strip()[0]
            xyz  = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            atoms.append((elem, xyz))
    return atoms


# ── Kabsch + NW ────────────────────────────────────────────────────────────────

def kabsch(P: np.ndarray, Q: np.ndarray):
    cP, cQ = P.mean(0), Q.mean(0)
    H = (P - cP).T @ (Q - cQ)
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    t = cQ - R @ cP
    return R, t


def apply_rt(R, t, pts: np.ndarray) -> np.ndarray:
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


# ── Zn transplant ──────────────────────────────────────────────────────────────

def align_crystal_to_chai1(crystal_rns, crystal_ca, crystal_seq,
                            chai1_ca, chai1_seq):
    """NW + Kabsch: crystal Cα → Chai-1 frame. Returns (R, t, n_pairs, rmsd)."""
    pairs = nw_align(crystal_seq, chai1_seq)
    P, Q = [], []
    for i, j in pairs:
        cr = crystal_rns[i]
        chai_r = j + 1
        if cr in crystal_ca and chai_r in chai1_ca:
            P.append(crystal_ca[cr])
            Q.append(chai1_ca[chai_r])
    if len(P) < 10:
        return None, None, len(P), None
    P, Q = np.array(P), np.array(Q)
    R, t = kabsch(P, Q)
    aligned = apply_rt(R, t, P)
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - Q)**2, axis=1))))
    return R, t, len(P), rmsd


def find_zd_positions(zn_xyz: np.ndarray, heavy_atoms: list) -> list[np.ndarray]:
    """Place Zd dummy atoms at ZD_PLACE Å from zn_xyz toward each N/O/S partner."""
    zd_xyzs = []
    for elem, xyz in heavy_atoms:
        if elem not in ("N", "O", "S"):
            continue
        d = np.linalg.norm(xyz - zn_xyz)
        if d < 0.5 or d > ZD_DIST:
            continue
        direction = (xyz - zn_xyz) / d
        zd_xyzs.append(zn_xyz + direction * ZD_PLACE)
    return zd_xyzs


# ── PDBQT building ─────────────────────────────────────────────────────────────

def make_hetatm_pdb_line(serial: int, name: str, resname: str,
                          chain: str, resseq: int,
                          x: float, y: float, z: float) -> str:
    return (f"HETATM{serial:5d} {name:<4s} {resname:<3s} {chain}{resseq:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {name:>2s}")


def hetatm_pdbqt_line(pdb_line: str, charge: float, ad4_type: str) -> str:
    return f"{pdb_line[:66].ljust(66)}  {charge:6.3f} {ad4_type:<2s}"


def obabel_protein_pdbqt(pdb_path: Path, out_pdbqt: Path) -> bool:
    """Convert protein-only PDB to rigid PDBQT with Gasteiger charges."""
    r = subprocess.run(
        [OBABEL, str(pdb_path), "-opdbqt", "-xr", "-h",
         "--partialcharge", "gasteiger", "-O", str(out_pdbqt)],
        capture_output=True, text=True,
    )
    return out_pdbqt.exists()


def build_vina_receptor(variant: str, chai1_pdb: Path, vdir: Path) -> Path | None:
    """Protein-only Chai-1 → rigid PDBQT for standard Vina."""
    prot_pdb   = vdir / "receptor.pdb"
    prot_pdbqt = vdir / "receptor_vina.pdbqt"
    atom_lines = [l for l in chai1_pdb.read_text().splitlines()
                  if l.startswith(("ATOM", "TER", "END"))]
    prot_pdb.write_text("\n".join(atom_lines) + "\n")
    if not obabel_protein_pdbqt(prot_pdb, prot_pdbqt):
        print(f"    [obabel ERROR] vina receptor")
        return None
    return prot_pdbqt


def build_ad4zn_receptor(variant: str, chai1_pdb: Path, vdir: Path,
                          transplanted_zn: list[np.ndarray],
                          chai1_heavy: list) -> tuple[Path | None, np.ndarray | None]:
    """
    Build AD4Zn receptor: Chai-1 protein PDBQT + transplanted Zn + Zd dummies.
    Returns (receptor_pdbqt_path, zn_centroid).
    """
    prot_pdb   = vdir / "receptor.pdb"    # already written by build_vina_receptor
    prot_pdbqt = vdir / "_protein_only.pdbqt"

    if not obabel_protein_pdbqt(prot_pdb, prot_pdbqt):
        print(f"    [obabel ERROR] ad4 protein")
        return None, None

    # Strip ROOT/BRANCH tags that obabel adds (invalid for rigid receptor)
    protein_lines = [
        l for l in prot_pdbqt.read_text().splitlines()
        if l.startswith(("ATOM", "HETATM", "REMARK", "TER"))
        and not l.startswith(("ROOT", "BRANCH", "ENDBRANCH", "ENDROOT", "TORSDOF"))
    ]

    # Build Zn and Zd PDBQT records
    serial = 9000
    zn_pdbqt_lines, zd_pdbqt_lines = [], []
    for zn_xyz in transplanted_zn:
        serial += 1
        zn_pdb  = make_hetatm_pdb_line(serial, "ZN", "ZN", "A", serial, *zn_xyz)
        zn_pdbqt_lines.append(hetatm_pdbqt_line(zn_pdb, 2.0, "Zn"))

        zd_xyzs = find_zd_positions(zn_xyz, chai1_heavy)
        for zd_xyz in zd_xyzs:
            serial += 1
            zd_pdb = make_hetatm_pdb_line(serial, "ZD", "ZD", "A", serial, *zd_xyz)
            zd_pdbqt_lines.append(hetatm_pdbqt_line(zd_pdb, 0.0, "Zd"))

    print(f"    Transplanted {len(transplanted_zn)} Zn, "
          f"{len(zd_pdbqt_lines)} Zd dummies")

    all_lines = protein_lines + zn_pdbqt_lines + zd_pdbqt_lines
    ad4_pdbqt = vdir / "receptor_ad4zn.pdbqt"
    ad4_pdbqt.write_text("\n".join(all_lines) + "\n")

    prot_pdbqt.unlink(missing_ok=True)

    zn_centroid = np.mean(transplanted_zn, axis=0) if transplanted_zn else None
    return ad4_pdbqt, zn_centroid


# ── Docking ────────────────────────────────────────────────────────────────────

def parse_vina_score(stdout: str) -> float | None:
    for line in stdout.splitlines():
        if line.strip().startswith("1 "):
            try:
                return float(line.split()[1])
            except (IndexError, ValueError):
                pass
    return None


def run_vina(receptor: Path, center: np.ndarray, vdir: Path) -> float | None:
    cx, cy, cz = center
    out = vdir / "vina_out.pdbqt"
    r = subprocess.run(
        [VINA, "--receptor", str(receptor), "--ligand", str(NITROCEFIN_PDBQT),
         "--center_x", f"{cx:.3f}", "--center_y", f"{cy:.3f}", "--center_z", f"{cz:.3f}",
         "--size_x", str(BOX_SIZE), "--size_y", str(BOX_SIZE), "--size_z", str(BOX_SIZE),
         "--exhaustiveness", str(EXHAUSTIVENESS), "--num_modes", str(NUM_MODES),
         "--out", str(out)],
        capture_output=True, text=True,
    )
    (vdir / "vina_log.txt").write_text(r.stdout + r.stderr)
    score = parse_vina_score(r.stdout)
    if score is not None:
        print(f"    Vina: {score:.2f} kcal/mol")
    else:
        print(f"    [Vina failed] rc={r.returncode} {r.stderr[-100:]}")
    return score


def build_gpf(vdir: Path, maps_dir: Path, ad4_pdbqt: Path,
              center: np.ndarray, lig_types: list[str]) -> Path:
    rec_types = set()
    for line in ad4_pdbqt.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")) and len(line) >= 79:
            t = line[77:79].strip()
            if t:
                rec_types.add(t)
    cx, cy, cz = center
    prefix = "receptor_ad4zn"
    gpf = [
        f"npts {BOX_SIZE*2} {BOX_SIZE*2} {BOX_SIZE*2}",
        f"parameter_file {PARAMDAT}",
        f"gridfld {prefix}.maps.fld",
        "spacing 0.600",
        f"receptor_types {' '.join(sorted(rec_types))}",
        f"ligand_types {' '.join(lig_types)}",
        f"receptor {ad4_pdbqt}",
        f"gridcenter {cx:.3f} {cy:.3f} {cz:.3f}",
        "smooth 0.5",
    ]
    for lt in lig_types:
        gpf.append(f"map {prefix}.{lt}.map")
    gpf += [f"elecmap {prefix}.e.map", f"dsolvmap {prefix}.d.map", "dielectric -0.1465"]
    gpf_path = maps_dir / f"{prefix}.gpf"
    gpf_path.write_text("\n".join(gpf) + "\n")
    return gpf_path


def run_ad4zn(ad4_pdbqt: Path, center: np.ndarray, vdir: Path,
              lig_types: list[str]) -> float | None:
    maps_dir = vdir / "ad4zn_maps"
    if maps_dir.exists():
        shutil.rmtree(maps_dir)
    maps_dir.mkdir()

    gpf = build_gpf(vdir, maps_dir, ad4_pdbqt, center, lig_types)
    r = subprocess.run(
        [AUTOGRID, "-p", str(gpf), "-l", str(maps_dir / "receptor_ad4zn.glg")],
        cwd=str(maps_dir), capture_output=True, text=True,
    )
    if r.returncode != 0:
        print(f"    [autogrid ERROR] {(r.stdout+r.stderr)[-200:]}")
        return None

    maps_prefix = str(maps_dir / "receptor_ad4zn")
    out = vdir / "docked_ad4zn.pdbqt"
    r = subprocess.run(
        [VINA, "--maps", maps_prefix, "--ligand", str(NITROCEFIN_PDBQT),
         "--scoring", "ad4", "--exhaustiveness", str(EXHAUSTIVENESS),
         "--num_modes", str(NUM_MODES), "--out", str(out)],
        capture_output=True, text=True,
    )
    (vdir / "ad4zn_log.txt").write_text(r.stdout + r.stderr)
    score = parse_vina_score(r.stdout)
    if score is not None:
        print(f"    AD4Zn: {score:.2f} kcal/mol")
    else:
        print(f"    [AD4Zn failed] rc={r.returncode} {r.stderr[-100:]}")
    return score


# ── Spearman ───────────────────────────────────────────────────────────────────

def spearman(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    def ranks(v):
        sv = sorted(enumerate(v), key=lambda x: x[1])
        r  = [0.0] * n
        i  = 0
        while i < n:
            j = i
            while j < n - 1 and sv[j+1][1] == sv[j][1]:
                j += 1
            avg = (i + j) / 2 + 1
            for k in range(i, j+1):
                r[sv[k][0]] = avg
            i = j + 1
        return r
    rx, ry = ranks(xs), ranks(ys)
    d2 = sum((a - b)**2 for a, b in zip(rx, ry))
    return 1 - 6 * d2 / (n * (n**2 - 1))


# ── Main ───────────────────────────────────────────────────────────────────────

def main():
    # Load kinetics (all variants including LOW — report all; note confidence)
    kin = {}
    for row in csv.DictReader(open(KINETICS)):
        v = row["variant"]
        if v not in VARIANTS:
            continue
        km   = float(row["km_nitrocefin_uM"])
        kcat = float(row["kcat_nitrocefin_s"])
        kin[v] = {"kcat_km":     kcat / (km * 1e-6),
                  "log_kcat_km": math.log10(kcat / (km * 1e-6)),
                  "km_conf":     row["km_confidence"],
                  "kcat_conf":   row["kcat_confidence"]}

    # Load original crystal docking scores for comparison
    orig = {}
    if ORIG_DOCK.exists():
        raw = json.loads(ORIG_DOCK.read_text())
        for v, d in raw.items():
            if v in VARIANTS:
                orig[v] = {"vina": d.get("vina_dg"), "ad4zn": d.get("ad4zn_dg")}

    lig_types = (LIG_TYPES_FILE.read_text().strip().split()
                 if LIG_TYPES_FILE.exists()
                 else ["C", "A", "OA", "NA", "SA", "HD", "Zd"])

    results = {}

    for variant, info in VARIANTS.items():
        pdb_id   = info["pdb_id"]
        cat_pos  = info["cat_pos"]
        print(f"\n{'='*50}\n[{variant} / {pdb_id}]")

        chai1_pdb   = PLDDT_DIR  / f"{variant}.pdb"
        crystal_pdb = STRUCT_DIR / f"{pdb_id}.pdb"
        vdir = DOCK_DIR / variant
        vdir.mkdir(exist_ok=True)

        if not chai1_pdb.exists():
            print(f"  Chai-1 PDB missing — skip"); continue
        if not crystal_pdb.exists():
            print(f"  Crystal PDB missing — skip"); continue

        # Parse structures
        chai1_ca, chai1_seq   = parse_chai1_ca(chai1_pdb)
        crys_rns, crys_ca, crys_seq = parse_crystal_ca(crystal_pdb)
        chai1_heavy           = parse_chai1_heavy_atoms(chai1_pdb)

        # Catalytic Cα centroid (Chai-1 frame, for Vina box)
        cat_pts = [chai1_ca[p] for p in cat_pos if p in chai1_ca]
        if not cat_pts:
            print(f"  No catalytic Cα found — skip"); continue
        cat_centroid = np.mean(cat_pts, axis=0)

        # Align crystal → Chai-1, transplant Zn
        R, t, n_pairs, align_rmsd = align_crystal_to_chai1(
            crys_rns, crys_ca, crys_seq, chai1_ca, chai1_seq)
        if R is None:
            print(f"  Alignment failed ({n_pairs} pairs) — skip"); continue
        print(f"  Crystal → Chai-1 alignment: {n_pairs} Cα pairs, RMSD={align_rmsd:.2f} Å")

        # Crystal Zn (near chain A centroid in crystal frame)
        crys_centroid = np.mean([crys_ca[r] for r in crys_rns], axis=0)
        crystal_zn    = parse_crystal_zn(crystal_pdb, crys_centroid)
        transplanted  = [apply_rt(R, t, xyz.reshape(1,3))[0] for xyz in crystal_zn]
        print(f"  Crystal Zn found: {len(crystal_zn)}, transplanted to Chai-1 frame")

        # ── Vina ──────────────────────────────────────────────────────────────
        print(f"  [Vina]")
        vina_receptor = build_vina_receptor(variant, chai1_pdb, vdir)
        vina_score = None
        if vina_receptor:
            vina_score = run_vina(vina_receptor, cat_centroid, vdir)

        # ── AD4Zn ─────────────────────────────────────────────────────────────
        print(f"  [AD4Zn]")
        ad4_score, zn_centroid = None, None
        if transplanted:
            ad4_receptor, zn_centroid = build_ad4zn_receptor(
                variant, chai1_pdb, vdir, transplanted, chai1_heavy)
            if ad4_receptor and zn_centroid is not None:
                ad4_score = run_ad4zn(ad4_receptor, zn_centroid, vdir, lig_types)
        else:
            print(f"    No Zn transplanted — AD4Zn skipped")

        results[variant] = {
            "vina_holo":  round(vina_score, 3) if vina_score else None,
            "ad4zn_holo": round(ad4_score, 3)  if ad4_score  else None,
            "n_zn":       len(transplanted),
            "align_rmsd": round(align_rmsd, 3) if align_rmsd else None,
        }

    # ── Report ─────────────────────────────────────────────────────────────────
    print(f"\n{'='*60}")
    print("HOLO DOCKING RESULTS vs kcat/KM\n")

    header = (f"{'Variant':<8} {'kcat/KM':>10} {'Vina_holo':>10} "
              f"{'AD4Zn_holo':>11} {'Vina_crys':>10} {'AD4Zn_crys':>11} "
              f"{'kcat_conf':<10}")
    print(header)
    print("-" * len(header))

    for v in VARIANTS:
        if v not in results or v not in kin:
            continue
        r   = results[v]
        km  = kin[v]
        ov  = orig.get(v, {})
        vh  = f"{r['vina_holo']:.2f}"  if r["vina_holo"]  else "—"
        ah  = f"{r['ad4zn_holo']:.2f}" if r["ad4zn_holo"] else "—"
        vc  = f"{ov.get('vina'):.2f}"  if ov.get("vina")  else "—"
        ac  = f"{ov.get('ad4zn'):.2f}" if ov.get("ad4zn") else "—"
        print(f"{v:<8} {km['kcat_km']:>10.2e} {vh:>10} {ah:>11} "
              f"{vc:>10} {ac:>11}  {km['kcat_conf']}")

    # Spearman
    def corr_row(method_key: str, label: str):
        pairs = [(kin[v]["log_kcat_km"], results[v][method_key])
                 for v in VARIANTS
                 if v in results and v in kin and results[v][method_key] is not None]
        if len(pairs) < 3:
            print(f"  {label}: too few data points"); return
        log_km, scores = zip(*pairs)
        rho = spearman(list(scores), list(log_km))
        print(f"  {label:<28} n={len(pairs)}  ρ = {rho:+.3f}")

    print()
    corr_row("vina_holo",  "Vina  holo   vs log(kcat/KM)")
    corr_row("ad4zn_holo", "AD4Zn holo   vs log(kcat/KM)")
    if orig:
        def corr_orig(key, label):
            pairs = [(kin[v]["log_kcat_km"], orig[v][key])
                     for v in VARIANTS if v in orig and v in kin
                     and orig[v].get(key) is not None]
            if len(pairs) < 3:
                return
            log_km, scores = zip(*pairs)
            rho = spearman(list(scores), list(log_km))
            print(f"  {label:<28} n={len(pairs)}  ρ = {rho:+.3f}")
        corr_orig("vina",  "Vina  crystal vs log(kcat/KM)")
        corr_orig("ad4zn", "AD4Zn crystal vs log(kcat/KM)")

    # Save JSON
    out_json = RESULTS / "holo_docking_summary.json"
    out_json.write_text(json.dumps(
        {"variants": results, "kinetics": {v: kin[v] for v in kin}}, indent=2))
    print(f"\nSummary → {out_json}")


if __name__ == "__main__":
    main()
