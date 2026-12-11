#!/usr/bin/env python3
"""
Active-site figure: best Vina docked pose of DCHM-HOPDA in LigY Chain C.
Produces two panels:
  Left:  3D stick view of the binding pocket (Cα trace + key residues + ligand)
  Right: 2D schematic with H-bond distance annotations

Run: conda run -p ~/anaconda3/envs/deep python ligy_validation/phase2/plot_docking_pose.py
"""
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from mpl_toolkits.mplot3d.art3d import Line3DCollection
from pathlib import Path

PHASE2   = Path(__file__).resolve().parent
PHASE1   = PHASE2.parent / "phase1"
PROTEIN  = PHASE1 / "5VN5_chainC_clean.pdb"
LIGAND   = PHASE2 / "pose_best.pdb"
OUT      = PHASE2 / "docking_pose_activesite.png"

ZN_COORD = np.array([-29.723, 15.556, -28.831])

CATALYTIC = {6:"His6", 8:"His8", 72:"Arg72", 179:"His179",
             190:"Tyr190", 222:"Ser222", 223:"His223",
             234:"Arg234", 282:"Glu282"}

RES_COLOR = {
    "His6":"#1565C0", "His8":"#1565C0", "His179":"#1565C0",
    "Glu282":"#C62828",
    "Arg72":"#2E7D32",  "Arg234":"#558B2F",
    "Tyr190":"#6A1B9A", "Ser222":"#EF6C00", "His223":"#0277BD",
}

ELEM_COLOR = {"C":"#F9A825", "O":"#E53935", "N":"#1565C0",
              "S":"#FDD835", "ZN":"#78909C"}

BOND_CUTOFF = 1.65  # Å


# ── PDB parsing helpers ───────────────────────────────────────────────────────
def parse_atoms(path, record_types=("ATOM","HETATM")):
    atoms = []
    for line in Path(path).read_text().splitlines():
        if not any(line.startswith(r) for r in record_types):
            continue
        name   = line[12:16].strip()
        resname= line[17:20].strip()
        resnum = int(line[22:26]) if line[22:26].strip().lstrip("-").isdigit() else 0
        chain  = line[21]
        x, y, z= float(line[30:38]), float(line[38:46]), float(line[46:54])
        elem   = line[76:78].strip() if len(line) >= 78 else name[0]
        atoms.append({"name":name,"resname":resname,"resnum":resnum,
                      "chain":chain,"xyz":np.array([x,y,z]),"elem":elem})
    return atoms

def bonds_from_atoms(atom_list, cutoff=BOND_CUTOFF):
    coords = np.array([a["xyz"] for a in atom_list])
    bonds  = []
    for i in range(len(atom_list)):
        for j in range(i+1, len(atom_list)):
            if atom_list[i]["elem"]=="H" or atom_list[j]["elem"]=="H":
                continue
            d = np.linalg.norm(coords[i]-coords[j])
            if d < cutoff:
                bonds.append((i, j))
    return bonds

def residue_atoms(all_atoms, resnum, heavy_only=True):
    return [a for a in all_atoms
            if a["resnum"]==resnum and
            (not heavy_only or (a["elem"]!="H" and not a["name"].startswith("H")))]


# ── Load data ─────────────────────────────────────────────────────────────────
prot_atoms = parse_atoms(PROTEIN, ("ATOM",))
lig_atoms  = parse_atoms(LIGAND,  ("ATOM","HETATM"))
lig_atoms  = [a for a in lig_atoms if a["elem"] not in ("H",) and not a["name"].startswith("H")]

# Cα trace (all residues)
ca_atoms = [a for a in prot_atoms if a["name"]=="CA"]
ca_xyz   = np.array([a["xyz"] for a in ca_atoms])

# Pocket Cα: within 15 Å of ZN
pocket_mask = np.linalg.norm(ca_xyz - ZN_COORD, axis=1) < 15
pocket_ca   = ca_xyz[pocket_mask]

# Key residue heavy atoms
key_res_atoms = {}
for rnum, rname in CATALYTIC.items():
    atoms = residue_atoms(prot_atoms, rnum)
    if atoms:
        key_res_atoms[rname] = atoms


# ── 3D view ───────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(18, 8))

# ── Panel A: 3D pocket ────────────────────────────────────────────────────────
ax = fig.add_subplot(121, projection="3d")

# Pocket Cα backbone (thin grey ribbon)
if len(pocket_ca) > 1:
    ax.plot(pocket_ca[:,0], pocket_ca[:,1], pocket_ca[:,2],
            color="#BBBBBB", lw=0.8, alpha=0.6, zorder=1)

# Key residue sticks
for rname, ratoms in key_res_atoms.items():
    color = RES_COLOR.get(rname, "#888888")
    coords = np.array([a["xyz"] for a in ratoms])
    bonds  = bonds_from_atoms(ratoms)
    for i, j in bonds:
        xs = [coords[i,0], coords[j,0]]
        ys = [coords[i,1], coords[j,1]]
        zs = [coords[i,2], coords[j,2]]
        ax.plot(xs, ys, zs, color=color, lw=2.0, alpha=0.9, zorder=3)
    # Label Cα
    ca = next((a for a in ratoms if a["name"]=="CA"), None)
    if ca is not None:
        ax.text(ca["xyz"][0], ca["xyz"][1], ca["xyz"][2]+0.5,
                rname, fontsize=6.5, color=color, fontweight="bold", zorder=10)

# Zn²⁺ sphere
ax.scatter(*ZN_COORD, s=280, c="#78909C", edgecolors="#37474F",
           linewidths=1.5, zorder=8, label="Zn²⁺")
ax.text(ZN_COORD[0]+0.3, ZN_COORD[1]+0.3, ZN_COORD[2]+0.3,
        "Zn²⁺", fontsize=7, color="#37474F", fontweight="bold")

# Ligand sticks
lig_coords = np.array([a["xyz"] for a in lig_atoms])
lig_bonds  = bonds_from_atoms(lig_atoms)
for i, j in lig_bonds:
    mid = (lig_coords[i] + lig_coords[j]) / 2
    # Color each half by element
    for seg, atom_idx in [((lig_coords[i], mid), i), ((mid, lig_coords[j]), j)]:
        elem = lig_atoms[atom_idx]["elem"].upper()
        col  = ELEM_COLOR.get(elem, "#F9A825")
        ax.plot([seg[0][0], seg[1][0]], [seg[0][1], seg[1][1]],
                [seg[0][2], seg[1][2]], color=col, lw=2.5, alpha=1.0, zorder=5)

# Atom dots on ligand heavy atoms
for a in lig_atoms:
    elem = a["elem"].upper()
    col  = ELEM_COLOR.get(elem, "#F9A825")
    ax.scatter(*a["xyz"], s=30, c=col, edgecolors="white", linewidths=0.4, zorder=6)

# H-bond distance lines (dashed)
hbonds = [
    ("Arg72\nNH1", key_res_atoms["Arg72"], "NH1", 2.91),
    ("Glu282\nOE1", key_res_atoms["Glu282"], "OE1", 2.92),
    ("His8\nCD2", key_res_atoms["His8"], "CD2", 3.84),
    ("Tyr190\nOH", key_res_atoms["Tyr190"], "OH", 3.41),
]

for label, ratoms, aname, dist in hbonds:
    res_atom = next((a for a in ratoms if a["name"]==aname), None)
    if res_atom is None:
        continue
    # Find closest ligand atom
    ra = res_atom["xyz"]
    best_la = min(lig_atoms, key=lambda a: np.linalg.norm(a["xyz"]-ra))
    la = best_la["xyz"]
    ax.plot([ra[0], la[0]], [ra[1], la[1]], [ra[2], la[2]],
            "k--", lw=1.0, alpha=0.7, zorder=7)
    mid = (ra + la) / 2
    ax.text(mid[0], mid[1], mid[2], f"{dist:.2f}Å", fontsize=5.5,
            color="#333333", ha="center", zorder=11)

# Set view angle to face the active site pocket
ax.view_init(elev=20, azim=-60)
ax.set_xlabel("X (Å)", fontsize=8)
ax.set_ylabel("Y (Å)", fontsize=8)
ax.set_zlabel("Z (Å)", fontsize=8)
ax.tick_params(labelsize=6)
ax.set_title("3D Active-Site View\n(Vina best pose, ΔG = −6.9 kcal/mol)",
             fontsize=10, fontweight="bold")

# Legend for ligand colors
from matplotlib.lines import Line2D
leg_elements = [
    Line2D([0],[0], color="#F9A825", lw=3, label="Ligand C"),
    Line2D([0],[0], color="#E53935", lw=3, label="Ligand O"),
    Line2D([0],[0], marker="o", color="w", markerfacecolor="#78909C",
           markersize=8, label="Zn²⁺"),
    Line2D([0],[0], linestyle="--", color="black", lw=1, label="H-bond / contact"),
]
ax.legend(handles=leg_elements, fontsize=7, loc="upper left")


# ── Panel B: 2D contact schematic ────────────────────────────────────────────
ax2 = fig.add_subplot(122)
ax2.set_xlim(0, 10)
ax2.set_ylim(0, 10)
ax2.set_aspect("equal")
ax2.axis("off")
ax2.set_title("Active-Site Contact Schematic\n(distances from Vina best pose)",
              fontsize=10, fontweight="bold")

# Draw Zn²⁺ at center
zn_pos = (5.0, 5.0)
zn_circle = plt.Circle(zn_pos, 0.45, color="#78909C", zorder=5)
ax2.add_patch(zn_circle)
ax2.text(*zn_pos, "Zn²⁺", ha="center", va="center",
         fontsize=8, fontweight="bold", color="white", zorder=6)

# Zn²⁺ ligands (inner ring)
zn_ligands = [
    ("His6",  (-45, 1.4),  "#1565C0", "NE2\n2.12Å"),
    ("His8",  ( 10, 1.4),  "#1565C0", "NE2\n2.01Å"),
    ("His179",(110, 1.4),  "#1565C0", "NE2\n2.07Å"),
    ("Glu282",(200, 1.4),  "#C62828", "OE1\n~3.1Å"),
]
for name, (angle_deg, radius), color, contact_label in zn_ligands:
    angle = math.radians(angle_deg)
    rx = zn_pos[0] + radius * math.cos(angle) * 2.2
    ry = zn_pos[1] + radius * math.sin(angle) * 2.2
    box = dict(boxstyle="round,pad=0.3", facecolor=color, alpha=0.25, edgecolor=color)
    ax2.text(rx, ry, name, ha="center", va="center",
             fontsize=8, fontweight="bold", color=color, bbox=box, zorder=4)
    ax2.annotate("", xy=zn_pos, xytext=(rx, ry),
                 arrowprops=dict(arrowstyle="-", color=color, lw=1.8,
                                 linestyle="solid"))
    # coordination label on midpoint
    mx, my = (zn_pos[0]+rx)/2, (zn_pos[1]+ry)/2
    ax2.text(mx, my, contact_label, ha="center", va="center",
             fontsize=5.5, color=color)

# Ligand box
lig_pos = (5.0, 7.8)
lig_box = dict(boxstyle="round,pad=0.5", facecolor="#FFF9C4", edgecolor="#F9A825", lw=2)
ax2.text(*lig_pos, "DCHM-HOPDA\n(best pose)", ha="center", va="center",
         fontsize=9, fontweight="bold", color="#E65100", bbox=lig_box, zorder=4)

# Ligand → Zn²⁺ distance
ax2.annotate("", xy=zn_pos, xytext=lig_pos,
             arrowprops=dict(arrowstyle="-", color="#9E9E9E", lw=1.5, linestyle="dashed"))
ax2.text(5.15, 6.65, "O···Zn\n5.47Å", ha="left", fontsize=6.5, color="#616161")

# Substrate-binding residues
sub_contacts = [
    ("Arg72\nNH1···O",  (2.0, 8.5),  "#2E7D32", "2.91Å", "salt bridge/H-bond"),
    ("Glu282\nOE1···O", (4.0, 9.3),  "#C62828", "2.92Å", "H-bond"),
    ("His8\nCD2···O",   (6.5, 9.3),  "#1565C0", "3.84Å", "H-bond"),
    ("Tyr190\nOH···C",  (8.2, 8.3),  "#6A1B9A", "3.41Å", "H-bond"),
]
for name, pos, color, dist, itype in sub_contacts:
    box = dict(boxstyle="round,pad=0.3", facecolor=color, alpha=0.18, edgecolor=color)
    ax2.text(*pos, name, ha="center", va="center",
             fontsize=7.5, fontweight="bold", color=color, bbox=box, zorder=4)
    ax2.annotate("", xy=lig_pos, xytext=pos,
                 arrowprops=dict(arrowstyle="-", color=color, lw=1.4, linestyle="dashed"))
    mx, my = (lig_pos[0]+pos[0])/2, (lig_pos[1]+pos[1])/2
    ax2.text(mx, my, dist, ha="center", va="bottom", fontsize=6, color=color)

# Not-contacted residues (flagged)
flagged = [
    ("Ser222\n(not contacted)", (1.5, 5.2), "#EF6C00"),
    ("His223\n(not contacted)", (8.5, 5.2), "#0277BD"),
    ("Arg234\n(not contacted\n≥23Å from ZN)", (5.0, 2.2), "#558B2F"),
]
for name, pos, color in flagged:
    box = dict(boxstyle="round,pad=0.3", facecolor="#FAFAFA", edgecolor=color,
               lw=1.2, linestyle="dashed")
    ax2.text(*pos, name, ha="center", va="center",
             fontsize=7, color=color, bbox=box, zorder=3, style="italic")

# Note about Zn exclusion
ax2.text(5.0, 0.4,
         "Note: ZN excluded from Vina receptor → Ser222/His223 contacts\n"
         "near Zn²⁺ not scored; Arg234 outside docking box (z≈−53Å)",
         ha="center", fontsize=6.5, color="#757575", style="italic",
         bbox=dict(boxstyle="round", facecolor="#F5F5F5", edgecolor="#BDBDBD"))

plt.suptitle("LigY (5VN5 Chain C) — DCHM-HOPDA Docking\n"
             "AutoDock Vina, 24×24×24 Å box centered on Zn²⁺, exhaustiveness=16",
             fontsize=11, fontweight="bold", y=1.01)

plt.tight_layout()
plt.savefig(OUT, dpi=180, bbox_inches="tight")
print(f"Saved: {OUT}")
