#!/usr/bin/env python3
"""
05_cluster_protein_conformations.py

Cluster 3 × 50 ns GAFF2 TSA-MD replicates by overall protein conformation
using Cα atom coordinates.

Steps:
  1. Load all 3 prod.dcd trajectories; discard first 10% of each.
  2. Align every frame to a reference (first kept frame of rep1) on Cα atoms.
  3. Collect flattened Cα coordinate matrix (N_frames × 3*N_CA).
  4. Scan k=2–15: record k-means inertia (elbow) and silhouette score.
  5. Plot selection curves → clustering_selection.png
  6. Re-run k-means at optimal k (highest silhouette).
  7. Find medoid (frame closest to cluster centroid) for each cluster.
  8. Write aligned medoid PDB files + cluster assignment CSV + time-series plot.
"""

import os
import warnings
warnings.filterwarnings('ignore')

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import MDAnalysis as mda
from MDAnalysis.analysis.align import alignto
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score

# ── paths ──────────────────────────────────────────────────────────────────────
SYSDIR  = "/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3_gaff2"
MDDIR   = "/global/home/hpc4763/RFdiffusion2/TSA_GAFF2_MD/systems/T100_d0_s3"
PRMTOP  = f"{SYSDIR}/system.prmtop"
TRAJS   = [f"{MDDIR}/rep{i}/prod.dcd" for i in (1, 2, 3)]
OUTDIR  = f"{MDDIR}/analysis/clustering"
os.makedirs(OUTDIR, exist_ok=True)

# ── parameters ─────────────────────────────────────────────────────────────────
DISCARD_FRAC = 0.10   # discard first 10% of each replicate
K_RANGE      = range(2, 16)
RANDOM_STATE = 42
N_INIT       = 10     # k-means restarts for stability

CA_SEL = "protein and name CA"

print("=" * 60)
print("GAFF2 TSA-MD Trajectory Clustering (Cα)")
print("=" * 60)

# ── Step 1: set up alignment reference ────────────────────────────────────────
u_ref = mda.Universe(PRMTOP, TRAJS[0])
n_frames_rep1 = len(u_ref.trajectory)
skip_ref = int(n_frames_rep1 * DISCARD_FRAC)
u_ref.trajectory[skip_ref]          # seek to reference frame, hold here
n_ca = u_ref.select_atoms(CA_SEL).n_atoms

print(f"\nReference frame : rep1 frame {skip_ref} "
      f"(first kept after {DISCARD_FRAC*100:.0f}% discard)")
print(f"Cα atoms        : {n_ca}")
print(f"Coordinate dims : {3 * n_ca} per frame")

# ── Step 2: collect aligned Cα coordinates ────────────────────────────────────
print("\nCollecting aligned Cα coordinates...")
coords_list  = []
meta_records = []   # (rep, traj_frame_index, sim_time_ns)

for rep_idx, traj in enumerate(TRAJS, start=1):
    u = mda.Universe(PRMTOP, traj)
    n_frames = len(u.trajectory)
    skip = int(n_frames * DISCARD_FRAC)
    print(f"  rep{rep_idx}: {n_frames} frames total, "
          f"discarding {skip}, keeping {n_frames - skip}")

    ca_mob = u.select_atoms(CA_SEL)

    for ts in u.trajectory[skip:]:
        # superpose this frame onto reference Cα (modifies u in-place)
        alignto(u, u_ref, select=CA_SEL)
        coords_list.append(ca_mob.positions.copy().flatten())
        sim_time_ns = ts.time / 1000.0  # NAMD reports time in ps
        meta_records.append((rep_idx, int(ts.frame), sim_time_ns))

coords  = np.array(coords_list, dtype=np.float32)   # (N, 3*N_CA)
meta_df = pd.DataFrame(meta_records, columns=["rep", "frame", "time_ns"])
N_FRAMES = len(coords)
print(f"\nTotal frames collected : {N_FRAMES}")
print(f"Coordinate matrix      : {coords.shape}")

# ── Step 3: scan k=2..15 ──────────────────────────────────────────────────────
print("\nScanning k=2–15 (k-means, n_init={})...".format(N_INIT))
inertias    = []
silhouettes = []
k_values    = list(K_RANGE)

for k in k_values:
    km = KMeans(n_clusters=k, n_init=N_INIT, random_state=RANDOM_STATE, max_iter=300)
    labels = km.fit_predict(coords)
    inertias.append(km.inertia_)
    sil = silhouette_score(coords, labels, random_state=RANDOM_STATE)
    silhouettes.append(sil)
    print(f"  k={k:2d}  inertia={km.inertia_:.4e}  silhouette={sil:.4f}")

# ── Step 4: selection plot ─────────────────────────────────────────────────────
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
fig.suptitle("k-means Cluster Selection — Protein Cα\n"
             "3 × 50 ns GAFF2 TSA-MD (first 10% discarded)", fontsize=12)

ax1.plot(k_values, inertias, 'o-', color='#2c7bb6', lw=2, ms=6)
ax1.set_xlabel("Number of clusters (k)")
ax1.set_ylabel("Within-cluster sum of squares (inertia)")
ax1.set_title("Elbow curve")
ax1.set_xticks(k_values)
ax1.grid(True, alpha=0.3)

ax2.plot(k_values, silhouettes, 's-', color='#d7191c', lw=2, ms=6)
best_k_idx = int(np.argmax(silhouettes))
best_k     = k_values[best_k_idx]
ax2.axvline(best_k, color='#d7191c', lw=1.5, ls='--', alpha=0.7)
ax2.annotate(
    f"k={best_k}\n(best silhouette = {silhouettes[best_k_idx]:.3f})",
    xy=(best_k, silhouettes[best_k_idx]),
    xytext=(best_k + 1.2, silhouettes[best_k_idx] - 0.015),
    fontsize=9, color='#d7191c',
    arrowprops=dict(arrowstyle='->', color='#d7191c', lw=1.2)
)
ax2.set_xlabel("Number of clusters (k)")
ax2.set_ylabel("Average silhouette coefficient")
ax2.set_title("Silhouette score")
ax2.set_xticks(k_values)
ax2.grid(True, alpha=0.3)

plt.tight_layout()
sel_plot = f"{OUTDIR}/clustering_selection.png"
plt.savefig(sel_plot, dpi=150, bbox_inches='tight')
plt.close()
print(f"\nSelection plot → {sel_plot}")
print(f"Optimal k (highest silhouette): {best_k}")

# ── Step 5: final clustering at best_k ────────────────────────────────────────
print(f"\nFinal k-means with k={best_k} (n_init={N_INIT})...")
km_final     = KMeans(n_clusters=best_k, n_init=N_INIT,
                      random_state=RANDOM_STATE, max_iter=500)
labels_final = km_final.fit_predict(coords)
meta_df["cluster"] = labels_final

print(f"\nCluster composition:")
print(f"  {'Cluster':<10} {'Total':>6}  {'rep1':>5}  {'rep2':>5}  {'rep3':>5}")
for c in range(best_k):
    mask = meta_df.cluster == c
    r1 = ((meta_df.rep == 1) & mask).sum()
    r2 = ((meta_df.rep == 2) & mask).sum()
    r3 = ((meta_df.rep == 3) & mask).sum()
    print(f"  {c:<10} {mask.sum():>6}  {r1:>5}  {r2:>5}  {r3:>5}")

# ── Step 6: extract medoids ────────────────────────────────────────────────────
print("\nExtracting medoid frames (frame nearest to cluster centroid)...")
centers     = km_final.cluster_centers_   # (k, 3*N_CA)
medoid_info = []

for c in range(best_k):
    cluster_mask    = labels_final == c
    cluster_coords  = coords[cluster_mask]
    cluster_indices = np.where(cluster_mask)[0]
    dists = np.linalg.norm(cluster_coords - centers[c], axis=1)
    local_best      = int(np.argmin(dists))
    global_best     = int(cluster_indices[local_best])
    row             = meta_df.loc[global_best]
    medoid_info.append({
        "cluster":   c,
        "global_idx": global_best,
        "rep":        int(row.rep),
        "frame":      int(row.frame),
        "time_ns":    float(row.time_ns),
        "dist_to_center": float(dists[local_best]),
    })
    print(f"  Cluster {c}: global frame {global_best}  "
          f"→ rep{int(row.rep)}, traj-frame {int(row.frame)}, "
          f"{float(row.time_ns):.1f} ns  "
          f"(dist={dists[local_best]:.3f})")

# ── Step 7: write medoid PDB files ────────────────────────────────────────────
print("\nWriting aligned medoid PDB files...")
for info in medoid_info:
    c   = info["cluster"]
    rep = info["rep"]
    frm = info["frame"]
    u   = mda.Universe(PRMTOP, TRAJS[rep - 1])
    u.trajectory[frm]
    alignto(u, u_ref, select=CA_SEL)
    out_pdb = f"{OUTDIR}/cluster_{c:02d}_medoid.pdb"
    with mda.Writer(out_pdb, u.atoms.n_atoms) as W:
        W.write(u.atoms)
    print(f"  → {out_pdb}  (rep{rep}, {info['time_ns']:.1f} ns)")

# ── Step 8: save cluster assignment CSV ───────────────────────────────────────
csv_out = f"{OUTDIR}/cluster_assignments.csv"
meta_df.to_csv(csv_out, index=True, index_label="global_frame")
print(f"\nAssignments CSV → {csv_out}")

# ── Step 9: cluster assignment time-series plot ───────────────────────────────
cluster_colors = plt.cm.tab10(np.linspace(0, 0.9, best_k))

fig, axes = plt.subplots(3, 1, figsize=(12, 7), sharex=False)
fig.suptitle(f"Cluster Assignments Over Time (k={best_k}, Cα)",
             fontsize=13, fontweight='bold')

for ax_idx, rep in enumerate((1, 2, 3)):
    sub = meta_df[meta_df.rep == rep].copy().reset_index(drop=True)
    ax  = axes[ax_idx]
    ax.scatter(sub.time_ns, sub.cluster,
               c=[cluster_colors[c] for c in sub.cluster],
               s=10, alpha=0.65, lw=0)
    ax.set_ylabel(f"Rep {rep}\nCluster", fontsize=10)
    ax.set_yticks(range(best_k))
    ax.set_yticklabels([str(c) for c in range(best_k)])
    ax.set_ylim(-0.5, best_k - 0.5)
    ax.set_xlim(sub.time_ns.min() - 0.5, sub.time_ns.max() + 0.5)
    ax.grid(True, axis='y', alpha=0.25, lw=0.7)

axes[-1].set_xlabel("Simulation time (ns)", fontsize=11)

handles = [
    plt.Line2D([0], [0], marker='o', color='w',
               markerfacecolor=cluster_colors[c], ms=9,
               label=f'Cluster {c}')
    for c in range(best_k)
]
fig.legend(handles=handles, loc='lower right', ncol=best_k,
           fontsize=9, framealpha=0.9,
           bbox_to_anchor=(0.99, 0.01))

plt.tight_layout(rect=[0, 0.04, 1, 1])
assign_plot = f"{OUTDIR}/cluster_assignments.png"
plt.savefig(assign_plot, dpi=150, bbox_inches='tight')
plt.close()
print(f"Assignment plot  → {assign_plot}")

print("\n" + "=" * 60)
print(f"Clustering complete.  Optimal k = {best_k}")
print(f"Output directory: {OUTDIR}")
print("=" * 60)
