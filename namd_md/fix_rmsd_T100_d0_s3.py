#!/usr/bin/env python3
"""
Recompute RMSD for 6E6I_T100_d0_s3 from three DCD segments with correct timestamps.

Segments:
  prod.dcd      — 0.05 – 11.00 ns,  dt=50 ps (timestep=2 fs, dcdfreq=25000)
  prod_gpu.dcd  — 5.525 – 19.5 ns,  dt=25 ps (timestep=1 fs, dcdfreq=25000)
  prod_gpu2.dcd — 39.05 – 50.00 ns, dt=50 ps (timestep=2 fs, dcdfreq=25000)

Strategy:
  - Use prod.dcd in full (0–11 ns)
  - Use prod_gpu.dcd only for frames with t > 11 ns (avoids double-counting overlap)
  - Use prod_gpu2.dcd in full (39–50 ns)
  - ~20 ns gap from 19.5 to 39 ns is real missing data — shown as shaded region in plot
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np
import pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path

SYSDIR = Path('/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3')
OUTDIR = SYSDIR / 'analysis'
PSF    = SYSDIR / 'ionized.psf'

import MDAnalysis as mda
from MDAnalysis.analysis import rms

BG='#f5f8fc'; GRID='#dde5f0'; INK='#0d1b2a'; INK2='#475c74'; INK3='#8898aa'
BLUE='#1a56db'; BLUE_LT='#93c5fd'; ORANGE='#d97706'
EQUIL_NS = 5.0

plt.rcParams.update({
    'font.family':'sans-serif','font.size':10,
    'axes.facecolor':'white','figure.facecolor':BG,
    'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':GRID,'xtick.color':INK3,'ytick.color':INK3,
    'axes.labelcolor':INK2,'axes.grid':True,'axes.grid.axis':'y',
    'grid.color':GRID,'grid.linewidth':0.7,
    'legend.frameon':True,'legend.framealpha':0.92,'legend.edgecolor':GRID,
})

# ── helper: compute backbone RMSD for one DCD ────────────────────────────────
def compute_rmsd(psf, dcd, ref_positions=None):
    """Returns (times_ns, rmsd_A, ref_positions)."""
    u = mda.Universe(str(psf), str(dcd))
    bb = u.select_atoms('backbone')
    n  = u.trajectory.n_frames

    if ref_positions is None:
        u.trajectory[0]
        ref_positions = bb.positions.copy()

    times = np.zeros(n)
    rmsd  = np.zeros(n)

    for i, ts in enumerate(u.trajectory):
        times[i] = ts.time / 1000.0  # fs → ns
        cur = bb.positions.copy()
        # Kabsch
        mob_c = cur  - cur.mean(0)
        ref_c = ref_positions - ref_positions.mean(0)
        H = mob_c.T @ ref_c
        U, _, Vt = np.linalg.svd(H)
        if np.linalg.det(Vt.T @ U.T) < 0: Vt[-1] *= -1
        R = Vt.T @ U.T
        aligned = (R @ mob_c.T).T
        diff = aligned - ref_c
        rmsd[i] = np.sqrt((diff**2).sum(1).mean())

        if i % 100 == 0:
            print(f'  {dcd.name} frame {i}/{n}  t={times[i]:.2f} ns', flush=True)

    return times, rmsd, ref_positions

# ── compute each segment ──────────────────────────────────────────────────────
print('=== Segment 1: prod.dcd (0–11 ns) ===', flush=True)
t1, r1, ref = compute_rmsd(PSF, SYSDIR/'prod.dcd')

print('\n=== Segment 2: prod_gpu.dcd (5.5–19.5 ns, keep >11 ns only) ===', flush=True)
t2_all, r2_all, _ = compute_rmsd(PSF, SYSDIR/'prod_gpu.dcd', ref)
mask2 = t2_all > 11.0
t2, r2 = t2_all[mask2], r2_all[mask2]
print(f'  Kept {mask2.sum()} frames ({t2[0]:.3f}–{t2[-1]:.3f} ns)', flush=True)

print('\n=== Segment 3: prod_gpu2.dcd (39–50 ns) ===', flush=True)
t3, r3, _ = compute_rmsd(PSF, SYSDIR/'prod_gpu2.dcd', ref)

# ── concatenate ───────────────────────────────────────────────────────────────
times = np.concatenate([t1, t2, t3])
rmsd  = np.concatenate([r1, r2, r3])
frames = np.arange(len(times))

GAP_START = t2[-1]   # ~19.5 ns
GAP_END   = t3[0]    # ~39.05 ns

print(f'\nTotal frames: {len(times)}', flush=True)
print(f'Covered: 0–{t2[-1]:.2f} ns  +  {t3[0]:.2f}–{t3[-1]:.2f} ns', flush=True)
print(f'Gap: {GAP_START:.2f} – {GAP_END:.2f} ns  ({GAP_END-GAP_START:.2f} ns missing)', flush=True)

# ── save corrected CSV ────────────────────────────────────────────────────────
df = pd.DataFrame({'frame': frames, 'time_ns': times, 'rmsd_A': rmsd,
                   'segment': (['prod']*len(t1) + ['prod_gpu']*len(t2) + ['prod_gpu2']*len(t3))})
df.to_csv(OUTDIR/'rmsd_corrected.csv', index=False)
print(f'Saved rmsd_corrected.csv', flush=True)

# ── rolling mean per segment (avoids bridging the gap) ───────────────────────
def seg_smooth(t, r, win_ns=1.0):
    """Time-based rolling mean within a segment."""
    s = pd.Series(r, index=pd.Index(t))
    dt = np.median(np.diff(t))
    win = max(1, int(round(win_ns / dt)))
    return pd.Series(r).rolling(win, center=True, min_periods=1).mean().values

sm1 = seg_smooth(t1, r1)
sm2 = seg_smooth(t2, r2)
sm3 = seg_smooth(t3, r3)

# ── statistics (plateau = t > 10% of total covered time) ─────────────────────
all_r_post_equil = np.concatenate([r1[t1>EQUIL_NS], r2[t2>EQUIL_NS], r3[t3>EQUIL_NS]])
all_t_post_equil = np.concatenate([t1[t1>EQUIL_NS], t2[t2>EQUIL_NS], t3[t3>EQUIL_NS]])
max_idx_all = int(rmsd.argmax())

stats = {
    'Mean RMSD':    (rmsd.mean(),   '–',   '–'),
    'Maximum':      (rmsd[max_idx_all], max_idx_all, f'{times[max_idx_all]:.2f}'),
    'Final':        (rmsd[-1],      frames[-1], f'{times[-1]:.2f}'),
    'Plateau mean\n(t>5 ns)': (all_r_post_equil.mean(), f'{all_t_post_equil[0]:.1f}–{all_t_post_equil[-1]:.1f}', '—'),
}

# ── plot ──────────────────────────────────────────────────────────────────────
fig, (ax, tax) = plt.subplots(2, 1, figsize=(11, 8.5), facecolor=BG,
                               gridspec_kw={'height_ratios': [4, 1], 'hspace': 0.18})

ax.axvspan(0, EQUIL_NS, color='#e2e8f0', alpha=0.5, zorder=0, label='Equilibration')
ax.axvspan(GAP_START, GAP_END, color='#fef3c7', alpha=0.6, zorder=0, label=f'Missing data\n({GAP_START:.1f}–{GAP_END:.1f} ns)')
ax.axhline(2.0, color='#6b7280', lw=1.0, ls='--', label='2.0 Å', zorder=1)
ax.axhline(3.0, color=ORANGE,    lw=1.0, ls='--', label='3.0 Å', zorder=1)

# Raw data — three segments
for t, r, lbl in [(t1, r1, 'prod'), (t2, r2, 'prod_gpu (>11 ns)'), (t3, r3, 'prod_gpu2')]:
    ax.plot(t, r, color=BLUE_LT, lw=0.5, alpha=0.30, zorder=2)

# Rolling mean — three segments
ax.plot(t1, sm1, color=BLUE, lw=1.8, zorder=3, label='1 ns rolling mean')
ax.plot(t2, sm2, color=BLUE, lw=1.8, zorder=3)
ax.plot(t3, sm3, color=BLUE, lw=1.8, zorder=3)

# Max marker
ax.scatter([times[max_idx_all]], [rmsd[max_idx_all]], color=ORANGE, s=30, zorder=5, clip_on=False)

ax.set_xlim(0, 50); ax.set_ylim(bottom=0)
_, yhi = ax.get_ylim()
ax.text(0.25, yhi*0.97, 'Equilibration', fontsize=8, color=INK3, va='top')
ax.text((GAP_START+GAP_END)/2, yhi*0.6, f'~{GAP_END-GAP_START:.0f} ns\nmissing', fontsize=7.5,
        color='#92400e', ha='center', va='center', style='italic')

ax.set_xlabel('Time (ns)', fontsize=11)
ax.set_ylabel('RMSD (Å)', fontsize=11)
ax.legend(loc='lower right', fontsize=8.5, ncol=2)
ax.set_title('Backbone RMSD — 6E6I_T100_d0_s3  |  Corrected (3 segments)', fontsize=12,
             loc='left', pad=8, color=INK, fontweight='bold')

# Table
tax.axis('off')
tbl_data = [
    ['Mean RMSD',       f'{rmsd.mean():.3f}',             '–',         '0–50 ns (excl. gap)'],
    ['Maximum',         f'{rmsd[max_idx_all]:.3f}',        f'{max_idx_all}', f'{times[max_idx_all]:.2f}'],
    ['Final (50 ns)',   f'{rmsd[-1]:.3f}',                 f'{frames[-1]}', f'{times[-1]:.2f}'],
    ['Plateau mean\n(t>5 ns)', f'{all_r_post_equil.mean():.3f}', '–',  '5–19.5 + 39–50 ns'],
]
tbl = tax.table(cellText=tbl_data,
                colLabels=['Metric', 'RMSD (Å)', 'Frame', 'Time (ns)'],
                loc='center', cellLoc='center')
tbl.auto_set_font_size(False); tbl.set_fontsize(9.5); tbl.scale(1, 1.5)
for (r, c), cell in tbl.get_celld().items():
    cell.set_edgecolor(GRID)
    if r == 0:
        cell.set_facecolor('#dde8f5'); cell.set_text_props(fontweight='bold', color=INK)
    else:
        cell.set_facecolor('white')
        if c == 1: cell.set_text_props(color=BLUE, fontweight='bold')

fig.savefig(OUTDIR/'rmsd_plot.png', dpi=150, bbox_inches='tight', facecolor=BG)
plt.close(fig)
print('Saved rmsd_plot.png', flush=True)
print('Done.', flush=True)
