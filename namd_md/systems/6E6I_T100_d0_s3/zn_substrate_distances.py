import warnings; warnings.filterwarnings('ignore')
import numpy as np
from pathlib import Path
import MDAnalysis as mda
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import csv

SYSDIR = Path('/global/home/hpc4763/RFdiffusion2/namd_md/systems/6E6I_T100_d0_s3')
u = mda.Universe(str(SYSDIR/'ionized.psf'), str(SYSDIR/'prod_v2.dcd'))
N = u.trajectory.n_frames

zn_sel   = u.select_atoms('resname ZN2 and name ZN')
o_sels   = {name: u.select_atoms(f'resname HVS and name {name}')
            for name in ['O05','O07','O08','O11']}

time_ns = np.zeros(N)
dists   = {k: np.zeros(N) for k in o_sels}

for i, ts in enumerate(u.trajectory):
    time_ns[i] = ts.time / 1000.0
    zn_pos = zn_sel.positions[0]
    for name, ag in o_sels.items():
        dists[name][i] = np.linalg.norm(ag.positions[0] - zn_pos)

# Save CSV
with open(SYSDIR/'analysis'/'zn_substrate_dist.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['frame','time_ns','Zn_O05','Zn_O07','Zn_O08','Zn_O11'])
    for i in range(N):
        w.writerow([i, f'{time_ns[i]:.2f}'] +
                   [f'{dists[k][i]:.3f}' for k in ['O05','O07','O08','O11']])

# --- Plot ---
BG='#f5f8fc'; GRID='#dde5f0'; INK1='#0d1b2a'; INK2='#475c74'; INK3='#8898aa'
COLS = {'O05':'#e63946','O07':'#457b9d','O08':'#2a9d8f','O11':'#e9c46a'}
LABELS = {
    'O05': 'O05 — α-keto carbonyl',
    'O07': 'O07 — carboxylate',
    'O08': 'O08 — carboxylate',
    'O11': 'O11 — C10 hydroxyl',
}

plt.rcParams.update({'font.family':'sans-serif','font.size':10,
    'axes.facecolor':'white','figure.facecolor':BG,
    'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':GRID,'axes.grid':True,'axes.grid.axis':'y',
    'grid.color':GRID,'grid.linewidth':0.7})

fig = plt.figure(figsize=(12,7), dpi=180); fig.patch.set_facecolor(BG)
gs  = gridspec.GridSpec(2,1, height_ratios=[3,1.3], hspace=0.30)
fig.text(0.05,0.99,'Zn²⁺ – Substrate oxygen distances over 50 ns — 6E6I_T100_d0_s3',
         fontsize=11,color=INK1,va='top',fontweight='semibold')

ax = fig.add_subplot(gs[0])
ax.set_facecolor('white')
for sp in ax.spines.values(): sp.set_color(GRID)

W = 20
def roll(y): return np.convolve(y, np.ones(W)/W, 'valid')
def roll_t(t): return t[W//2: W//2+len(t)-W+1]

for name in ['O05','O07','O08','O11']:
    d = dists[name]
    ax.plot(time_ns, d, color=COLS[name], alpha=0.18, linewidth=0.6)
    ax.plot(roll_t(time_ns), roll(d), color=COLS[name], linewidth=2.0,
            label=f'{LABELS[name]}  (mean {d.mean():.2f} ± {d.std():.2f} Å)')

# Coordination threshold
ax.axhline(2.5, color='#64748b', linewidth=1.2, linestyle='--', zorder=2)
ax.text(time_ns[-1]*0.99, 2.55, 'coord. threshold 2.5 Å',
        fontsize=8, color='#64748b', ha='right')
ax.axvspan(25, 50, color='#3b82f6', alpha=0.05, label='plateau (≥25 ns)')

ax.set_xlim(0, 50); ax.set_ylim(0, 12)
ax.set_ylabel('Zn – O distance (Å)', fontsize=10, color=INK2)
ax.set_xticklabels([])
ax.legend(fontsize=8.5, loc='upper right', edgecolor=GRID)

# Fraction of time bidentate (O05 AND O07/O08 < 2.5 Å simultaneously)
bidentate = ((dists['O05'] < 2.5) & ((dists['O07'] < 2.5) | (dists['O08'] < 2.5)))
monodentate = (~bidentate) & ((dists['O07'] < 2.5) | (dists['O08'] < 2.5) | (dists['O05'] < 2.5))
neither  = ~bidentate & ~monodentate

# Summary table
ax2 = fig.add_subplot(gs[1]); ax2.axis('off')
plat = time_ns >= 25.0
rows = [
    ['Bidentate (O05 + O07/O08 < 2.5 Å)', 
     f'{bidentate.mean()*100:.1f}%', f'{bidentate[plat].mean()*100:.1f}%'],
    ['Monodentate only (one O < 2.5 Å)',
     f'{monodentate.mean()*100:.1f}%', f'{monodentate[plat].mean()*100:.1f}%'],
    ['No substrate coordination',
     f'{neither.mean()*100:.1f}%', f'{neither[plat].mean()*100:.1f}%'],
    ['Mean Zn–O05',f'{dists["O05"].mean():.2f} Å',f'{dists["O05"][plat].mean():.2f} Å'],
    ['Mean Zn–O08',f'{dists["O08"].mean():.2f} Å',f'{dists["O08"][plat].mean():.2f} Å'],
]
tbl = ax2.table(cellText=rows,
                colLabels=['Coordination mode','All trajectory','Plateau (≥25 ns)'],
                cellLoc='center', loc='center')
tbl.auto_set_font_size(False); tbl.set_fontsize(9); tbl.scale(1, 1.6)
for (r,c), cell in tbl.get_celld().items():
    cell.set_edgecolor(GRID)
    cell.set_facecolor('#dde8f5' if r==0 else 'white')
    if r==0: cell.set_text_props(fontweight='bold', color=INK1)
    elif r==1 and c>0:
        val = float(rows[r-1][c].replace('%','').replace(' Å',''))
        cell.set_text_props(color='#059669' if val>5 else '#dc2626', fontweight='bold')

ax2.set_title('Zn coordination statistics', fontsize=9, color=INK2, loc='left', pad=4)

fig.savefig(SYSDIR/'analysis'/'zn_substrate_dist.png', dpi=180, facecolor=BG, bbox_inches='tight')
print('Saved zn_substrate_dist.png')

# Print summary
print(f'\nCoordination summary:')
print(f'  Bidentate     (O05 AND O07/O08 < 2.5 Å): {bidentate.mean()*100:.1f}% all  |  {bidentate[plat].mean()*100:.1f}% plateau')
print(f'  Monodentate   (one O < 2.5 Å):           {monodentate.mean()*100:.1f}% all  |  {monodentate[plat].mean()*100:.1f}% plateau')
print(f'  No coord.     (neither < 2.5 Å):         {neither.mean()*100:.1f}% all  |  {neither[plat].mean()*100:.1f}% plateau')
print(f'\n  Mean Zn-O05: {dists["O05"].mean():.2f} A  (range {dists["O05"].min():.2f}-{dists["O05"].max():.2f} A)')
print(f'  Mean Zn-O07: {dists["O07"].mean():.2f} A  (range {dists["O07"].min():.2f}-{dists["O07"].max():.2f} A)')
print(f'  Mean Zn-O08: {dists["O08"].mean():.2f} A  (range {dists["O08"].min():.2f}-{dists["O08"].max():.2f} A)')
