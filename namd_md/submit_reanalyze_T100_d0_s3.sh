#!/bin/bash
#SBATCH --job-name=analyze_T100_v2
#SBATCH --output=/global/home/hpc4763/RFdiffusion2/namd_md/logs/analyze_T100_v2_%j.out
#SBATCH --error=/global/home/hpc4763/RFdiffusion2/namd_md/logs/analyze_T100_v2_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --account=def-hpcg1830
#SBATCH --time=02:00:00

PYTHON=/global/software/python/anaconda3-2024.06-1/bin/python3
NAMD_MD=/global/home/hpc4763/RFdiffusion2/namd_md
DESIGN=T100_d0_s3
SYSDIR=$NAMD_MD/systems/6E6I_$DESIGN
OUTDIR=$SYSDIR/analysis

echo "Job started: $(date)"
echo "Node: $(hostname)"

# ── Run full analysis using prod_v2.dcd + prod_v2.log ────────────────────────
$PYTHON - <<'PYEOF'
import sys, os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import ListedColormap, BoundaryNorm, Normalize
from matplotlib import cm
import matplotlib.patches as mpatches
import csv as csv_mod
from itertools import combinations
import warnings; warnings.filterwarnings('ignore')

import MDAnalysis as mda
from MDAnalysis.analysis.dssp import DSSP
from MDAnalysis.analysis.rms import RMSD, RMSF
from MDAnalysis.analysis import align as mda_align
from MDAnalysis.lib.distances import calc_angles

DESIGN  = 'T100_d0_s3'
NAMD_MD = '/global/home/hpc4763/RFdiffusion2/namd_md'
SYSDIR  = f'{NAMD_MD}/systems/6E6I_{DESIGN}'
OUTDIR  = f'{SYSDIR}/analysis'
PSF     = f'{SYSDIR}/ionized.psf'
DCD     = f'{SYSDIR}/prod_v2.dcd'
LOG     = f'{SYSDIR}/prod_v2.log'
COLVARS = f'{SYSDIR}/zn_colvars.conf'

os.makedirs(OUTDIR, exist_ok=True)

BG='#f5f8fc'; GRID='#dde5f0'; INK1='#0d1b2a'; INK2='#475c74'; INK3='#8898aa'
ACCENT='#2563eb'; REFCOL='#b45309'; ZN_COL='#c0392b'; RED='#c0392b'; BLUE='#1a56db'

plt.rcParams.update({'font.family':'sans-serif','font.size':10,
    'axes.facecolor':'white','figure.facecolor':BG,
    'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':GRID,'xtick.color':INK3,'ytick.color':INK3,
    'axes.labelcolor':INK2,'axes.grid':True,'axes.grid.axis':'y',
    'grid.color':GRID,'grid.linewidth':0.7})

def styled_ax(ax):
    ax.set_facecolor('white')
    for sp in ax.spines.values(): sp.set_color(GRID)
    ax.tick_params(colors=INK3, labelsize=8.5)
    ax.yaxis.grid(True, color=GRID, linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)

def roll(y, t, w=20):
    k = np.ones(w)/w
    yr = np.convolve(y, k, mode='valid')
    tr = t[w//2: w//2+len(yr)]
    return tr, yr

# ── Parse colvars ─────────────────────────────────────────────────────────────
def parse_colvars(path):
    zn_num = None; his_entries = []
    content = open(path).read()
    colvar_blocks = []
    i = 0
    while i < len(content):
        m = re.search(r'\bcolvar\s*\{', content[i:])
        if not m: break
        start = i + m.end(); depth = 1; j = start
        while j < len(content) and depth > 0:
            if content[j] == '{': depth += 1
            elif content[j] == '}': depth -= 1
            j += 1
        colvar_blocks.append(content[start:j-1])
        i = i + m.start() + 1
    for blk in colvar_blocks:
        name_m = re.search(r'name\s+(\S+)', blk)
        g1_m   = re.search(r'group1\s*\{[^}]*atomNumbers\s+(\d+)', blk)
        g2_m   = re.search(r'group2\s*\{[^}]*atomNumbers\s+(\d+)', blk)
        if name_m and g1_m and g2_m:
            zn_num = int(g1_m.group(1))
            his_entries.append((int(g2_m.group(1)), name_m.group(1)))
    return zn_num, his_entries

zn_atomnum, his_list = parse_colvars(COLVARS)
his_resids = set()
for _, label in his_list:
    m = re.search(r'(?:His|HSD|HSE|HSP)(\d+)', label, re.IGNORECASE)
    if m: his_resids.add(int(m.group(1)))
print(f'Zn atom# {zn_atomnum}, His resids: {sorted(his_resids)}')

# ═══ [1/6] THERMODYNAMICS ════════════════════════════════════════════════════
print('\n[1/6] Thermodynamics...')
u_tmp = mda.Universe(PSF)
total_mass_amu = u_tmp.atoms.total_mass()
step_data = {}
with open(LOG) as f:
    for line in f:
        if not line.startswith('ENERGY:'): continue
        c = line.split(); step = int(c[1])
        if step not in step_data:
            step_data[step] = (float(c[12]), float(c[13]), float(c[17]), float(c[18]))
steps_s    = sorted(step_data)
steps      = np.array(steps_s, dtype=float)
temps      = np.array([step_data[s][0] for s in steps_s])
potentials = np.array([step_data[s][1] for s in steps_s])
pressures  = np.array([step_data[s][2] for s in steps_s])
volumes    = np.array([step_data[s][3] for s in steps_s])
time_ns_t  = steps * 2.0 / 1e6
density    = total_mass_amu * 1.66054 / volumes
print(f'  Steps: {len(steps)}, time {time_ns_t[0]:.2f}–{time_ns_t[-1]:.2f} ns')

with open(f'{OUTDIR}/thermo.csv','w',newline='') as f:
    w = csv_mod.writer(f)
    w.writerow(['step','time_ns','temp_K','pressure_bar','potential_kcalmol','density_gcc'])
    for row in zip(steps.astype(int), time_ns_t, temps, pressures, potentials, density):
        w.writerow([f'{v:.6g}' for v in row])

WT = 50
def roll_t(y): return np.convolve(y,np.ones(WT)/WT,'valid')
def roll_t_x(t): return t[WT//2: WT//2+len(t)-WT+1]
panels = [
    ('Temperature (K)',             temps,      [288,308], 298.0,   '298 K'),
    ('Pressure (bar)',              pressures,  None,      1.01325, '1.013 bar'),
    ('Potential Energy (kcal/mol)', potentials, None,      None,    None),
    ('Density (g/cm³)',             density,    [0.93,1.07], 1.0,  '~1.0 g/cm³'),
]
fig = plt.figure(figsize=(11,10.5),dpi=180); fig.patch.set_facecolor(BG)
gs = gridspec.GridSpec(4,1,hspace=0.44)
fig.text(0.07,0.995,f'Thermodynamic monitoring — 6E6I_{DESIGN} · 50 ns NPT',
         fontsize=11,color=INK1,va='top',fontweight='semibold')
for i,(label,y,ylim,ref,reflabel) in enumerate(panels):
    ax = fig.add_subplot(gs[i])
    ax.set_facecolor('white')
    for sp in ax.spines.values(): sp.set_color(GRID)
    ax.tick_params(colors=INK3,labelsize=8.5)
    ax.yaxis.grid(True,color=GRID,linewidth=0.7,zorder=0); ax.set_axisbelow(True)
    ax.plot(time_ns_t,y,color=(0.145,0.388,0.921,0.15),linewidth=0.5,zorder=3)
    yr=roll_t(y); tr=roll_t_x(time_ns_t)
    ax.plot(tr,yr,color=ACCENT,linewidth=1.8,zorder=4)
    if ref is not None:
        ax.axhline(ref,color=REFCOL,linewidth=1.0,linestyle=(0,(5,4)),zorder=2)
        if reflabel: ax.text(time_ns_t[-1]*0.99,ref,reflabel,fontsize=7.5,color=REFCOL,ha='right',va='bottom')
    if ylim: ax.set_ylim(ylim)
    ax.set_xlim(time_ns_t[0],time_ns_t[-1])
    ax.set_ylabel(label,fontsize=9,color=INK2,labelpad=4)
    if i<3: ax.set_xticklabels([])
    else: ax.set_xlabel('Time (ns)',fontsize=10,color=INK2)
    ax.text(0.01,0.97,f'mean {y.mean():.3g}  ·  σ {y.std():.3g}',
            transform=ax.transAxes,fontsize=7.5,color=INK3,va='top',family='monospace')
fig.savefig(f'{OUTDIR}/thermo_plot.png',dpi=180,facecolor=BG,bbox_inches='tight')
plt.close(fig); print('  Saved thermo_plot.png')

# ═══ LOAD TRAJECTORY ═════════════════════════════════════════════════════════
print('\nLoading trajectory...')
u = mda.Universe(PSF, DCD)
protein  = u.select_atoms('protein')
bb_atoms = u.select_atoms('protein and name N CA C O')
ca_atoms = u.select_atoms('protein and name CA')
n_frames = u.trajectory.n_frames
n_res    = protein.n_residues
time_ns  = np.array([ts.time/1000.0 for ts in u.trajectory])
print(f'  Frames: {n_frames}, residues: {n_res}, time {time_ns[0]:.3f}–{time_ns[-1]:.1f} ns')

# ═══ [2/6] BACKBONE RMSD ═════════════════════════════════════════════════════
print('\n[2/6] Backbone RMSD...')
rmsd_ana = RMSD(bb_atoms, select='protein and name N CA C O', ref_frame=0)
rmsd_ana.run()
rmsd_vals = rmsd_ana.results.rmsd[:,2]
with open(f'{OUTDIR}/rmsd.csv','w',newline='') as f:
    w = csv_mod.writer(f)
    w.writerow(['frame','time_ns','rmsd_A'])
    for i,(t,r) in enumerate(zip(time_ns,rmsd_vals)):
        w.writerow([i,f'{t:.2f}',f'{r:.4f}'])

W=20; tr_r,yr_r = roll(rmsd_vals,time_ns,W)
mean_r=rmsd_vals.mean(); max_r=rmsd_vals.max(); max_f=int(np.argmax(rmsd_vals))
final_r=rmsd_vals[-1]; plat_r=rmsd_vals[n_frames//2:].mean()

fig=plt.figure(figsize=(11,5.5),dpi=180); fig.patch.set_facecolor(BG)
gs2=gridspec.GridSpec(2,1,height_ratios=[5,1.4],hspace=0.12)
fig.text(0.07,0.995,f'Backbone RMSD over 50 ns — 6E6I_{DESIGN}',
         fontsize=11,color=INK1,va='top',fontweight='semibold')
ax_t=fig.add_subplot(gs2[0]); styled_ax(ax_t)
ax_t.plot(time_ns,rmsd_vals,color=(0.145,0.388,0.921,0.20),linewidth=0.6,zorder=3)
ax_t.plot(tr_r,yr_r,color=ACCENT,linewidth=2.0,zorder=4,label='1 ns rolling mean')
ax_t.axhline(2.0,color='#94a3b8',linewidth=0.8,linestyle='--',zorder=2)
ax_t.axhline(2.5,color='#d97706',linewidth=0.8,linestyle='--',zorder=2)
ax_t.axvspan(time_ns[0],5.0,color='#3b82f6',alpha=0.06,zorder=1)
ax_t.scatter([time_ns[max_f]],[max_r],color='#dc2626',s=40,zorder=5)
ax_t.set_xlim(time_ns[0],time_ns[-1]); ax_t.set_ylim(bottom=0)
ax_t.set_ylabel('RMSD (Å)',fontsize=10,color=INK2); ax_t.set_xticklabels([])
ax_t.legend(fontsize=9,loc='lower right')
ax_b=fig.add_subplot(gs2[1]); ax_b.axis('off')
tbl_data=[
    ['Mean',         f'{mean_r:.2f}',  '—',                           '—'],
    ['Max',          f'{max_r:.2f}',   f'{max_f}',                    f'{time_ns[max_f]:.1f}'],
    ['Final',        f'{final_r:.2f}', f'{n_frames-1}',               f'{time_ns[-1]:.1f}'],
    ['Plateau mean', f'{plat_r:.2f}',  f'{n_frames//2}–{n_frames-1}', f'{time_ns[n_frames//2]:.0f}–{time_ns[-1]:.0f}'],
]
tbl=ax_b.table(cellText=tbl_data,colLabels=['Metric','RMSD (Å)','Frame(s)','Time (ns)'],
               cellLoc='center',loc='center',bbox=[0.02,-0.15,0.96,1.15])
tbl.auto_set_font_size(False); tbl.set_fontsize(8.5)
for (r,c),cell in tbl.get_celld().items():
    cell.set_edgecolor(GRID)
    cell.set_facecolor('#e8eef6' if r==0 else 'white')
    cell.set_text_props(color=INK1 if r==0 else INK2)
fig.savefig(f'{OUTDIR}/rmsd_plot.png',dpi=180,facecolor=BG,bbox_inches='tight')
plt.close(fig); print(f'  RMSD mean {mean_r:.2f} ± {rmsd_vals.std():.2f} Å  Saved rmsd_plot.png')

# Delete stale corrected CSV from old discontinuous trajectory
for stale in ['rmsd_corrected.csv']:
    p = f'{OUTDIR}/{stale}'
    if os.path.exists(p): os.remove(p); print(f'  Removed stale {stale}')

# ═══ [3/6] RMSF ══════════════════════════════════════════════════════════════
print('\n[3/6] RMSF...')
print('  Aligning trajectory in memory...')
aligner = mda_align.AlignTraj(u,u,select='protein and name CA',in_memory=True)
aligner.run()
rmsf_ana = RMSF(ca_atoms); rmsf_ana.run()
rmsf_vals = rmsf_ana.results.rmsf
resids    = ca_atoms.resids; resnames = ca_atoms.resnames

with open(f'{OUTDIR}/rmsf.csv','w',newline='') as f:
    w = csv_mod.writer(f)
    w.writerow(['resid','resname','segname','rmsf_A'])
    for rid,rname,rv in zip(resids,resnames,rmsf_vals):
        seg = ca_atoms.select_atoms(f'resid {rid}').segids[0]
        w.writerow([rid,rname,seg,f'{rv:.6f}'])

# Color by VALUE (correct: light=rigid, dark=flexible)
cmap_blues = cm.Blues
norm_rmsf  = Normalize(vmin=0, vmax=rmsf_vals.max())
bar_colors = [ZN_COL if rid in his_resids else cmap_blues(norm_rmsf(rv))
              for rid,rv in zip(resids,rmsf_vals)]
bar_w = max(0.5, min(0.9, 200/len(resids)))

fig_r,(ax,tax)=plt.subplots(2,1,figsize=(14,7),dpi=180,
    gridspec_kw={'height_ratios':[4,1.4],'hspace':0.22})
fig_r.patch.set_facecolor(BG); styled_ax(ax); tax.axis('off')
ax.bar(resids,rmsf_vals,color=bar_colors,width=bar_w,linewidth=0,zorder=3)
ax.axhline(1.0,color='#94a3b8',linewidth=0.9,linestyle='--',zorder=4)
ax.axhline(2.0,color='#d97706',linewidth=0.9,linestyle='--',zorder=4)

peak_labeled_pos = []
def peak_far_enough(rid,sep=8):
    return all(abs(rid-p)>=sep for p in peak_labeled_pos)

for rid in sorted(his_resids):
    if rid in set(resids):
        idx=list(resids).index(rid); rv=rmsf_vals[idx]
        ax.text(rid,rv+rmsf_vals.max()*0.02,f'His{rid}',
                fontsize=7.5,ha='center',va='bottom',color=RED,fontweight='bold')

peaks=sorted([(rv,rid,rn) for rid,rn,rv in zip(resids,resnames,rmsf_vals)
              if rv>2.0 and rid not in his_resids],reverse=True)
for rv,rid,rn in peaks:
    if peak_far_enough(rid):
        ax.text(rid,rv+rmsf_vals.max()*0.02,f'{rn}{rid}',
                fontsize=7,ha='center',va='bottom',color=INK2)
        peak_labeled_pos.append(rid)

ax.set_xlim(resids[0]-1,resids[-1]+1)
ax.set_ylim(bottom=0,top=rmsf_vals.max()*1.22)
ax.set_xlabel('Residue Position',fontsize=10,color=INK2)
ax.set_ylabel('RMSF (Å)',fontsize=10,color=INK2)
ax.set_title(f'Per-residue RMSF — 6E6I_{DESIGN}',fontsize=11,color=INK1,loc='left',pad=8)
ax.text(resids[-1]+0.5,1.0,'1.0 Å',fontsize=7.5,color='#94a3b8',va='center')
ax.text(resids[-1]+0.5,2.0,'2.0 Å',fontsize=7.5,color='#d97706',va='center')
from matplotlib.patches import Patch
ax.legend(handles=[
    Patch(facecolor=cmap_blues(norm_rmsf(rmsf_vals.max()*0.5)),label='RMSF (sequential blue: low → high)'),
    Patch(facecolor=RED,label=f'Zn-coordinating His ({", ".join(f"His{r}" for r in sorted(his_resids))})'),
],fontsize=9,loc='upper left')

max_idx=int(np.argmax(rmsf_vals)); max_rid=resids[max_idx]
max_rn=resnames[max_idx]; max_rv=rmsf_vals[max_idx]
last5=set(resids[-5:]); max_note='C-terminal tail' if max_rid in last5 else ''
tbl_data=[['Mean RMSF',f'{rmsf_vals.mean():.3f}',f'all 1–{resids[-1]}','—'],
          ['Maximum',  f'{max_rv:.3f}',f'{max_rid} ({max_rn})',max_note]]
for rid in sorted(his_resids):
    if rid in set(resids):
        idx=list(resids).index(rid)
        tbl_data.append([f'His{rid} (Zn ligand)',f'{rmsf_vals[idx]:.3f}',f'{rid} (HSD)','Zn-coord.'])
tbl2=tax.table(cellText=tbl_data,colLabels=['Metric','RMSF (Å)','Residue','Note'],
               loc='center',cellLoc='center')
tbl2.auto_set_font_size(False); tbl2.set_fontsize(9.5); tbl2.scale(1,1.5)
for (r,c),cell in tbl2.get_celld().items():
    cell.set_edgecolor(GRID)
    if r==0: cell.set_facecolor('#dde8f5'); cell.set_text_props(fontweight='bold',color=INK1)
    else:
        cell.set_facecolor('white')
        if c==1:
            col=RED if r-1>=2 else BLUE
            cell.set_text_props(color=col,fontweight='bold')
fig_r.savefig(f'{OUTDIR}/rmsf_plot.png',dpi=180,facecolor=BG,bbox_inches='tight')
plt.close('all')
print(f'  RMSF mean {rmsf_vals.mean():.2f} ± {rmsf_vals.std():.2f} Å  Saved rmsf_plot.png')

# ═══ [4/6] RADIUS OF GYRATION ════════════════════════════════════════════════
print('\n[4/6] Radius of gyration...')
rg_vals=[]
for ts in u.trajectory: rg_vals.append(protein.radius_of_gyration())
rg_vals=np.array(rg_vals)
with open(f'{OUTDIR}/rg.csv','w',newline='') as f:
    w=csv_mod.writer(f); w.writerow(['frame','time_ns','rg_A'])
    for i,(t,r) in enumerate(zip(time_ns,rg_vals)): w.writerow([i,f'{t:.2f}',f'{r:.4f}'])
tr_rg,yr_rg=roll(rg_vals,time_ns,W)
fig,ax=plt.subplots(figsize=(11,4.5),dpi=180); fig.patch.set_facecolor(BG); styled_ax(ax)
ax.plot(time_ns,rg_vals,color=(0.145,0.388,0.921,0.20),linewidth=0.6,zorder=3)
ax.plot(tr_rg,yr_rg,color=ACCENT,linewidth=2.0,zorder=4)
ax.axhline(rg_vals.mean(),color=REFCOL,linewidth=1.0,linestyle=(0,(5,4)),zorder=2)
ax.text(time_ns[-1]*0.99,rg_vals.mean()+0.05,f'mean {rg_vals.mean():.2f} Å',
        fontsize=7.5,color=REFCOL,ha='right')
ax.set_xlim(time_ns[0],time_ns[-1]); ax.set_xlabel('Time (ns)',fontsize=10,color=INK2)
ax.set_ylabel('Radius of Gyration (Å)',fontsize=10,color=INK2)
ax.set_title(f'Radius of Gyration — 6E6I_{DESIGN}',fontsize=11,color=INK1,loc='left',pad=10)
ax.text(0.01,0.97,f'mean {rg_vals.mean():.2f} · σ {rg_vals.std():.2f} · range {rg_vals.min():.2f}–{rg_vals.max():.2f} Å',
        transform=ax.transAxes,fontsize=7.5,color=INK3,va='top',family='monospace')
fig.tight_layout()
fig.savefig(f'{OUTDIR}/rg_plot.png',dpi=180,facecolor=BG,bbox_inches='tight')
plt.close(fig); print(f'  Rg mean {rg_vals.mean():.2f} ± {rg_vals.std():.2f} Å  Saved rg_plot.png')

# ═══ [5/6] DSSP ══════════════════════════════════════════════════════════════
print('\n[5/6] DSSP (may take a few minutes)...')
dssp=DSSP(protein); dssp.run()
ss_array=dssp.results.dssp
CODE_MAP={'H':0,'G':0,'I':0,'E':1,'B':1,'T':2,'S':2,'C':3}
ss_num=np.vectorize(lambda c: CODE_MAP.get(c,3))(ss_array)
helix_f=(ss_num==0).mean(axis=1); sheet_f=(ss_num==1).mean(axis=1)
turn_f=(ss_num==2).mean(axis=1);  coil_f=(ss_num==3).mean(axis=1)
with open(f'{OUTDIR}/dssp_content.csv','w',newline='') as f:
    w=csv_mod.writer(f); w.writerow(['frame','time_ns','helix_frac','sheet_frac','turn_frac','coil_frac'])
    for i,t in enumerate(time_ns):
        w.writerow([i,f'{t:.2f}',f'{helix_f[i]:.4f}',f'{sheet_f[i]:.4f}',f'{turn_f[i]:.4f}',f'{coil_f[i]:.4f}'])
COLORS_SS=['#e07a5f','#3d405b','#f2cc8f','#e0e0e0']
CMAP_SS=ListedColormap(COLORS_SS); NORM_SS=BoundaryNorm([-0.5,0.5,1.5,2.5,3.5],ncolors=4)
fig=plt.figure(figsize=(13,8),dpi=180); fig.patch.set_facecolor(BG)
gs3=gridspec.GridSpec(2,1,height_ratios=[3,1.5],hspace=0.35)
fig.suptitle(f'Secondary Structure over Time — 6E6I_{DESIGN}',fontsize=11,color=INK1,x=0.05,ha='left')
ax0=fig.add_subplot(gs3[0]); ax0.set_facecolor('white')
for sp in ax0.spines.values(): sp.set_color(GRID)
ax0.imshow(ss_num.T,aspect='auto',cmap=CMAP_SS,norm=NORM_SS,origin='lower',
           interpolation='nearest',extent=[time_ns[0],time_ns[-1],0.5,n_res+0.5])
ax0.set_ylabel('Residue',fontsize=9,color=INK2); ax0.set_xticklabels([])
ax0.tick_params(colors=INK3,labelsize=8)
patches_ss=[mpatches.Patch(color=COLORS_SS[0],label='Helix (α/3₁₀/π)'),
            mpatches.Patch(color=COLORS_SS[1],label='Sheet (β/bridge)'),
            mpatches.Patch(color=COLORS_SS[2],label='Turn/bend'),
            mpatches.Patch(color=COLORS_SS[3],label='Coil')]
ax0.legend(handles=patches_ss,loc='upper right',fontsize=8,framealpha=0.9,edgecolor=GRID,labelcolor=INK2)
ax1=fig.add_subplot(gs3[1]); styled_ax(ax1)
ax1.plot(time_ns,helix_f*100,color=COLORS_SS[0],linewidth=1.5,label='Helix')
ax1.plot(time_ns,sheet_f*100,color=COLORS_SS[1],linewidth=1.5,label='Sheet')
ax1.plot(time_ns,(turn_f+coil_f)*100,color=INK3,linewidth=1.0,linestyle='--',label='Turn+Coil')
ax1.set_xlim(time_ns[0],time_ns[-1]); ax1.set_ylim(0,100)
ax1.set_xlabel('Time (ns)',fontsize=10,color=INK2); ax1.set_ylabel('Residues (%)',fontsize=9,color=INK2)
ax1.legend(fontsize=8,edgecolor=GRID,labelcolor=INK2,framealpha=0.9)
ax1.text(0.01,0.97,f'Helix {helix_f.mean()*100:.1f}%  ·  Sheet {sheet_f.mean()*100:.1f}%  ·  Coil+Turn {(turn_f+coil_f).mean()*100:.1f}%  (time-averaged)',
         transform=ax1.transAxes,fontsize=7.5,color=INK3,va='top',family='monospace')
fig.savefig(f'{OUTDIR}/dssp_plot.png',dpi=180,facecolor=BG,bbox_inches='tight')
plt.close(fig); print(f'  DSSP: helix {helix_f.mean()*100:.1f}%  sheet {sheet_f.mean()*100:.1f}%  Saved dssp_plot.png')

# ═══ [6/6] ZN ANGLES ═════════════════════════════════════════════════════════
print('\n[6/6] Zn coordination angles...')
zn_ag=u.atoms[[zn_atomnum-1]]
his_ags=[u.atoms[[h-1]] for h,_ in his_list]
his_labels=[lbl for _,lbl in his_list]
pair_idx=list(combinations(range(len(his_ags)),2))
def short_label(lbl):
    parts=lbl.split('–')
    def parse(s):
        m=re.search(r'(?:His|HSD|HSE|HSP)(\d+)',s,re.IGNORECASE)
        return f'His{m.group(1)}' if m else s
    return '–'.join(parse(p) for p in parts)
pair_labels_short=[short_label(f'{his_labels[a]}–{his_labels[b]}') for a,b in pair_idx]
n_pairs=len(pair_idx)
angles=np.zeros((n_frames,n_pairs))
for fi,ts in enumerate(u.trajectory):
    p_zn=zn_ag.positions[0]; his_pos=[ag.positions[0] for ag in his_ags]
    for pi,(a,b) in enumerate(pair_idx):
        angles[fi,pi]=np.degrees(calc_angles(his_pos[a],p_zn,his_pos[b],box=None))
with open(f'{OUTDIR}/zn_angles.csv','w',newline='') as f:
    w=csv_mod.writer(f); w.writerow(['frame','time_ns']+pair_labels_short)
    for i,t in enumerate(time_ns):
        w.writerow([i,f'{t:.2f}']+[f'{angles[i,p]:.3f}' for p in range(n_pairs)])
COLORS3=['#2563eb','#059669','#7c3aed']
fig=plt.figure(figsize=(11,8.5),dpi=180); fig.patch.set_facecolor(BG)
gs4=gridspec.GridSpec(2,1,height_ratios=[2.5,1.2],hspace=0.38)
fig.text(0.07,0.995,f'Zn Coordination Angles — 6E6I_{DESIGN} · geometry check',
         fontsize=11,color=INK1,va='top',fontweight='semibold')
ax_ang=fig.add_subplot(gs4[0]); styled_ax(ax_ang)
for pi,(lbl,col) in enumerate(zip(pair_labels_short,COLORS3)):
    ang=angles[:,pi]
    ax_ang.plot(time_ns,ang,color=col,alpha=0.18,linewidth=0.6,zorder=3)
    tr_a,yr_a=roll(ang,time_ns,W)
    ax_ang.plot(tr_a,yr_a,color=col,linewidth=2.0,zorder=4,
                label=f'{lbl}  ({ang.mean():.1f}°±{ang.std():.1f}°)')
ax_ang.axhline(120.0,color='#64748b',linewidth=1.0,linestyle=(0,(5,4)),zorder=2)
ax_ang.text(time_ns[-1]*0.99,121.5,'Trigonal ideal (120°)',fontsize=7.5,color='#64748b',ha='right')
ax_ang.set_xlim(time_ns[0],time_ns[-1]); ax_ang.set_ylim(50,185)
ax_ang.set_ylabel('Angle (°)',fontsize=10,color=INK2); ax_ang.set_xticklabels([])
ax_ang.legend(fontsize=8.5,edgecolor=GRID,labelcolor=INK2,framealpha=0.92,loc='lower right')
ax_hist=fig.add_subplot(gs4[1]); styled_ax(ax_hist)
bins=np.linspace(50,185,55)
for pi,(lbl,col) in enumerate(zip(pair_labels_short,COLORS3)):
    ang=angles[:,pi]
    ax_hist.hist(ang,bins=bins,color=col,alpha=0.4,zorder=3,label=lbl)
    ax_hist.axvline(ang.mean(),color=col,linewidth=1.5,linestyle='--',zorder=4)
ax_hist.axvline(120.0,color='#64748b',linewidth=1.2,linestyle=(0,(3,3)),zorder=5)
ax_hist.set_xlabel('Angle (°)',fontsize=10,color=INK2); ax_hist.set_ylabel('Count',fontsize=9,color=INK2)
ax_hist.set_xlim(50,185); ax_hist.legend(fontsize=8,edgecolor=GRID,labelcolor=INK2,framealpha=0.92)
fig.savefig(f'{OUTDIR}/zn_angles_plot.png',dpi=180,facecolor=BG,bbox_inches='tight')
plt.close(fig)
for pi,lbl in enumerate(pair_labels_short):
    ang=angles[:,pi]; print(f'  {lbl}: {ang.mean():.1f}° ± {ang.std():.1f}°')
print('  Saved zn_angles_plot.png')
print(f'\nAll analyses complete. Output: {OUTDIR}/')
PYEOF

echo ""
echo "Job finished: $(date)"
echo "Analysis outputs:"
ls -lh $OUTDIR/
