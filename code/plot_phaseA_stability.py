import os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pubstyle import set_pub_style, save_all, PALETTE
set_pub_style()

DATA = os.path.expanduser('~/hfpo_da_project/04_md/data')
OUT  = os.path.expanduser('~/hfpo_da_project/05_figures/phaseA_stability')
SYSTEMS = [('HFPO-DA / Human','HFPO-DA_human_6LX4'),
           ('HFPO-DA / Goat','HFPO-DA_goat_AF'),
           ('Fenofibric / Human','Fenofibric_acid_human_6LX4')]
REPS = ['stability_run1','stability_rep2','stability_rep3']

def read_xvg(path):
    xs, ys, xl = [], [], ''
    for line in open(path):
        s = line.strip()
        if s.startswith('@'):
            if 'xaxis' in s and 'label' in s and '"' in s: xl = s.split('"')[1]
            continue
        if s.startswith('#') or not s: continue
        p = s.split()
        try: xs.append(float(p[0])); ys.append(float(p[1]))
        except: pass
    return np.array(xs), np.array(ys), xl

def stack(sysdir, fname, taxis):
    X, Yl = None, []
    for rep in REPS:
        p = os.path.join(sysdir, rep, fname)
        if not os.path.isfile(p): continue
        x, y, xl = read_xvg(p)
        if taxis and 'ps' in xl.lower() and 'ns' not in xl.lower(): x = x/1000.0
        X = x if X is None else X; Yl.append(y)
    if not Yl: return None
    n = min(min(len(y) for y in Yl), len(X))
    return X[:n], np.vstack([y[:n] for y in Yl])

PANELS = [('rmsd_protein.xvg','Protein backbone RMSD',True,'RMSD (nm)'),
          ('rmsd_ligand.xvg','Ligand RMSD',True,'RMSD (nm)'),
          ('rmsf_ca.xvg','C$\\alpha$ RMSF',False,'RMSF (nm)'),
          ('gyrate.xvg','Radius of gyration',True,'$R_g$ (nm)'),
          ('sasa.xvg','SASA',True,'Area (nm$^2$)'),
          ('hbnum.xvg','Protein–ligand H-bonds',True,'Count')]

fig, axes = plt.subplots(2, 3, figsize=(11, 6.2)); axes = axes.ravel()
for ax,(fname,title,taxis,ylab) in zip(axes, PANELS):
    any_data = False
    for label, folder in SYSTEMS:
        res = stack(os.path.join(DATA, folder, 'analysis'), fname, taxis)
        if res is None: continue
        x, Y = res
        m = Y.mean(0); sd = Y.std(0, ddof=1) if Y.shape[0]>1 else np.zeros_like(m)
        c = PALETTE[label]
        ax.plot(x, m, color=c, lw=1.0, label=label)
        ax.fill_between(x, m-sd, m+sd, color=c, alpha=0.20, lw=0, rasterized=True)
        any_data = True
    ax.set_title(title); ax.set_ylabel(ylab)
    ax.set_xlabel('Time (ns)' if taxis else 'Residue')
    if not any_data: ax.text(0.5,0.5,'no data',ha='center',va='center',transform=ax.transAxes)

h,l = axes[0].get_legend_handles_labels()
fig.legend(h,l,loc='upper center',ncol=3,bbox_to_anchor=(0.5,1.03))
fig.tight_layout(rect=[0,0,1,0.96])
save_all(fig, OUT, 'fig_phaseA_stability_overview')
print('PHASE A FIGURE DONE')
