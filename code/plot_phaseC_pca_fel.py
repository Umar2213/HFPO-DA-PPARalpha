import os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pubstyle import set_pub_style, save_all, PALETTE
set_pub_style()

DATA = os.path.expanduser('~/hfpo_da_project/04_md/data')
OUT  = os.path.expanduser('~/hfpo_da_project/05_figures/phaseC_pca_fel')
T    = 300.0
kT   = 0.00831446 * T                      # kJ/mol  (set 310.0 if you ran at 310 K)
SYS  = [('HFPO-DA / Human','HFPO-DA_human_6LX4'),
        ('HFPO-DA / Goat','HFPO-DA_goat_AF'),
        ('Fenofibric / Human','Fenofibric_acid_human_6LX4')]

def read_xvg(path):
    xs, ys = [], []
    for line in open(path):
        s=line.strip()
        if not s or s[0] in '@#&': continue
        p=s.split()
        try: xs.append(float(p[0])); ys.append(float(p[1]))
        except: pass
    return np.array(xs), np.array(ys)

fig = plt.figure(figsize=(10.5, 8))
# thin dedicated column (index 2) ONLY for the colorbar -> panels keep full size
gs  = fig.add_gridspec(2, 3, width_ratios=[1.0, 1.0, 0.05],
                       hspace=0.34, wspace=0.42)
axa = fig.add_subplot(gs[0,0]); axb = fig.add_subplot(gs[0,1])
axc = fig.add_subplot(gs[1,0]); axd = fig.add_subplot(gs[1,1])
cax = fig.add_subplot(gs[:,2])

# (a) cumulative variance
for label, folder in SYS:
    f=os.path.join(DATA,folder,'analysis','pca_run1','eigenval.xvg')
    if not os.path.isfile(f): continue
    _, val = read_xvg(f); val = np.clip(val, 0, None)
    pct = 100*val/val.sum(); k = min(10, len(pct))
    axa.plot(range(1,k+1), np.cumsum(pct[:k]), '-o', ms=3, lw=1.2,
             color=PALETTE[label], label=label)
axa.set_xlabel('Principal component'); axa.set_ylabel('Cumulative variance (%)')
axa.set_title('Essential subspace'); axa.legend(loc='lower right'); axa.set_xticks(range(1,11))

# (b-d) FEL
last_im = None
for (label, folder), ax in zip(SYS, [axb, axc, axd]):
    f=os.path.join(DATA,folder,'analysis','pca_run1','2dproj_pc1pc2.xvg')
    if not os.path.isfile(f):
        ax.text(0.5,0.5,'no data',ha='center',va='center',transform=ax.transAxes)
        ax.set_title(label); continue
    pc1, pc2 = read_xvg(f)
    H, xe, ye = np.histogram2d(pc1, pc2, bins=70)
    P = H.T.astype(float); P /= P.sum()
    with np.errstate(divide='ignore'): G = -kT*np.log(P/P.max())
    G[~np.isfinite(G)] = np.nan
    last_im = ax.contourf(G, levels=12, cmap='viridis',
        extent=[xe[0],xe[-1],ye[0],ye[-1]], origin='lower')
    ax.set_xlabel('PC1 (nm)'); ax.set_ylabel('PC2 (nm)'); ax.set_title(label)

if last_im is not None:
    cb = fig.colorbar(last_im, cax=cax); cb.set_label(r'$\Delta$G (kJ/mol)')
save_all(fig, OUT, 'fig_phaseC_pca_fel')
print('PCA/FEL FIGURE DONE (layout fixed)')
