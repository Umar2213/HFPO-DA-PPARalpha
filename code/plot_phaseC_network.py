import os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pubstyle import set_pub_style, save_all, PALETTE
set_pub_style()

DATA = os.path.expanduser('~/hfpo_da_project/04_md/data')
OUT  = os.path.expanduser('~/hfpo_da_project/05_figures/phaseC_network')
SYSTEMS = [('HFPO-DA / Human','HFPO-DA_human_6LX4'),
           ('HFPO-DA / Goat','HFPO-DA_goat_AF'),
           ('Fenofibric / Human','Fenofibric_acid_human_6LX4')]

def load(folder, fname):
    p = os.path.join(DATA, folder, 'analysis', fname)
    return np.load(p, allow_pickle=True) if os.path.isfile(p) else None

dccm, betw = {}, {}
for label, folder in SYSTEMS:
    adir = os.path.join(DATA, folder, 'analysis')
    print(f'\n=== {label} : {adir}')
    print('   files:', ', '.join(sorted(os.listdir(adir))) if os.path.isdir(adir) else 'MISSING')
    D, B = load(folder,'dccm.npy'), load(folder,'betweenness.npy')
    dccm[label], betw[label] = D, B
    if D is not None: print(f'   dccm shape={D.shape} range=[{D.min():.2f},{D.max():.2f}]')
    if B is not None:
        Bv = np.asarray(B).ravel(); t = np.argsort(Bv)[::-1][:5]
        print(f'   betweenness shape={Bv.shape} top5 idx={list(map(int,t))} vals={[round(float(Bv[i]),3) for i in t]}')

# --- DCCM heatmaps ---
fig, axes = plt.subplots(1, 3, figsize=(12, 4.2)); im=None
for ax,(label,_) in zip(axes, SYSTEMS):
    D = dccm[label]
    if D is None or np.ndim(D)!=2 or D.shape[0]!=D.shape[1]:
        ax.text(0.5,0.5,'no/non-square\nDCCM',ha='center',va='center',transform=ax.transAxes)
        ax.set_title(label); continue
    im = ax.imshow(D, cmap='RdBu_r', vmin=-1, vmax=1, origin='lower',
                   interpolation='nearest', aspect='equal', rasterized=True)
    ax.set_title(label); ax.set_xlabel('Residue index'); ax.set_ylabel('Residue index')
if im is not None:
    cb = fig.colorbar(im, ax=axes, fraction=0.025, pad=0.02)
    cb.set_label(r'Cross-correlation $C_{ij}$')
save_all(fig, OUT, 'fig_phaseC_dccm'); print('\nDCCM HEATMAPS DONE')

# --- betweenness profiles ---
fig, axes = plt.subplots(3, 1, figsize=(7, 7))
for ax,(label,_) in zip(axes, SYSTEMS):
    B = betw[label]
    if B is None:
        ax.text(0.5,0.5,'no betweenness',ha='center',va='center',transform=ax.transAxes)
        ax.set_title(label); continue
    Bv = np.asarray(B).ravel(); x = np.arange(len(Bv))
    ax.fill_between(x, 0, Bv, color=PALETTE[label], alpha=0.85, lw=0)
    for i in np.argsort(Bv)[::-1][:5]:
        ax.annotate(str(int(i)),(i,Bv[i]),textcoords='offset points',
                    xytext=(0,3),ha='center',fontsize=7)
    ax.set_title(label); ax.set_ylabel('Betweenness'); ax.set_xlabel('Node index')
fig.tight_layout()
save_all(fig, OUT, 'fig_phaseC_betweenness'); print('BETWEENNESS PROFILES DONE')
