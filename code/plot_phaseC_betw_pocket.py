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
POCKET_HUMAN = [273,276,277,280,314,317,318,321,354,355,440,444,460,464]
pocket_for = lambda f: [r+2 for r in POCKET_HUMAN] if 'goat' in f.lower() else POCKET_HUMAN

def ca_resids(pdb):
    res=[]
    for line in open(pdb):
        if line.startswith(('ATOM','HETATM')) and line[12:16].strip()=='CA':
            try: res.append(int(line[22:26]))
            except ValueError: pass
    return np.array(res)

# inspect communities.txt format (first system only)
cpath = os.path.join(DATA, SYSTEMS[0][1],'analysis','communities.txt')
if os.path.isfile(cpath):
    print('--- communities.txt head ---')
    print('\n'.join(open(cpath).read().splitlines()[:6]))

fig, axes = plt.subplots(3,1, figsize=(7.5,7.8))
for ax,(label,folder) in zip(axes, SYSTEMS):
    adir = os.path.join(DATA, folder,'analysis')
    B = np.load(os.path.join(adir,'betweenness.npy')).ravel()
    resids = ca_resids(os.path.join(adir,'representative','protein_rep.pdb'))
    match = len(resids)==len(B)
    x = resids if match else np.arange(len(B))
    ax.fill_between(x, 0, B, color=PALETTE[label], lw=0)
    pk = pocket_for(folder); idx=[]
    if match:
        idx = [int(np.where(resids==r)[0][0]) for r in pk if r in resids]
        ax.scatter([resids[i] for i in idx], [B[i] for i in idx],
                   s=24, color='black', zorder=5, label='binding pocket')
        for i in sorted(idx, key=lambda i: B[i], reverse=True)[:3]:
            ax.annotate(str(resids[i]), (resids[i], B[i]),
                        textcoords='offset points', xytext=(0,4), ha='center', fontsize=7)
    rng = f'[{resids.min()},{resids.max()}]' if len(resids) else 'NA'
    print(f'{label}: nCA={len(resids)} betw={len(B)} resid_range={rng} pocket_matched={len(idx)}/{len(pk)}')
    ax.set_title(label); ax.set_ylabel('Betweenness')
    ax.set_xlabel('Residue number' if match else 'Node index'); ax.margins(x=0.01)
axes[0].legend(loc='upper right', fontsize=7)
fig.tight_layout()
save_all(fig, OUT, 'fig_phaseC_betw_pocket')
print('BETWEENNESS+POCKET FIGURE DONE')
