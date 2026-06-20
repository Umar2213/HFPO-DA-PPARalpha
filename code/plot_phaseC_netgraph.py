import os, re, ast, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from pubstyle import set_pub_style, save_all
set_pub_style()

DATA = os.path.expanduser('~/hfpo_da_project/04_md/data')
OUT  = os.path.expanduser('~/hfpo_da_project/05_figures/phaseC_network')
SYSTEMS = [('HFPO-DA / Human','HFPO-DA_human_6LX4'),
           ('HFPO-DA / Goat','HFPO-DA_goat_AF'),
           ('Fenofibric / Human','Fenofibric_acid_human_6LX4')]
POCKET_HUMAN = [273,276,277,280,314,317,318,321,354,355,440,444,460,464]
pocket_for = lambda f: [r+2 for r in POCKET_HUMAN] if 'goat' in f.lower() else POCKET_HUMAN
CONTACT = 8.0   # Angstrom CA-CA contact cutoff for edges

def ca(pdb):
    xyz, res = [], []
    for line in open(pdb):
        if line.startswith(('ATOM','HETATM')) and line[12:16].strip()=='CA':
            try:
                xyz.append([float(line[30:38]),float(line[38:46]),float(line[46:54])])
                res.append(int(line[22:26]))
            except ValueError: pass
    return np.array(xyz), np.array(res)

def communities(path, n):
    cid = np.full(n, -1)
    for line in open(path):
        m = re.match(r'community\s+(\d+):\s*(\[.*\])', line.strip())
        if m:
            c = int(m.group(1))
            for node in ast.literal_eval(m.group(2)):
                if 0 <= node < n: cid[node] = c
    return cid

fig, axes = plt.subplots(1, 3, figsize=(13, 4.6))
for ax,(label,folder) in zip(axes, SYSTEMS):
    adir = os.path.join(DATA, folder,'analysis')
    B = np.load(os.path.join(adir,'betweenness.npy')).ravel()
    xyz, resids = ca(os.path.join(adir,'representative','protein_rep.pdb'))
    cid = communities(os.path.join(adir,'communities.txt'), len(B))
    # 2D embedding via PCA of CA coordinates
    Xc = xyz - xyz.mean(0)
    _,_,Vt = np.linalg.svd(Xc, full_matrices=False)
    xy = Xc @ Vt[:2].T
    # contact edges
    D = np.sqrt(((xyz[:,None,:]-xyz[None,:,:])**2).sum(-1))
    ii,jj = np.where(np.triu(D < CONTACT, 1))
    ax.add_collection(LineCollection([[xy[i],xy[j]] for i,j in zip(ii,jj)],
                      colors='0.85', linewidths=0.15, zorder=1))
    sizes = 6 + 450*(B/B.max())
    ax.scatter(xy[:,0], xy[:,1], s=sizes, c=cid, cmap='tab10', vmin=0, vmax=9,
               edgecolors='none', zorder=2)
    pk = [int(np.where(resids==r)[0][0]) for r in pocket_for(folder) if r in resids]
    ax.scatter(xy[pk,0], xy[pk,1], s=sizes[pk], facecolors='none',
               edgecolors='black', linewidths=1.1, zorder=3, label='binding pocket')
    ax.set_title(label); ax.set_aspect('equal'); ax.axis('off')
    ax.legend(loc='lower right', fontsize=7, handletextpad=0.2)
fig.tight_layout()
save_all(fig, OUT, 'fig_phaseC_netgraph')
print('NETWORK GRAPH DONE')
