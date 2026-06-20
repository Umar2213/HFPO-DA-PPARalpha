import os, glob, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pubstyle import set_pub_style, save_all, PALETTE
set_pub_style()

DATA = os.path.expanduser('~/hfpo_da_project/04_md/data')
OUT  = os.path.expanduser('~/hfpo_da_project/05_figures/phaseB_energetics')

SYSTEMS = [('HFPO-DA / Human', 'HFPO-DA_human_6LX4'),
           ('HFPO-DA / Goat',  'HFPO-DA_goat_AF')]
TOTAL_AVG_COL = 16   # label(0) + 5 terms x 3 stats; TOTAL Avg = field 16

def parse_decomp(path):
    out = {}
    for line in open(path):
        s = line.strip()
        if not (s.startswith('R:') or s.startswith('L:')): continue
        f = s.split(',')
        if len(f) <= TOTAL_AVG_COL: continue
        p = f[0].split(':')
        if len(p) < 4: continue
        try: total = float(f[TOTAL_AVG_COL])
        except ValueError: continue
        out[(p[0], p[2], p[3])] = total      # (R/L, resname, resid)
    return out

def collect(folder):
    files = sorted(set(glob.glob(
        os.path.join(DATA, folder, '**', 'DECOMP_PERRES_*.dat'), recursive=True)))
    per_rep = [parse_decomp(f) for f in files]
    keys = set().union(*per_rep) if per_rep else set()
    rows = {}
    for k in keys:
        v = [d[k] for d in per_rep if k in d]
        rows[k] = (float(np.mean(v)),
                   float(np.std(v, ddof=1)) if len(v) > 1 else 0.0, len(v))
    return files, rows

data = {}
for label, folder in SYSTEMS:
    files, rows = collect(folder); data[label] = rows
    print(f'\n=== {label} : {len(files)} replicate file(s) ===')
    for f in files: print('   ', os.path.basename(f))
    prot = sorted(((k, v) for k, v in rows.items() if k[0]=='R'),
                  key=lambda kv: kv[1][0])
    print('   residue      mean     sd    n')
    for k, v in prot:
        print(f'   {k[1]:>3}{k[2]:<5} {v[0]:7.2f} {v[1]:6.2f}   {v[2]}')
    for k, v in [(k, v) for k, v in rows.items() if k[0]=='L']:
        print(f'   [lig {k[1]}{k[2]}] {v[0]:7.2f} {v[1]:6.2f}   {v[2]}')

TOPN = 12
fig, axes = plt.subplots(1, 2, figsize=(9, 5.2), sharex=True)
for ax, (label, folder) in zip(axes, SYSTEMS):
    prot = {k: v for k, v in data[label].items() if k[0]=='R'}
    items = sorted(prot.items(), key=lambda kv: kv[1][0])[:TOPN]
    names = [f'{k[1]}{k[2]}' for k, _ in items]
    means = np.array([v[0] for _, v in items])
    sds   = np.array([v[1] for _, v in items])
    y = np.arange(len(items))[::-1]
    ax.barh(y, means, xerr=sds, color=PALETTE[label], edgecolor='black',
            linewidth=0.6, height=0.7, capsize=2.5,
            error_kw=dict(lw=0.7, capthick=0.7))
    ax.set_yticks(y); ax.set_yticklabels(names)
    ax.axvline(0, color='black', lw=0.8)
    ax.set_title(label); ax.set_xlabel(r'Per-residue $\Delta G$ (kcal/mol)')
fig.tight_layout()
save_all(fig, OUT, 'fig_phaseB_decomp_perres')
print('\nPHASE B DECOMP FIGURE DONE')
