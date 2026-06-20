import os, glob, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pubstyle import set_pub_style, save_all, PALETTE
set_pub_style()

DATA = os.path.expanduser('~/hfpo_da_project/04_md/data')
OUT  = os.path.expanduser('~/hfpo_da_project/05_figures/phaseB_energetics')
OFFSET = 2            # goat resid = human resid + 2 (confirmed from matched anchors)
TOTAL_AVG_COL = 16
HUMAN, GOAT = 'HFPO-DA_human_6LX4', 'HFPO-DA_goat_AF'

def parse_decomp(path):
    out = {}
    for line in open(path):
        s = line.strip()
        if not s.startswith('R:'): continue
        f = s.split(',')
        if len(f) <= TOTAL_AVG_COL: continue
        p = f[0].split(':')
        if len(p) < 4: continue
        try: out[(p[2], int(p[3]))] = float(f[TOTAL_AVG_COL])
        except ValueError: continue
    return out

def collect(folder):
    files = sorted(set(glob.glob(
        os.path.join(DATA, folder, '**', 'DECOMP_PERRES_*.dat'), recursive=True)))
    reps = [parse_decomp(f) for f in files]
    keys = set().union(*reps) if reps else set()
    return {k: (float(np.mean([d[k] for d in reps if k in d])),
                float(np.std([d[k] for d in reps if k in d], ddof=1))
                if sum(k in d for d in reps) > 1 else 0.0) for k in keys}

h, g = collect(HUMAN), collect(GOAT)

pairs = []
for (rn, hid), (hm, hsd) in h.items():
    gk = (rn, hid + OFFSET)
    if gk in g:
        gm, gsd = g[gk]
        pairs.append((rn, hid, hid + OFFSET, hm, hsd, gm, gsd))
pairs.sort(key=lambda p: (p[3] + p[5]) / 2)        # most favorable (combined) on top

print(f'{len(pairs)} conserved pocket residues matched (goat = human + {OFFSET})')
print(' residue        human            goat')
for rn, hid, gid, hm, hsd, gm, gsd in pairs:
    print(f' {rn}{hid}/{gid:<6} {hm:6.2f} +/- {hsd:4.2f}   {gm:6.2f} +/- {gsd:4.2f}')

labels = [f'{p[0]}{p[1]}/{p[2]}' for p in pairs]
hm  = np.array([p[3] for p in pairs]); hsd = np.array([p[4] for p in pairs])
gm  = np.array([p[5] for p in pairs]); gsd = np.array([p[6] for p in pairs])
y   = np.arange(len(pairs))[::-1]; bh = 0.38

fig, ax = plt.subplots(figsize=(6.2, 0.42*len(pairs) + 1.2))
ax.barh(y + 0.21, hm, xerr=hsd, height=bh, color=PALETTE['HFPO-DA / Human'],
        edgecolor='black', linewidth=0.5, capsize=2,
        error_kw=dict(lw=0.6, capthick=0.6), label='HFPO-DA / Human')
ax.barh(y - 0.21, gm, xerr=gsd, height=bh, color=PALETTE['HFPO-DA / Goat'],
        edgecolor='black', linewidth=0.5, capsize=2,
        error_kw=dict(lw=0.6, capthick=0.6), label='HFPO-DA / Goat')
ax.axvline(0, color='black', lw=0.8)
ax.set_yticks(y); ax.set_yticklabels(labels)
ax.set_xlabel(r'Per-residue $\Delta G$ contribution (kcal/mol)')
ax.set_title(r'Conserved PPAR$\alpha$ pocket contributions')
ax.legend(loc='lower left')
fig.tight_layout()
save_all(fig, OUT, 'fig_phaseB_decomp_conserved')
print('CONSERVED DECOMP FIGURE DONE')
