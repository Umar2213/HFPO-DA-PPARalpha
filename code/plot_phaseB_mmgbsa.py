import os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pubstyle import set_pub_style, save_all, PALETTE
set_pub_style()

OUT = os.path.expanduser('~/hfpo_da_project/05_figures/phaseB_energetics')

# Replicate-averaged MM-GBSA binding free energies (n = 3 replicates each)
SYSTEMS = [
    ('HFPO-DA / Human',    -24.53, 3.88),
    ('HFPO-DA / Goat',     -24.77, 3.73),
    ('Fenofibric / Human', -33.41, 3.67),
]

labels = [s[0] for s in SYSTEMS]
means  = np.array([s[1] for s in SYSTEMS])
sds    = np.array([s[2] for s in SYSTEMS])
colors = [PALETTE[l] for l in labels]
x      = np.arange(len(SYSTEMS))

fig, ax = plt.subplots(figsize=(4.2, 4.0))
ax.bar(x, means, yerr=sds, color=colors, width=0.62, capsize=4,
       edgecolor='black', linewidth=0.8,
       error_kw=dict(lw=0.9, capthick=0.9))
ax.axhline(0, color='black', lw=0.8)

ax.set_xticks(x)
ax.set_xticklabels(['HFPO-DA\nHuman', 'HFPO-DA\nGoat', 'Fenofibric\nHuman'])
ax.set_ylabel(r'$\Delta G_{\mathrm{bind}}$ (kcal/mol)')
ax.set_ylim(-42, 2)

for xi, m, sd in zip(x, means, sds):
    ax.text(xi, m - sd - 1.2, f'{m:.2f}\n$\\pm$ {sd:.2f}',
            ha='center', va='top', fontsize=8)

fig.tight_layout()
save_all(fig, OUT, 'fig_phaseB_mmgbsa_dG')
print('PHASE B MM-GBSA BAR DONE')
