import os
import matplotlib as mpl

def set_pub_style():
    mpl.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'DejaVu Sans'],
        'font.size': 9, 'axes.labelsize': 10, 'axes.titlesize': 11,
        'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8,
        'axes.linewidth': 0.8, 'legend.frameon': False,
        'xtick.direction': 'out', 'ytick.direction': 'out',
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
        'savefig.bbox': 'tight', 'savefig.pad_inches': 0.05,
    })

# colorblind-safe palette, fixed per system across ALL figures
PALETTE = {
    'HFPO-DA / Human':    '#0072B2',
    'HFPO-DA / Goat':     '#D55E00',
    'Fenofibric / Human': '#009E73',
}

def save_all(fig, outdir, name, dpi=600):
    os.makedirs(outdir, exist_ok=True)
    for ext in ('pdf', 'svg', 'eps', 'png'):
        fig.savefig(os.path.join(outdir, f'{name}.{ext}'), dpi=dpi)
    fig.savefig(os.path.join(outdir, f'{name}.tiff'), dpi=dpi,
                pil_kwargs={'compression': 'tiff_lzw'})
    print(f'  saved {name}.(pdf/svg/eps/png/tiff) @ {dpi} dpi -> {outdir}')
