"""
Nature Portfolio figure style module for npj Breast Cancer submission.

Usage:
    import nature_style
    nature_style.apply()          # sets matplotlib rcParams
    nature_style.add_panel_label(ax, 'a')
    nature_style.save_figure(fig, 'fig1_distribution')
"""
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import os

# ─── Constants ────────────────────────────────────────────────────────────────
MM_TO_INCH = 1 / 25.4
SINGLE_COL_MM = 88       # Nature single-column width
DOUBLE_COL_MM = 180      # Nature double-column width
SINGLE_COL = SINGLE_COL_MM * MM_TO_INCH   # ~3.46 in
DOUBLE_COL = DOUBLE_COL_MM * MM_TO_INCH   # ~7.09 in

FIGURES_DIR = os.path.join('her2_lnbi_paper', 'figures', '')

# ─── Colorblind-friendly palette (Okabe-Ito based) ───────────────────────────
PALETTE = {
    # Group colors
    'G1': '#0072B2',   # blue   — HER2-neg/ERBB2-low
    'G2': '#D55E00',   # orange — HER2-neg/ERBB2-high
    'G3': '#56B4E9',   # sky    — HER2-pos/ERBB2-low
    'G4': '#CC79A7',   # pink   — HER2-pos/ERBB2-high

    # Histology
    'ILC': '#7B2D8B',  # purple
    'IDC': '#999999',  # grey

    # PAM50 subtypes
    'LumA':    '#E69F00',  # amber
    'LumB':    '#F0E442',  # yellow
    'Basal':   '#D55E00',  # orange (reused for basal)
    'Her2e':   '#009E73',  # teal
    'Normal':  '#BBBBBB',  # light grey

    # Misc
    'mRNA_low':  '#0072B2',
    'mRNA_high': '#D55E00',
    'median_line': '#333333',
    'annotation': '#444444',
}

# IHC score colors (viridis-inspired, 5-class)
IHC_COLORS = ['#440154', '#3b528b', '#21918c', '#5ec962', '#fde725']

# PAM50 stacked bar colors (consistent order)
PAM50_COLORS = {
    'BRCA_LumA':   '#E69F00',
    'BRCA_LumB':   '#F0E442',
    'BRCA_Basal':  '#D55E00',
    'BRCA_Her2':   '#009E73',
    'BRCA_Normal': '#BBBBBB',
}

PAM50_LABELS = {
    'BRCA_LumA':   'Luminal A',
    'BRCA_LumB':   'Luminal B',
    'BRCA_Basal':  'Basal-like',
    'BRCA_Her2':   'HER2-enriched',
    'BRCA_Normal': 'Normal-like',
}

GROUP_ORDER  = ['G1', 'G2', 'G3', 'G4']
GROUP_COLORS = [PALETTE[g] for g in GROUP_ORDER]

# ─── Apply Nature-style rcParams ─────────────────────────────────────────────
def apply():
    """Set matplotlib rcParams for Nature Portfolio style figures."""
    matplotlib.rcParams.update({
        # Font
        'font.family':       'sans-serif',
        'font.sans-serif':   ['Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size':         7,
        'axes.labelsize':    8,
        'axes.titlesize':    8,
        'xtick.labelsize':   7,
        'ytick.labelsize':   7,
        'legend.fontsize':   6.5,
        'legend.title_fontsize': 7,

        # Axes style
        'axes.spines.top':    False,
        'axes.spines.right':  False,
        'axes.linewidth':     0.6,
        'axes.labelpad':      4,
        'axes.titlepad':      6,

        # Ticks
        'xtick.major.width':  0.6,
        'ytick.major.width':  0.6,
        'xtick.major.size':   3,
        'ytick.major.size':   3,
        'xtick.direction':    'out',
        'ytick.direction':    'out',
        'xtick.major.pad':    3,
        'ytick.major.pad':    3,

        # Figure
        'figure.dpi':         150,
        'figure.facecolor':   'white',
        'savefig.dpi':        300,
        'savefig.facecolor':  'white',
        'savefig.bbox':       'tight',
        'savefig.pad_inches': 0.05,

        # Grid (off by default)
        'axes.grid':          False,

        # Legend
        'legend.frameon':     False,
        'legend.borderpad':   0.3,
        'legend.handlelength': 1.0,
        'legend.handletextpad': 0.4,

        # Lines
        'lines.linewidth':    1.0,
        'lines.markersize':   3,

        # Patches
        'patch.linewidth':    0.5,
    })


# ─── Panel label helper ──────────────────────────────────────────────────────
def add_panel_label(ax, label, x=-0.12, y=1.08, fontsize=10, **kwargs):
    """
    Add a Nature-style panel label (lowercase bold letter) to an axes.

    Args:
        ax: matplotlib Axes
        label: str, e.g. 'a', 'b', 'c'
        x, y: position in axes fraction coordinates
    """
    ax.text(
        x, y, label,
        transform=ax.transAxes,
        fontsize=fontsize,
        fontweight='bold',
        va='top', ha='left',
        **kwargs
    )


# ─── Significance annotation helper ──────────────────────────────────────────
def format_pvalue(p, style='scientific'):
    """Format p-value for Nature-style annotation."""
    if p < 0.001:
        if style == 'scientific':
            return f'P = {p:.1e}'
        return 'P < 0.001'
    elif p < 0.01:
        return f'P = {p:.3f}'
    elif p < 0.05:
        return f'P = {p:.3f}'
    else:
        return f'P = {p:.2f}'


def add_significance_bracket(ax, x1, x2, y, p, height=0.02, fontsize=6):
    """Add a horizontal bracket with p-value between two x positions."""
    ax.plot([x1, x1, x2, x2], [y, y + height, y + height, y],
            lw=0.8, color='black')
    ax.text((x1 + x2) / 2, y + height + 0.01 * (ax.get_ylim()[1] - ax.get_ylim()[0]),
            format_pvalue(p),
            ha='center', va='bottom', fontsize=fontsize, color='black')


# ─── Clean axes helper ───────────────────────────────────────────────────────
def clean_axes(ax, ylabel=None, xlabel=None):
    """Remove top/right spines and set labels."""
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    if ylabel:
        ax.set_ylabel(ylabel)
    if xlabel:
        ax.set_xlabel(xlabel)


# ─── Save figure helper ──────────────────────────────────────────────────────
def save_figure(fig, name, figures_dir=None, formats=('pdf',), dpi=300):
    """
    Save figure with Nature-appropriate settings.

    Args:
        fig: matplotlib Figure
        name: filename without extension (e.g. 'fig1_distribution')
        figures_dir: output directory (default: her2_lnbi_paper/figures/)
        formats: tuple of format strings ('pdf', 'tiff', 'png')
        dpi: resolution for raster formats
    """
    if figures_dir is None:
        figures_dir = FIGURES_DIR
    os.makedirs(figures_dir, exist_ok=True)

    for fmt in formats:
        filepath = os.path.join(figures_dir, f'{name}.{fmt}')
        fig.savefig(
            filepath,
            format=fmt,
            dpi=dpi,
            bbox_inches='tight',
            pad_inches=0.05,
            facecolor='white',
            edgecolor='none',
        )
        print(f'  Saved: {filepath}')


# ─── Figure size helpers ─────────────────────────────────────────────────────
def figsize_single(height_mm=60):
    """Return (width, height) in inches for a single-column figure."""
    return (SINGLE_COL, height_mm * MM_TO_INCH)


def figsize_double(height_mm=80):
    """Return (width, height) in inches for a double-column (full-width) figure."""
    return (DOUBLE_COL, height_mm * MM_TO_INCH)


if __name__ == '__main__':
    apply()
    print('Nature style applied successfully.')
    print(f'  Single column: {SINGLE_COL:.2f} in ({SINGLE_COL_MM} mm)')
    print(f'  Double column: {DOUBLE_COL:.2f} in ({DOUBLE_COL_MM} mm)')
