# assemble_figures.py — genera Fig2, Fig5, Fig6 para npj Breast Cancer
import sys, os, warnings
warnings.filterwarnings('ignore')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch
from PIL import Image
from scipy.stats import mannwhitneyu, spearmanr
import os, sys
DATA_ROOT = os.environ.get('HER2_DATA_DIR', os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)))))


ROOT = DATA_ROOT
LNBI = os.path.join(ROOT, 'her2_lnbi_paper', 'figures')
SCANB = os.path.join(ROOT, 'SCAN-B')
HER2R = os.path.join(DATA_ROOT, 'figures_journal')

matplotlib.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 9,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'axes.linewidth': 0.7,
    'xtick.major.width': 0.7,
    'ytick.major.width': 0.7,
    'figure.dpi': 300,
    'pdf.fonttype': 42,
    'savefig.bbox': 'tight',
})

GCOLS = {'G1': '#4393C3', 'G2': '#D6604D', 'G3': '#92C5DE', 'G4': '#B2182B'}
PAM50_COLS = {
    'LumA': '#E8A838', 'LumB': '#F4D03F',
    'Her2': '#27AE60', 'Basal': '#E74C3C', 'Normal': '#95A5A6'
}

def panel_label(ax, letter, x=-0.12, y=1.05):
    ax.text(x, y, letter, transform=ax.transAxes,
            fontsize=13, fontweight='bold', va='top', ha='right')


# -----------------------------------------------------------------------
# FIG 2: (a) ER+/TNBC/ILC proportions G1-G4
#         (b) PAM50 stacked bar G1 vs G2
#         (c) Mutation frequencies PNG
# -----------------------------------------------------------------------
def make_fig2():
    print('[Fig2] Loading clinical data...')
    df = pd.read_csv(os.path.join(ROOT, 'clinical_master_con_pam50.csv'), low_memory=False)
    df = df[df['g4'].isin(['G1','G2','G3','G4'])]

    groups = ['G1','G2','G3','G4']
    ns = {g: int((df['g4']==g).sum()) for g in groups}

    fig = plt.figure(figsize=(13, 4.5))
    gs = gridspec.GridSpec(1, 3, figure=fig, wspace=0.40, width_ratios=[1.4, 0.7, 1.2])

    # ----- Panel (a): bar chart ER+/TNBC/ILC across G1-G4 with 95% Wilson CI -----
    from scipy.stats import norm as _norm
    def wilson_ci(k, n, z=1.96):
        """95% Wilson score interval for proportion k/n."""
        if n == 0:
            return 0.0, 0.0
        p = k / n
        center = (p + z**2/(2*n)) / (1 + z**2/n)
        half = (z * np.sqrt(p*(1-p)/n + z**2/(4*n**2))) / (1 + z**2/n)
        return max(0, center - half)*100, min(1, center + half)*100

    ax1 = fig.add_subplot(gs[0])
    metrics = [('er', 'ER+', '#1A6FAF'), ('tnbc', 'TNBC', '#C0392B'), ('ilc', 'ILC', '#7B2D8B')]
    x = np.arange(len(groups))
    w = 0.24
    for i, (col, mlab, color) in enumerate(metrics):
        vals, lo_errs, hi_errs = [], [], []
        for g in groups:
            sub = df[df['g4']==g][col].dropna()
            p_pct = sub.mean() * 100
            ci_lo, ci_hi = wilson_ci(sub.sum(), len(sub))
            vals.append(p_pct)
            lo_errs.append(p_pct - ci_lo)
            hi_errs.append(ci_hi - p_pct)
        bars = ax1.bar(x + (i-1)*w, vals, w, label=mlab, color=color, alpha=0.85, zorder=3)
        ax1.errorbar(x + (i-1)*w, vals,
                     yerr=[lo_errs, hi_errs],
                     fmt='none', ecolor='#333', elinewidth=0.9, capsize=2.5, zorder=4)

    ax1.set_xticks(x)
    ax1.set_xticklabels([f'{g}\n(n={ns[g]})' for g in groups], fontsize=8)
    ax1.set_ylabel('Prevalence (%)')
    ax1.set_ylim(0, 108)
    ax1.yaxis.grid(True, linewidth=0.4, alpha=0.5, zorder=0)
    ax1.legend(fontsize=8, frameon=False, loc='upper right')
    ax1.text(0.01, 0.99, 'Error bars: 95% Wilson CI', transform=ax1.transAxes,
             fontsize=6.5, va='top', color='#555')
    panel_label(ax1, 'a')

    # ----- Panel (b): PAM50 stacked G1 vs G2 -----
    ax2 = fig.add_subplot(gs[1])
    subtypes = ['LumA', 'LumB', 'Her2', 'Basal', 'Normal']
    st_labels = ['LumA', 'LumB', 'HER2-e', 'Basal', 'Normal']
    g1_pam = df[df['g4']=='G1']['Subtype'].value_counts(normalize=True).reindex(subtypes, fill_value=0)*100
    g2_pam = df[df['g4']=='G2']['Subtype'].value_counts(normalize=True).reindex(subtypes, fill_value=0)*100

    for g_vals, xpos in [(g1_pam, 0), (g2_pam, 1)]:
        bot = 0
        for st in subtypes:
            h = g_vals[st]
            ax2.bar(xpos, h, 0.55, bottom=bot, color=PAM50_COLS[st], zorder=3, linewidth=0)
            if h > 8:
                text_col = 'black' if st in ('LumB', 'Normal') else 'white'
                ax2.text(xpos, bot + h/2, f'{h:.0f}%', ha='center', va='center',
                         fontsize=7, color=text_col, fontweight='bold')
            bot += h

    ax2.set_xticks([0, 1])
    ax2.set_xticklabels([f'N-Low\n(n={ns["G1"]})', f'N-High\n(n={ns["G2"]})'], fontsize=8)
    ax2.set_ylabel('PAM50 subtype (%)')
    ax2.set_ylim(0, 105)
    legend_els = [Patch(color=PAM50_COLS[st], label=lb) for st, lb in zip(subtypes, st_labels)]
    ax2.legend(handles=legend_els, fontsize=7, frameon=False, loc='lower left',
               bbox_to_anchor=(0, -0.38), ncol=3)
    panel_label(ax2, 'b')

    # ----- Panel (c): Mutations PNG -----
    ax3 = fig.add_subplot(gs[2])
    mut_png = os.path.join(HER2R, 'Fig_mutations_G1_G4.png')
    if os.path.exists(mut_png):
        img = np.array(Image.open(mut_png))
        ax3.imshow(img)
        ax3.axis('off')
        print(f'  Mutations PNG loaded {img.shape}')
    else:
        ax3.text(0.5, 0.5, 'Mutations PNG not found', ha='center', va='center',
                 transform=ax3.transAxes, color='red')
        ax3.axis('off')
    panel_label(ax3, 'c', x=-0.04)

    out = os.path.join(LNBI, 'fig2_npj.pdf')
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f'[Fig2] Saved -> {out}')


# -----------------------------------------------------------------------
# FIG 5: (a) RPPA HER2 protein within IHC groups (mRNA-low vs high)
#         (b) CPTAC mRNA-protein correlation scatter
# -----------------------------------------------------------------------
def make_fig5():
    print('[Fig5] Loading data...')

    # Panel (a): use pre-generated PNG from regen_rppa_within_ihc.py (exact pipeline values)
    rppa_png = os.path.join(LNBI, 'fig_rppa_withinIHC_v2.png')
    if not os.path.exists(rppa_png):
        print(f'  Running regen_rppa_within_ihc.py to generate {rppa_png}...')
        import subprocess
        py = sys.executable
        subprocess.run([py, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'regen_rppa_within_ihc.py')],
                       check=True)

    # CPTAC
    cptac = pd.read_csv(os.path.join(ROOT, 'Supplementary_Data_1_CPTAC.csv'))
    cptac = cptac[['ERBB2_mRNA', 'ERBB2_Protein']].dropna()
    # CPTAC mRNA is FPKM-UQ (linear): plot log2(x+1); Spearman rho is unaffected
    cptac['mrna_log2'] = np.log2(cptac['ERBB2_mRNA'] + 1)
    print(f'  CPTAC n={len(cptac)}')

    # Figure: panel (a) = PNG image, panel (b) = CPTAC scatter
    fig = plt.figure(figsize=(12, 5))
    gs = gridspec.GridSpec(1, 2, figure=fig, wspace=0.38, width_ratios=[1.8, 1])

    # ----- Panel (a): RPPA within-IHC PNG -----
    ax1 = fig.add_subplot(gs[0])
    rppa_img = np.array(Image.open(rppa_png).convert('RGB'))
    ax1.imshow(rppa_img)
    ax1.axis('off')
    panel_label(ax1, 'a', x=-0.02, y=1.02)

    # ----- Panel (b): CPTAC scatter -----
    ax2 = fig.add_subplot(gs[1])
    rho, p_rho = spearmanr(cptac['ERBB2_mRNA'], cptac['ERBB2_Protein'])
    ax2.scatter(cptac['mrna_log2'], cptac['ERBB2_Protein'],
                s=20, alpha=0.60, color='#5B6FA6', linewidths=0, zorder=3)
    m, b = np.polyfit(cptac['mrna_log2'], cptac['ERBB2_Protein'], 1)
    xr = np.linspace(cptac['mrna_log2'].min(), cptac['mrna_log2'].max(), 100)
    ax2.plot(xr, m*xr+b, color='#C0392B', linewidth=1.5, zorder=4)
    ax2.set_xlabel('ERBB2 mRNA (log₂(FPKM-UQ+1))')
    ax2.set_ylabel('ERBB2 protein (MS, log₂)')
    p_str = f'{p_rho:.0e}'.replace('e-0', 'e-')
    ax2.text(0.06, 0.94, f'rₛ = {rho:.2f},  p = {p_str}', transform=ax2.transAxes,
             fontsize=9, va='top', fontstyle='italic')
    ax2.text(0.06, 0.86, f'n = {len(cptac)}', transform=ax2.transAxes, fontsize=8.5, va='top')
    ax2.yaxis.grid(True, linewidth=0.4, alpha=0.5, zorder=0)
    panel_label(ax2, 'b')

    out = os.path.join(LNBI, 'fig5_npj.pdf')
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f'[Fig5] Saved -> {out}')


# -----------------------------------------------------------------------
# FIG 6: (a) SCAN-B gradient + GSEA stacked
#         (b) Overall survival 3-panel PNG
#         (c) ILC classifier PNG
# -----------------------------------------------------------------------
def make_fig6():
    print('[Fig6] Assembling panels from PNGs...')

    def load_png(path, name):
        if os.path.exists(path):
            arr = np.array(Image.open(path).convert('RGB'))
            print(f'  {name}: {arr.shape}')
            return arr
        print(f'  WARNING {name}: not found at {path}')
        return None

    grad = load_png(os.path.join(SCANB, 'fig_scanb_gradient.png'), 'gradient')
    gsea = load_png(os.path.join(SCANB, 'fig_scanb_gsea.png'), 'gsea')
    surv = load_png(os.path.join(SCANB, 'fig_survival_3panel.png'), 'survival')
    ilc  = load_png(os.path.join(ROOT, 'fig_ilc_classifier.png'), 'ilc_classifier')

    fig = plt.figure(figsize=(16, 10))
    gs_outer = gridspec.GridSpec(1, 3, figure=fig, wspace=0.04, width_ratios=[1, 1.3, 1])

    # Panel (a): gradient on top, GSEA below
    gs_a = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs_outer[0], hspace=0.04)
    ax_grad = fig.add_subplot(gs_a[0])
    ax_gsea = fig.add_subplot(gs_a[1])
    if grad is not None:
        ax_grad.imshow(grad)
    ax_grad.axis('off')
    if gsea is not None:
        ax_gsea.imshow(gsea)
    ax_gsea.axis('off')
    ax_grad.text(-0.05, 1.03, 'a', transform=ax_grad.transAxes,
                 fontsize=14, fontweight='bold', va='top')

    # Panel (b): survival
    ax_surv = fig.add_subplot(gs_outer[1])
    if surv is not None:
        ax_surv.imshow(surv)
    ax_surv.axis('off')
    ax_surv.text(-0.03, 1.02, 'b', transform=ax_surv.transAxes,
                 fontsize=14, fontweight='bold', va='top')

    # Panel (c): ILC classifier
    ax_ilc = fig.add_subplot(gs_outer[2])
    if ilc is not None:
        ax_ilc.imshow(ilc)
    ax_ilc.axis('off')
    ax_ilc.text(-0.03, 1.02, 'c', transform=ax_ilc.transAxes,
                fontsize=14, fontweight='bold', va='top')

    out = os.path.join(LNBI, 'fig6_npj.pdf')
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f'[Fig6] Saved -> {out}')


# -----------------------------------------------------------------------
if __name__ == '__main__':
    targets = sys.argv[1:] if len(sys.argv) > 1 else ['fig2', 'fig5', 'fig6']
    if 'fig2' in targets:
        make_fig2()
    if 'fig5' in targets:
        make_fig5()
    if 'fig6' in targets:
        make_fig6()
    print('\nAll done. Figures in her2_lnbi_paper/figures/')
