"""
step03_molecular_fig.py -- Figura 2 - Perfil clinico-patologico y molecular
Extraido de her2_study_clean_v5.ipynb (celda(s) 11).

Ejecutar suelto:    python step03_molecular_fig.py
Via orquestador:    python ../run_tcga.py --steps 03
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
try:
    import seaborn as sns
except Exception:
    sns = None
from itertools import combinations
from scipy.stats import kruskal, mannwhitneyu, chi2_contingency, spearmanr, fisher_exact
from scipy.stats import gaussian_kde as _kde
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_curve, auc, roc_auc_score
import statsmodels.api as sm
from common import load_data, COL, FIGURES_DIR, DATA_DIR


def run(ctx):
    df = ctx['df']; ds = ctx['ds']; rppa_d = ctx['rppa_d']
    MEDIAN_ERBB2 = ctx['MEDIAN_ERBB2']; PROT_COLS = ctx['PROT_COLS']; pct = ctx['pct']
    print("\n============================================================\n# step03_molecular_fig: Figura 2 - Perfil clinico-patologico y molecular\n============================================================")
    # ----- celda 11 del notebook -----
    fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    fig.subplots_adjust(wspace=0.40)

    g4_order = ['G1','G2','G3','G4']
    g4_short = ['G1\n(HER2−\nERBB2-low)','G2\n(HER2−\nERBB2-high)',
                 'G3\n(HER2+\nERBB2-low)','G4\n(HER2+\nERBB2-high)']

    # ── Panel A: Receptor + histología ────────────────────────────────────────
    metrics = {
        'ER+':  lambda s: pct(s['er_ihc_status'],'Positive'),
        'TNBC': lambda s: ((s['er_ihc_status']=='Negative')&(s['pr_ihc_status']=='Negative')).mean()*100,
        'ILC':  lambda s: pct(s['histologic_type'],'Infiltrating Lobular Carcinoma'),
    }
    colors_m = {'ER+':'#E8A838','TNBC':'#E74C3C','ILC':'#7B2D8B'}
    x = np.arange(4); width = 0.25

    for i, (label, fn) in enumerate(metrics.items()):
        vals = [fn(ds[ds['group']==g]) for g in g4_order]
        bars = axes[0].bar(x + (i-1)*width, vals, width, label=label,
                           color=colors_m[label], alpha=0.85, edgecolor='white')
        for bar, v in zip(bars, vals):
            if v > 2:
                axes[0].text(bar.get_x()+bar.get_width()/2, bar.get_height()+1,
                             f'{v:.0f}%', ha='center', va='bottom', fontsize=7)

    axes[0].set_xticks(x); axes[0].set_xticklabels(g4_short, fontsize=8)
    axes[0].set_ylabel('Percentage (%)'); axes[0].set_ylim(0,105)
    axes[0].legend(fontsize=9); axes[0].set_title('A. ER+, TNBC, ILC by Group', fontsize=10)

    # ── Panel B: PAM50 G1 vs G2 ─────────────────────────────────────────────
    pam_order  = ['BRCA_LumA','BRCA_LumB','BRCA_Her2','BRCA_Basal','BRCA_Normal']
    pam_labels = ['LumA','LumB','HER2-e','Basal','Normal']
    pam_colors = ['#E8A838','#F4D03F','#27AE60','#E74C3C','#95A5A6']

    for i, g in enumerate(['G1','G2']):
        pv = ds[(ds['group']==g) & ds['Subtype'].notna()]
        vals = [(pv['Subtype']==s).mean()*100 for s in pam_order]
        bottom = 0
        for v, col, lbl in zip(vals, pam_colors, pam_labels):
            axes[1].bar(i, v, bottom=bottom, color=col, edgecolor='white',
                        label=lbl if i==0 else None)
            if v > 4:
                axes[1].text(i, bottom+v/2, f'{v:.0f}%', ha='center', va='center',
                             fontsize=8.5, fontweight='bold', color='white')
            bottom += v

    axes[1].set_xticks([0,1]); axes[1].set_xticklabels(['N-Low\n(HER2−/ERBB2-low)','N-High\n(HER2−/ERBB2-high)'])
    axes[1].set_ylabel('PAM50 subtype (%)'); axes[1].set_ylim(0,102)
    axes[1].legend(loc='upper right', fontsize=8)
    g12p = ds[ds['group'].isin(['G1','G2']) & ds['Subtype'].notna()]
    _, p_pam2, _, _ = chi2_contingency(pd.crosstab(g12p['group'], g12p['Subtype']))
    axes[1].set_title(f'B. PAM50: N-Low vs N-High\nχ² p={p_pam2:.2e}', fontsize=10)

    # ── Panel C: Cadena ILC → LumA → G2 ────────────────────────────────────
    # Scatter: ILC vs non-ILC en HER2-neg, ERBB2 mRNA distribución
    hn = ds[ds['her2_class']=='Negative'].copy()
    hn_hist = hn[hn['histologic_type'].isin(['Infiltrating Lobular Carcinoma',
                                              'Infiltrating Ductal Carcinoma'])]
    ilc_data = hn_hist[hn_hist['histologic_type']=='Infiltrating Lobular Carcinoma']['ERBB2_log2']
    idc_data = hn_hist[hn_hist['histologic_type']=='Infiltrating Ductal Carcinoma']['ERBB2_log2']

    _xmin = min(idc_data.min(), ilc_data.min())
    _xmax = max(idc_data.max(), ilc_data.max())
    _xgrid = np.linspace(_xmin, _xmax, 300)
    # IDC: histograma (N grande)
    _kde_idc = _kde(idc_data); axes[2].fill_between(_xgrid, _kde_idc(_xgrid), alpha=0.45, color=COL['IDC'])
    axes[2].plot(_xgrid, _kde_idc(_xgrid), color=COL['IDC'], lw=1.8, label=f'IDC (N={len(idc_data)})')
    # ILC: KDE (N=85, histograma queda ruidoso)
    _kde_ilc = _kde(ilc_data); axes[2].fill_between(_xgrid, _kde_ilc(_xgrid), alpha=0.55, color=COL['ILC'])
    axes[2].plot(_xgrid, _kde_ilc(_xgrid), color=COL['ILC'], lw=2.2, label=f'ILC (N={len(ilc_data)})')
    axes[2].axvline(MEDIAN_ERBB2, color='navy', lw=1.5, ls='--', label=f'Global median ({MEDIAN_ERBB2:.2f})')

    u_ih, p_ih = mannwhitneyu(ilc_data, idc_data, alternative='greater')
    axes[2].set_xlabel('ERBB2 mRNA [log₂(FPKM+1)]'); axes[2].set_ylabel('Density')
    axes[2].set_title(f'C. ERBB2 mRNA: ILC vs IDC (HER2-neg)\nMann-Whitney p={p_ih:.4f}', fontsize=10)
    axes[2].legend(fontsize=8.5)

    plt.suptitle('Figure 2. Clinicopathological and Molecular Profile by Group', fontsize=12, y=1.01, fontweight='bold')
    plt.tight_layout()
    plt.savefig(FIGURES_DIR + 'fig2_molecular.pdf', bbox_inches='tight', dpi=300)
    plt.show()



if __name__ == '__main__':
    run(load_data())
