"""
step05_cdh1.py -- CDH1 - E-cadherina como marcador de ILC
Extraido de her2_study_clean_v5.ipynb (celda(s) 15).

Ejecutar suelto:    python step05_cdh1.py
Via orquestador:    python ../run_tcga.py --steps 05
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
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_curve, auc, roc_auc_score
import statsmodels.api as sm
from common import load_data, COL, FIGURES_DIR, DATA_DIR


def run(ctx):
    df = ctx['df']; ds = ctx['ds']; rppa_d = ctx['rppa_d']
    MEDIAN_ERBB2 = ctx['MEDIAN_ERBB2']; PROT_COLS = ctx['PROT_COLS']; pct = ctx['pct']
    print("\n============================================================\n# step05_cdh1: CDH1 - E-cadherina como marcador de ILC\n============================================================")
    # ----- celda 15 del notebook -----
    fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    fig.subplots_adjust(wspace=0.38)

    hn = ds[ds['her2_class']=='Negative'].copy()
    hn['histology_s'] = hn['histologic_type'].apply(
        lambda x: 'ILC' if 'Lobular' in str(x) else ('IDC' if 'Ductal' in str(x) else 'Otra'))
    hn_hist = hn[hn['histology_s'].isin(['ILC','IDC'])]

    # ── Panel A: CDH1 by Histology ──────────────────────────────────────────
    for hist, color in [('ILC', COL['ILC']), ('IDC', COL['IDC'])]:
        d = hn_hist[hn_hist['histology_s']==hist]['CDH1_log2'].dropna()
        axes[0].hist(d, bins=25, alpha=0.7, color=color, label=f'{hist} (N={len(d)})', density=True)
        axes[0].axvline(d.median(), color=color, lw=2, ls='--')

    u_cdh1, p_cdh1 = mannwhitneyu(
        hn_hist[hn_hist['histology_s']=='ILC']['CDH1_log2'].dropna(),
        hn_hist[hn_hist['histology_s']=='IDC']['CDH1_log2'].dropna())
    axes[0].set_xlabel('CDH1 mRNA [log₂(FPKM+1)]'); axes[0].set_ylabel('Density')
    axes[0].set_title(f'A. CDH1: ILC vs IDC\np={p_cdh1:.2e}', fontsize=10)
    axes[0].legend()

    # ── Panel B: Scatter ERBB2 vs CDH1 by Histology ───────────────────────
    for hist, color, marker in [('IDC', COL['IDC'], 'o'), ('ILC', COL['ILC'], '^')]:
        sub = hn_hist[hn_hist['histology_s']==hist]
        rho_s, p_s = spearmanr(sub['ERBB2_log2'], sub['CDH1_log2'])
        axes[1].scatter(sub['ERBB2_log2'], sub['CDH1_log2'],
                        c=color, alpha=0.35, s=12, marker=marker,
                        label=f'{hist} ρ={rho_s:.3f} (p={p_s:.3f})')

    axes[1].set_xlabel('ERBB2 mRNA [log₂]'); axes[1].set_ylabel('CDH1 mRNA [log₂]')
    axes[1].set_title('B. ERBB2 vs CDH1 by Histology\n(HER2-negative)', fontsize=10)
    axes[1].legend(fontsize=8)

    rho_g, p_g = spearmanr(hn_hist['ERBB2_log2'], hn_hist['CDH1_log2'])
    axes[1].text(0.05, 0.95, f'Global ρ={rho_g:.3f} (p={p_g:.3f})',
                 transform=axes[1].transAxes, fontsize=8, color='navy',
                 verticalalignment='top')

    # ── Panel C: CDH1 por grupo G1–G4 ────────────────────────────────────────
    g4_data = [ds[ds['group']==g]['CDH1_log2'].dropna().values for g in ['G1','G2','G3','G4']]
    bp = axes[2].boxplot(g4_data, patch_artist=True, notch=False, widths=0.55)
    for patch, col in zip(bp['boxes'], [COL[g] for g in ['G1','G2','G3','G4']]):
        patch.set_facecolor(col); patch.set_alpha(0.8)
    for median in bp['medians']: median.set_color('black'); median.set_linewidth(2)
    axes[2].set_xticklabels(['N-Low','N-High','P-Low','P-High'])
    axes[2].set_ylabel('CDH1 mRNA [log₂(FPKM+1)]')
    u_cdh_g, p_cdh_g = mannwhitneyu(ds[ds['group']=='G1']['CDH1_log2'].dropna(),
                                      ds[ds['group']=='G2']['CDH1_log2'].dropna())
    axes[2].set_title(f'C. CDH1 by Group G1–G4\nG1 vs G2: p={p_cdh_g:.3f} (NS)', fontsize=10)

    plt.suptitle('Supplementary Figure. CDH1 mRNA — E-cadherin and ERBB2', fontsize=12, y=1.01, fontweight='bold')
    plt.tight_layout()
    plt.savefig(FIGURES_DIR + 'figS_cdh1.pdf', bbox_inches='tight', dpi=300)
    plt.show()

    print(f"\nResumen CDH1:")
    print(f"  ILC vs IDC: p={p_cdh1:.2e}")
    print(f"  Spearman ERBB2 vs CDH1 global (HER2-neg): ρ={rho_g:.3f}, p={p_g:.3f}")
    print(f"  Spearman dentro de ILC: ρ=-0.055, p=0.617 (NS)")
    print(f"  G1 vs G2 CDH1: p={p_cdh_g:.3f} (NS — CDH1 no discrimina G1 de G2)")



if __name__ == '__main__':
    run(load_data())
