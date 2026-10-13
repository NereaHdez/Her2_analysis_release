"""
step01_distribution.py -- Figura 1 - Distribucion ERBB2 mRNA por IHC + deciles
Extraido de her2_study_clean_v5.ipynb (celda(s) 7).

Ejecutar suelto:    python step01_distribution.py
Via orquestador:    python ../run_tcga.py --steps 01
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
    print("\n============================================================\n# step01_distribution: Figura 1 - Distribucion ERBB2 mRNA por IHC + deciles\n============================================================")
    # ----- celda 7 del notebook -----
    fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    fig.subplots_adjust(wspace=0.38)

    # ── Panel A: ERBB2 por IHC score ──────────────────────────────────────────
    ihc_order  = ['0', '1+', '2+/ISH−', '2+/ISH+', '3+']
    ihc_colors = ['#AED6F1','#5DADE2','#F9E79F','#E67E22','#E74C3C']

    def ihc_score_detailed(row):
        s = str(row.get('her2_ihc_score','')).strip()
        f = str(row.get('her2_fish_status','')).strip()
        if s == '2+':
            return '2+/ISH+' if f=='Positive' else ('2+/ISH−' if f=='Negative' else None)
        return s if s in ['0','1+','3+'] else None

    df['ihc_detailed'] = df.apply(ihc_score_detailed, axis=1)
    ihc_groups = {s: df[df['ihc_detailed']==s]['ERBB2_log2'].dropna().values for s in ihc_order}
    kw_stat, kw_p = kruskal(*[v for v in ihc_groups.values() if len(v)>5])

    parts = axes[0].violinplot([ihc_groups[s] for s in ihc_order if len(ihc_groups[s])>5],
                                positions=range(len(ihc_order)), showmedians=True, widths=0.7)
    for pc, col in zip(parts['bodies'], ihc_colors):
        pc.set_facecolor(col); pc.set_alpha(0.8)
    parts['cmedians'].set_color('black'); parts['cmedians'].set_linewidth(2)
    for comp in ['cbars','cmins','cmaxes']: parts[comp].set_color('#555')

    axes[0].set_xticks(range(len(ihc_order))); axes[0].set_xticklabels(ihc_order, fontsize=9)
    axes[0].set_xlabel('IHC HER2 score'); axes[0].set_ylabel('ERBB2 mRNA [log₂(FPKM+1)]')
    axes[0].set_title(f'A. ERBB2 mRNA by IHC Score\nKruskal–Wallis p={kw_p:.2e}', fontsize=10)
    for s, x, col in zip(ihc_order, range(len(ihc_order)), ihc_colors):
        n = len(ihc_groups[s])
        axes[0].text(x, axes[0].get_ylim()[0]-0.3, f'n={n}', ha='center', fontsize=7.5, color='#444')

    # ── Panel B: G1–G4 ────────────────────────────────────────────────────────
    g4_order  = ['G1','G2','G3','G4']
    g4_labels = ['HER2−\nERBB2-low','HER2−\nERBB2-high','HER2+\nERBB2-low','HER2+\nERBB2-high']
    g4_data   = [ds[ds['group']==g]['ERBB2_log2'].dropna().values for g in g4_order]
    g4_colors = [COL[g] for g in g4_order]

    parts2 = axes[1].violinplot(g4_data, positions=range(4), showmedians=True, widths=0.7)
    for pc, col in zip(parts2['bodies'], g4_colors):
        pc.set_facecolor(col); pc.set_alpha(0.8)
    parts2['cmedians'].set_color('black'); parts2['cmedians'].set_linewidth(2)
    for comp in ['cbars','cmins','cmaxes']: parts2[comp].set_color('#555')

    axes[1].axhline(MEDIAN_ERBB2, color='navy', lw=1.2, ls='--', alpha=0.6, label=f'Global median ({MEDIAN_ERBB2:.2f})')
    axes[1].set_xticks(range(4)); axes[1].set_xticklabels(g4_labels, fontsize=8.5)
    axes[1].set_ylabel('ERBB2 mRNA [log₂(FPKM+1)]')
    axes[1].set_title('B. Groups G1–G4', fontsize=10)
    axes[1].legend(fontsize=8)
    for g, x, col in zip(g4_order, range(4), g4_colors):
        n = len(ds[ds['group']==g])
        axes[1].text(x, axes[1].get_ylim()[0]-0.3, f'n={n}', ha='center', fontsize=8, color='#444')

    # ── Panel C: ILC% por decil de ERBB2 (HER2-neg) ─────────────────────────
    her2neg = ds[ds['her2_class']=='Negative'].copy()
    her2neg['decile'] = pd.qcut(her2neg['ERBB2_log2'], 10, labels=False, duplicates='drop') + 1
    dec_stats = her2neg.groupby('decile').agg(
        ilc_pct=('histologic_type', lambda x: (x=='Infiltrating Lobular Carcinoma').mean()*100),
        mrna_med=('ERBB2_log2','median'), n=('ERBB2_log2','count')).reset_index()

    rho_dec, p_dec = spearmanr(dec_stats['decile'], dec_stats['ilc_pct'])
    axes[2].bar(dec_stats['decile'], dec_stats['ilc_pct'],
                color=[plt.cm.RdYlBu_r(x/10) for x in dec_stats['decile']], edgecolor='white', width=0.85)
    axes[2].set_xlabel('ERBB2 mRNA Decile (HER2-negative)'); axes[2].set_ylabel('ILC (%)')
    axes[2].set_title(f'C. ILC by mRNA Decile (HER2-neg)\nSpearman ρ={rho_dec:.3f}, p={p_dec:.3f}', fontsize=10)
    axes[2].set_xticks(range(1,11))
    for _, row in dec_stats.iterrows():
        axes[2].text(row['decile'], row['ilc_pct']+0.5, f"{row['ilc_pct']:.0f}%", 
                     ha='center', fontsize=7)

    plt.suptitle('Figure 1. ERBB2 mRNA Distribution in TCGA-BRCA', fontsize=12, y=1.01, fontweight='bold')
    plt.tight_layout()
    plt.savefig(FIGURES_DIR + 'fig1_distribution.pdf', bbox_inches='tight', dpi=300)
    plt.show()
    print(f"\nKruskal-Wallis global: H-stat p={kw_p:.2e}")
    print(f"Decil ILC correlation: ρ={rho_dec:.3f}, p={p_dec:.4f}")



if __name__ == '__main__':
    run(load_data())
