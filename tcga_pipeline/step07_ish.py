"""
step07_ish.py -- Prediccion de ISH positivity desde ERBB2 mRNA (ROC)
Extraido de her2_study_clean_v5.ipynb (celda(s) 23).

Ejecutar suelto:    python step07_ish.py
Via orquestador:    python ../run_tcga.py --steps 07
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
from sklearn.metrics import roc_curve, auc, auc as sk_auc, roc_auc_score
import statsmodels.api as sm
from common import load_data, COL, FIGURES_DIR, DATA_DIR


def run(ctx):
    df = ctx['df']; ds = ctx['ds']; rppa_d = ctx['rppa_d']
    MEDIAN_ERBB2 = ctx['MEDIAN_ERBB2']; PROT_COLS = ctx['PROT_COLS']; pct = ctx['pct']
    print("\n============================================================\n# step07_ish: Prediccion de ISH positivity desde ERBB2 mRNA (ROC)\n============================================================")
    # ----- celda 23 del notebook -----

    fish_df = ds[(ds['her2_ihc_score']=='2+') & 
                 (ds['her2_fish_status'].isin(['Positive','Negative']))].copy()
    fish_df['fish_bin'] = (fish_df['her2_fish_status']=='Positive').astype(int)
    print(f"IHC 2+ con ISH: N={len(fish_df)}, ISH+={fish_df['fish_bin'].sum()}, ISH-={(fish_df['fish_bin']==0).sum()}")

    # ── ROC con bootstrap CI ──────────────────────────────────────────────────

    fpr, tpr, thresholds = roc_curve(fish_df['fish_bin'], fish_df['ERBB2_log2'])
    auc_val = sk_auc(fpr, tpr)

    np.random.seed(42)
    boot_aucs = []
    for _ in range(2000):
        idx = np.random.choice(len(fish_df), len(fish_df), replace=True)
        sub_b = fish_df.iloc[idx]
        if sub_b['fish_bin'].nunique() < 2: continue
        f2, t2, _ = roc_curve(sub_b['fish_bin'], sub_b['ERBB2_log2'])
        boot_aucs.append(sk_auc(f2, t2))
    ci_lo, ci_hi = np.percentile(boot_aucs, [2.5, 97.5])

    j_idx = np.argmax(tpr - fpr)
    opt_thresh, opt_sens, opt_spec = thresholds[j_idx], tpr[j_idx]*100, (1-fpr[j_idx])*100
    print(f"AUC = {auc_val:.3f} (95%CI {ci_lo:.3f}–{ci_hi:.3f})")
    print(f"Umbral óptimo: {opt_thresh:.3f} → Sens={opt_sens:.1f}%, Spec={opt_spec:.1f}%")

    # ISH+ vs ISH- mediana
    ish_pos_med = fish_df[fish_df['fish_bin']==1]['ERBB2_log2'].median()
    ish_neg_above = (fish_df[fish_df['fish_bin']==0]['ERBB2_log2'] > ish_pos_med).sum()
    print(f"ISH- pts por encima de la mediana ISH+: {ish_neg_above}/138 ({ish_neg_above/138*100:.1f}%)")

    # ── Figura ────────────────────────────────────────────────────────────────
    fig, axes = plt.subplots(1, 2, figsize=(13, 6))
    fig.subplots_adjust(wspace=0.38)

    # Panel A: ROC
    axes[0].plot(fpr, tpr, color='#E63946', lw=2.5, label=f'ERBB2 mRNA (AUC={auc_val:.3f})')
    axes[0].fill_between(fpr, tpr, alpha=0.08, color='#E63946')
    axes[0].plot([0,1],[0,1],'k--',lw=1, alpha=0.4, label='Chance')
    axes[0].scatter(1-opt_spec/100, opt_sens/100, color='#E63946', s=100, zorder=5,
                    label=f'Umbral {opt_thresh:.2f}\nSens={opt_sens:.0f}%, Spec={opt_spec:.0f}%')
    axes[0].set_xlabel('1 - Specificity (FPR)'); axes[0].set_ylabel('Sensitivity (TPR)')
    axes[0].set_title(f'A. ROC — ISH+ Prediction in IHC 2+\n(N={len(fish_df)}; ISH+={fish_df["fish_bin"].sum()})', fontsize=10)
    axes[0].legend(fontsize=8.5)
    axes[0].text(0.55, 0.15, f'95% CI {ci_lo:.3f}–{ci_hi:.3f}', transform=axes[0].transAxes, fontsize=8)

    # Panel B: violines ISH+ vs ISH-
    for i, (label, fish_val, color) in enumerate([('ISH−',0,'#5DADE2'),('ISH+',1,'#E74C3C')]):
        d = fish_df[fish_df['fish_bin']==fish_val]['ERBB2_log2']
        parts = axes[1].violinplot([d.values], positions=[i], showmedians=True, widths=0.6)
        parts['bodies'][0].set_facecolor(color); parts['bodies'][0].set_alpha(0.8)
        parts['cmedians'].set_color('black'); parts['cmedians'].set_linewidth(2)
        for comp in ['cbars','cmins','cmaxes']: parts[comp].set_color('#555')
        axes[1].text(i, d.min()-0.15, f'n={len(d)}', ha='center', fontsize=9)

    axes[1].axhline(opt_thresh, color='navy', lw=1.5, ls='--', label=f'Threshold {opt_thresh:.2f}')
    u_fish, p_fish = mannwhitneyu(fish_df[fish_df['fish_bin']==1]['ERBB2_log2'],
                                   fish_df[fish_df['fish_bin']==0]['ERBB2_log2'], alternative='greater')
    axes[1].set_xticks([0,1]); axes[1].set_xticklabels(['ISH−','ISH+'])
    axes[1].set_ylabel('ERBB2 mRNA [log₂(FPKM+1)]')
    axes[1].set_title(f'B. ERBB2 mRNA: ISH+ vs ISH−\nMann-Whitney p={p_fish:.4f}', fontsize=10)
    axes[1].legend(fontsize=8.5)

    plt.suptitle('Figure 3. ERBB2 mRNA Predicts ISH Positivity in IHC 2+', fontsize=12, y=1.01, fontweight='bold')
    plt.tight_layout()
    plt.savefig(FIGURES_DIR + 'fig3_ish_prediction.pdf', bbox_inches='tight', dpi=300)
    plt.show()



if __name__ == '__main__':
    run(load_data())
