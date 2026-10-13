"""
step11_cptac.py -- Validacion proteomica CPTAC
Extraido de her2_study_clean_v5.ipynb (celda(s) 27).

Ejecutar suelto:    python step11_cptac.py
Via orquestador:    python ../run_tcga.py --steps 11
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
    print("\n============================================================\n# step11_cptac: Validacion proteomica CPTAC\n============================================================")
    # ----- celda 27 del notebook -----
    # ── Cargar CPTAC ─────────────────────────────────────────────────────────
    cptac = pd.read_csv(DATA_DIR + 'Supplementary_Data_1_CPTAC.csv')
    print(f"CPTAC: N={len(cptac)}")
    print(f"Histología: {cptac['Histology'].value_counts().to_dict()}")
    print(f"ERBB2 mRNA rango: {cptac['ERBB2_mRNA'].min():.2f}–{cptac['ERBB2_mRNA'].max():.2f}")
    print(f"ERBB2 Proteína rango: {cptac['ERBB2_Protein'].min():.2f}–{cptac['ERBB2_Protein'].max():.2f}")

    # ── Correlación global mRNA vs Proteína ───────────────────────────────────
    rho_all, p_all = spearmanr(cptac['ERBB2_mRNA'].dropna(), cptac['ERBB2_Protein'].dropna())
    print(f"\nSpearman ERBB2 mRNA vs Proteína (N={cptac['ERBB2_mRNA'].notna().sum()}): ρ={rho_all:.3f}, p={p_all:.4f}")

    # ── Figura ────────────────────────────────────────────────────────────────
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    fig.subplots_adjust(wspace=0.38)

    hist_colors = {'IDC (Ductal)': COL['IDC'], 'ILC (Lobular)': COL['ILC'], 'Other': '#AAAAAA'}
    valid = cptac.dropna(subset=['ERBB2_mRNA','ERBB2_Protein'])

    # Panel A: Scatter mRNA vs Proteína
    for hist, color in hist_colors.items():
        sub = valid[valid['Histology']==hist]
        if len(sub) > 0:
            axes[0].scatter(sub['ERBB2_mRNA'], sub['ERBB2_Protein'],
                            c=color, alpha=0.7, s=40, label=f'{hist} (N={len(sub)})')

    # Línea de regresión
    from numpy.polynomial.polynomial import polyfit as npfit
    z = np.polyfit(valid['ERBB2_mRNA'], valid['ERBB2_Protein'], 1)
    x_line = np.linspace(valid['ERBB2_mRNA'].min(), valid['ERBB2_mRNA'].max(), 100)
    axes[0].plot(x_line, np.polyval(z, x_line), 'k--', lw=1.5, alpha=0.6, label='Regresión lineal')

    axes[0].set_xlabel('ERBB2 mRNA [FPKM-UQ]')
    axes[0].set_ylabel('ERBB2 Proteína [abundancia relativa, log₂]')
    axes[0].set_title(f'A. ERBB2 mRNA vs Proteína (CPTAC, N={len(valid)})\nSpearman ρ={rho_all:.3f}, p={p_all:.4f}', fontsize=10)
    axes[0].legend(fontsize=8.5)

    # Panel B: Boxplot proteína por histología
    hist_order = [h for h in ['ILC (Lobular)','IDC (Ductal)','Other'] if h in cptac['Histology'].values]
    data_bp = [cptac[cptac['Histology']==h]['ERBB2_Protein'].dropna().values for h in hist_order]
    bp = axes[1].boxplot(data_bp, patch_artist=True, widths=0.55)
    for patch, hist in zip(bp['boxes'], hist_order):
        patch.set_facecolor(hist_colors.get(hist,'#aaa')); patch.set_alpha(0.85)
    for median in bp['medians']: median.set_color('black'); median.set_linewidth(2)
    axes[1].set_xticklabels([f'{h}\n(N={len(cptac[cptac["Histology"]==h])})' 
                              for h in hist_order], fontsize=8)
    axes[1].set_ylabel('ERBB2 Proteína [log₂]')

    # ILC vs IDC proteína
    ilc_prot = cptac[cptac['Histology']=='ILC (Lobular)']['ERBB2_Protein'].dropna()
    idc_prot = cptac[cptac['Histology']=='IDC (Ductal)']['ERBB2_Protein'].dropna()
    u_prot, p_prot = mannwhitneyu(ilc_prot, idc_prot)
    axes[1].set_title(f'B. ERBB2 Proteína por histología (CPTAC)\nILC vs IDC: p={p_prot:.3f} (N_ILC={len(ilc_prot)})', fontsize=10)
    axes[1].text(0.5, 0.92, f'⚠ N_ILC={len(ilc_prot)}: interpretación descriptiva solamente',
                 transform=axes[1].transAxes, ha='center', fontsize=7.5, color='darkred',
                 style='italic')

    plt.suptitle('CPTAC-BRCA: Correlación ERBB2 mRNA–Proteína', fontsize=12, y=1.01, fontweight='bold')
    plt.tight_layout()
    plt.savefig('FigS_CPTAC.pdf', bbox_inches='tight', dpi=300)
    plt.show()

    print(f"\nILC (N={len(ilc_prot)}) vs IDC (N={len(idc_prot)}) proteína: p={p_prot:.3f}")
    print("→ N insuficiente para conclusiones sobre ILC en CPTAC")

    # ── Gradiente de proteína por mediana de mRNA (uso mas profundo de CPTAC) ──
    cv = cptac.dropna(subset=['ERBB2_mRNA', 'ERBB2_Protein']).copy()
    cmed = cv['ERBB2_mRNA'].median()
    hi_p = cv[cv['ERBB2_mRNA'] >= cmed]['ERBB2_Protein']
    lo_p = cv[cv['ERBB2_mRNA'] <  cmed]['ERBB2_Protein']
    _, p_split = mannwhitneyu(hi_p, lo_p, alternative='greater')
    print(f"\nProteina (masas) mRNA-high vs mRNA-low: {hi_p.median():.3f} (N={len(hi_p)}) "
          f"vs {lo_p.median():.3f} (N={len(lo_p)}); MWU one-sided p={p_split:.4f}")
    print("→ Replica el gradiente RPPA con plataforma ortogonal (espectrometria de masas)")

    # Publicar el frame CPTAC para step15_summary
    ctx['cptac'] = cptac



if __name__ == '__main__':
    run(load_data())
