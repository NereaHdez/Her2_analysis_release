"""
step06_rppa.py -- Proteomica RPPA: global, within-IHC, E-cadherina
Extraido de her2_study_clean_v5.ipynb (celda(s) 17,19,21).

Ejecutar suelto:    python step06_rppa.py
Via orquestador:    python ../run_tcga.py --steps 06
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
    print("\n============================================================\n# step06_rppa: Proteomica RPPA: global, within-IHC, E-cadherina\n============================================================")
    # ----- celda 17 del notebook -----
    # ══════════════════════════════════════════════════════════════════════
    # 7A. ERBB2 mRNA vs HER2 Proteína — correlación global y por grupo
    # ══════════════════════════════════════════════════════════════════════
    # Justificación: validar que el mRNA tiene correlato proteico directo
    # en la misma cohorte (responde la objeción "mRNA ≠ proteína")

    fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    fig.subplots_adjust(wspace=0.40)

    # ── Panel A: scatter global mRNA vs proteína, coloreado por grupo ─────────
    g_colors = {g: COL[g] for g in ['G1','G2','G3','G4']}
    v = ds[ds['HER2'].notna() & ds['ERBB2_log2'].notna()].copy()
    rho_global, p_global = spearmanr(v['ERBB2_log2'], v['HER2'])

    for g in ['G1','G2','G3','G4']:
        sub = v[v['group']==g]
        axes[0].scatter(sub['ERBB2_log2'], sub['HER2'],
                        c=COL[g], alpha=0.45, s=18, label=f'{g} (N={len(sub)})')

    # Línea de regresión
    z = np.polyfit(v['ERBB2_log2'], v['HER2'], 1)
    xl = np.linspace(v['ERBB2_log2'].min(), v['ERBB2_log2'].max(), 100)
    axes[0].plot(xl, np.polyval(z, xl), 'k--', lw=1.5, alpha=0.6)
    axes[0].set_xlabel('ERBB2 mRNA [log₂(FPKM)]')
    axes[0].set_ylabel('HER2 Protein [RPPA log₂-ratio]')
    axes[0].set_title(f'A. ERBB2 mRNA vs HER2 proteína\n'
                      f'Spearman ρ={rho_global:.3f}, p={p_global:.2e} (N={len(v)})', fontsize=10)
    axes[0].legend(fontsize=8, markerscale=1.5)

    # ── Panel B: HER2 proteína por grupo (boxplot) ───────────────────────────
    g4_order = ['G1','G2','G3','G4']
    g4_data  = [ds[(ds['group']==g) & ds['HER2'].notna()]['HER2'].values for g in g4_order]
    bp = axes[1].boxplot(g4_data, patch_artist=True, widths=0.55, notch=False)
    for patch, g in zip(bp['boxes'], g4_order):
        patch.set_facecolor(COL[g]); patch.set_alpha(0.8)
    for med in bp['medians']: med.set_color('black'); med.set_linewidth(2)

    # Anotación mediana
    for i, (g, d) in enumerate(zip(g4_order, g4_data)):
        axes[1].text(i+1, np.median(d)+0.06, f'{np.median(d):.2f}',
                     ha='center', fontsize=8, fontweight='bold', color=COL[g])

    # Kruskal-Wallis 4 grupos
    kw_stat, kw_p = kruskal(*[d for d in g4_data if len(d)>0])
    axes[1].set_xticklabels(['G1\nHER2−/low','G2\nHER2−/high','G3\nHER2+/low','G4\nHER2+/high'],
                             fontsize=8)
    axes[1].set_ylabel('HER2 Protein [RPPA log₂-ratio]')
    axes[1].set_title(f'B. HER2 Protein by Group\nKruskal–Wallis p={kw_p:.2e}', fontsize=10)

    # Bracket G1 vs G2
    g1h = ds[(ds['group']=='G1') & ds['HER2'].notna()]['HER2']
    g2h = ds[(ds['group']=='G2') & ds['HER2'].notna()]['HER2']
    _, p12 = mannwhitneyu(g2h, g1h, alternative='greater')
    y_bracket = axes[1].get_ylim()[1]*0.92
    axes[1].plot([1,1,2,2],[y_bracket-0.3, y_bracket, y_bracket, y_bracket-0.3], 'k-', lw=1)
    axes[1].text(1.5, y_bracket+0.05, f'p={p12:.4f}', ha='center', fontsize=8)

    # ── Panel C: HER2 pY1248 (fosfo) por grupo ──────────────────────────────
    g4_phospho = [ds[(ds['group']==g) & ds['HER2_pY1248'].notna()]['HER2_pY1248'].values
                   for g in g4_order]
    bp2 = axes[2].boxplot(g4_phospho, patch_artist=True, widths=0.55)
    for patch, g in zip(bp2['boxes'], g4_order):
        patch.set_facecolor(COL[g]); patch.set_alpha(0.8)
    for med in bp2['medians']: med.set_color('black'); med.set_linewidth(2)

    g1p = ds[(ds['group']=='G1') & ds['HER2_pY1248'].notna()]['HER2_pY1248']
    g2p = ds[(ds['group']=='G2') & ds['HER2_pY1248'].notna()]['HER2_pY1248']
    _, p_phos = mannwhitneyu(g2p, g1p, alternative='greater')
    kw2, kw_p2 = kruskal(*[d for d in g4_phospho if len(d)>0])

    axes[2].set_xticklabels(['G1\nHER2−/low','G2\nHER2−/high','G3\nHER2+/low','G4\nHER2+/high'],
                             fontsize=8)
    axes[2].set_ylabel('HER2_pY1248 [RPPA log₂-ratio]')
    axes[2].set_title(f'C. Phospho-HER2 (pY1248) by Group\n'
                      f'KW p={kw_p2:.2e} | G1 vs G2: p={p_phos:.4f}', fontsize=10)

    plt.suptitle('Figure S1. HER2 Protein and Phosphorylation by Group (RPPA)', 
                 fontsize=12, y=1.01, fontweight='bold')
    plt.tight_layout()
    plt.savefig(FIGURES_DIR + 'fig_rppa_her2protein.pdf', bbox_inches='tight', dpi=300)
    plt.show()

    print(f"Global ρ(mRNA vs prot)={rho_global:.3f}, p={p_global:.2e}")
    print(f"HER2 proteína: G1={g1h.median():.3f}, G2={g2h.median():.3f}, p(G2>G1)={p12:.4f}")
    print(f"HER2_pY1248:   G1={g1p.median():.3f}, G2={g2p.median():.3f}, p(G2>G1)={p_phos:.4f}")


    # ----- celda 19 del notebook -----
    # ══════════════════════════════════════════════════════════════════════
    # 7B. HER2 proteína dentro del mismo IHC score — el argumento anti-IHC
    # ══════════════════════════════════════════════════════════════════════

    fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    fig.subplots_adjust(wspace=0.42)

    score_results = {}
    for ax_idx, (score, ax) in enumerate(zip(['0', '1+', '2+'], axes)):
        # HER2-negative only: IHC 2+ restricted to ISH-negative
        sub = ds[(ds['her2_ihc_score']==score) & (ds['her2_class']=='Negative') & ds['HER2'].notna() & ds['ERBB2_log2'].notna()].copy()
        if len(sub) < 10:
            ax.text(0.5, 0.5, f'IHC {score}\nN insuficiente', transform=ax.transAxes,
                    ha='center', va='center')
            continue

        # Dividir por mediana de mRNA dentro de cada IHC score
        med_score = sub['ERBB2_log2'].median()
        sub['mrna_group'] = np.where(sub['ERBB2_log2'] < med_score, 'mRNA-low', 'mRNA-high')

        lo = sub[sub['mrna_group']=='mRNA-low']['HER2']
        hi = sub[sub['mrna_group']=='mRNA-high']['HER2']
        _, p_s = mannwhitneyu(hi, lo, alternative='two-sided')
        score_results[score] = {'lo': lo, 'hi': hi, 'p': p_s, 'N': len(sub)}

        # Violin split
        parts_lo = ax.violinplot([lo.values], positions=[0], showmedians=True, widths=0.6)
        parts_hi = ax.violinplot([hi.values], positions=[1], showmedians=True, widths=0.6)
        for parts, color in [(parts_lo, COL['G1']), (parts_hi, COL['G2'])]:
            parts['bodies'][0].set_facecolor(color); parts['bodies'][0].set_alpha(0.8)
            parts['cmedians'].set_color('black'); parts['cmedians'].set_linewidth(2)
            for comp in ['cbars','cmins','cmaxes']: parts[comp].set_color('#666')

        ax.set_xticks([0, 1])
        ax.set_xticklabels([f'mRNA-low\n(N={len(lo)})', f'mRNA-high\n(N={len(hi)})'])
        ax.set_ylabel('HER2 Protein [RPPA log₂-ratio]')
        sig = '***' if p_s < 0.001 else ('**' if p_s < 0.01 else ('*' if p_s < 0.05 else 'NS'))
        ax.set_title(f'IHC score {score} (N={len(sub)})\n'
                     f'Δ median={hi.median()-lo.median():.3f}  p={p_s:.4f} {sig}', fontsize=10)

        # Bracket
        y_max = max(lo.max(), hi.max()) + 0.1
        ax.plot([0, 0, 1, 1], [y_max, y_max+0.1, y_max+0.1, y_max], 'k-', lw=1)
        ax.text(0.5, y_max+0.15, sig, ha='center', fontsize=11)

    plt.suptitle('Figure 3. HER2 Protein by ERBB2 mRNA Level Within the Same IHC Score\n'
                 'Same IHC score, different HER2 protein: mRNA adds independent information',
                 fontsize=11, y=1.03, fontweight='bold')
    plt.tight_layout()
    plt.savefig(FIGURES_DIR + 'fig_rppa_withinIHC.pdf', bbox_inches='tight', dpi=300)
    plt.show()

    for score, res in score_results.items():
        print(f"IHC {score} (N={res['N']}): mRNA-low={res['lo'].median():.3f} "
              f"vs mRNA-high={res['hi'].median():.3f} → p={res['p']:.4f}")


    # ----- celda 21 del notebook -----
    # ══════════════════════════════════════════════════════════════════════
    # 7C. ECADHERIN proteína — ILC vs IDC + relación mRNA/proteína
    # ══════════════════════════════════════════════════════════════════════

    fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    fig.subplots_adjust(wspace=0.40)

    her2neg = ds[ds['her2_class']=='Negative'].copy()

    # ── Panel A: ECADHERIN proteína por histología ───────────────────────────
    ilc_ec = her2neg[(her2neg['histologic_type']=='Infiltrating Lobular Carcinoma') &
                      her2neg['ECADHERIN'].notna()]['ECADHERIN']
    idc_ec = her2neg[(her2neg['histologic_type']=='Infiltrating Ductal Carcinoma') &
                      her2neg['ECADHERIN'].notna()]['ECADHERIN']
    _, p_ec = mannwhitneyu(ilc_ec, idc_ec)

    for i, (data, label, color) in enumerate([(idc_ec,'IDC',COL['IDC']),(ilc_ec,'ILC',COL['ILC'])]):
        parts = axes[0].violinplot([data.values], positions=[i], showmedians=True, widths=0.6)
        parts['bodies'][0].set_facecolor(color); parts['bodies'][0].set_alpha(0.8)
        parts['cmedians'].set_color('black'); parts['cmedians'].set_linewidth(2)
        for comp in ['cbars','cmins','cmaxes']: parts[comp].set_color('#666')
        axes[0].text(i, data.min()-0.2, f'n={len(data)}', ha='center', fontsize=9)

    axes[0].set_xticks([0,1]); axes[0].set_xticklabels(['IDC','ILC'])
    axes[0].set_ylabel('E-cadherin Protein [RPPA log₂-ratio]')
    axes[0].set_title(f'A. E-cadherin Protein: ILC vs IDC\np={p_ec:.2e}', fontsize=10)

    # ── Panel B: scatter CDH1 mRNA vs ECADHERIN proteína por histología ──────
    for hist, label, color, marker in [
        ('Infiltrating Ductal Carcinoma',  'IDC', COL['IDC'], 'o'),
        ('Infiltrating Lobular Carcinoma', 'ILC', COL['ILC'], '^'),
    ]:
        sub = her2neg[(her2neg['histologic_type']==hist) &
                       her2neg['ECADHERIN'].notna() & her2neg['CDH1_log2'].notna()]
        rho_s, p_s = spearmanr(sub['ECADHERIN'], sub['CDH1_log2'])
        axes[1].scatter(sub['CDH1_log2'], sub['ECADHERIN'],
                        c=color, alpha=0.4, s=15, marker=marker,
                        label=f'{label} ρ={rho_s:.3f} (p={p_s:.3f})')

    axes[1].set_xlabel('CDH1 mRNA [log₂(FPKM)]')
    axes[1].set_ylabel('E-cadherin Protein [RPPA]')
    axes[1].set_title('B. CDH1 mRNA vs E-cadherin Protein\nby Histology (HER2-neg)', fontsize=10)
    axes[1].legend(fontsize=8.5)

    # ── Panel C: HER2 proteína — ILC vs IDC en HER2-neg ─────────────────────
    ilc_h2 = her2neg[(her2neg['histologic_type']=='Infiltrating Lobular Carcinoma') &
                       her2neg['HER2'].notna()]
    idc_h2 = her2neg[(her2neg['histologic_type']=='Infiltrating Ductal Carcinoma') &
                       her2neg['HER2'].notna()]
    _, p_h2 = mannwhitneyu(ilc_h2['HER2'], idc_h2['HER2'], alternative='greater')

    # Scatter mRNA vs proteína HER2 coloreado por histología
    for sub, label, color, marker in [
        (idc_h2, 'IDC', COL['IDC'], 'o'),
        (ilc_h2, 'ILC', COL['ILC'], '^'),
    ]:
        axes[2].scatter(sub['ERBB2_log2'], sub['HER2'],
                        c=color, alpha=0.4, s=15, marker=marker,
                        label=f'{label} (N={len(sub)})')

    hn_v = her2neg[her2neg['HER2'].notna() & her2neg['ERBB2_log2'].notna()]
    rho_hn, p_hn = spearmanr(hn_v['ERBB2_log2'], hn_v['HER2'])
    z2 = np.polyfit(hn_v['ERBB2_log2'], hn_v['HER2'], 1)
    xl2 = np.linspace(hn_v['ERBB2_log2'].min(), hn_v['ERBB2_log2'].max(), 100)
    axes[2].plot(xl2, np.polyval(z2, xl2), 'k--', lw=1.5, alpha=0.6, label='Regression')
    axes[2].set_xlabel('ERBB2 mRNA [log₂(FPKM)]')
    axes[2].set_ylabel('HER2 Protein [RPPA]')
    axes[2].set_title(f'C. ERBB2 mRNA vs HER2 prot (HER2-neg)\n'
                      f'ρ={rho_hn:.3f}, p={p_hn:.4f} | ILC vs IDC prot: p={p_h2:.3f}', fontsize=10)
    axes[2].legend(fontsize=8.5)

    plt.suptitle('Supplementary Figure S2. E-cadherin and HER2 Proteins in ILC vs IDC',
                 fontsize=12, y=1.01, fontweight='bold')
    plt.tight_layout()
    plt.savefig(FIGURES_DIR + 'figS_ecadherin.pdf', bbox_inches='tight', dpi=300)
    plt.show()

    print(f"ECADHERIN: ILC={ilc_ec.median():.3f} vs IDC={idc_ec.median():.3f}, p={p_ec:.2e}")
    print(f"HER2_prot: ILC={ilc_h2['HER2'].median():.3f} vs IDC={idc_h2['HER2'].median():.3f}, p={p_h2:.3f}")
    print(f"ERBB2_mRNA vs HER2_prot en HER2-neg (N={len(hn_v)}): ρ={rho_hn:.3f}, p={p_hn:.4f}")



if __name__ == '__main__':
    run(load_data())
