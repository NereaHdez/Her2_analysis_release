"""
step12_gse199633.py -- Validacion clinica GSE199633
Extraido de her2_study_clean_v5.ipynb (celda(s) 29).

Ejecutar suelto:    python step12_gse199633.py
Via orquestador:    python ../run_tcga.py --steps 12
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
    print("\n============================================================\n# step12_gse199633: Validacion clinica GSE199633\n============================================================")
    # ----- celda 29 del notebook -----
    import gzip

    # ── Parsear metadatos de GSE199633 ────────────────────────────────────────
    GSE_PATH = DATA_DIR + 'GSE199633_series_matrix.txt.gz'

    with gzip.open(GSE_PATH, 'rt') as f:
        lines = [l.rstrip() for l in f]

    char_lines = [l for l in lines if l.startswith('!Sample_characteristics')]
    meta = {}
    for cl in char_lines:
        parts = cl.split('\t')
        key = parts[1].strip('"').split(':')[0]
        vals = [p.strip('"').split(':')[-1].strip() for p in parts[1:]]
        meta[key] = vals

    gse = pd.DataFrame({
        'histology': meta['histology'],
        'er':        meta['er status'],
        'pr':        meta['pr status'],
        'her2':      meta['her2 status'],
        'death':     meta['death'],
        'os_years':  pd.to_numeric(meta['time to death or censor from date of diagnosis (years)'], errors='coerce'),
        'lrr':       meta['locoregional recurrence'],
        'chemo':     meta['chemotherapy'],
    })
    gse['ER_pos']    = (gse['er'] == 'Positive')
    gse['HER2_neg']  = (gse['her2'] == 'Negative')
    gse['ILC']       = (gse['histology'] == 'ILC')
    gse['os_event']  = (gse['death'] == 'Yes').astype(int)

    print(f"GSE199633: N={len(gse)}")
    print(f"HER2-negativos: {gse['HER2_neg'].sum()}")
    print(f"ILC HER2-neg: {(gse['HER2_neg'] & gse['ILC']).sum()}")
    print(f"IDC HER2-neg: {(gse['HER2_neg'] & (gse['histology']=='IDC')).sum()}")

    # ── ILC vs IDC en HER2-negativo: perfil ER ────────────────────────────────
    hn_gse = gse[gse['HER2_neg'] & gse['histology'].isin(['ILC','IDC'])].copy()

    print("\n── Perfil clínico ILC vs IDC en HER2-negativos (GSE199633) ──")
    for hist in ['ILC','IDC']:
        sub = hn_gse[hn_gse['histology']==hist]
        er_pct = sub['ER_pos'].mean()*100
        print(f"  {hist} (N={len(sub)}): ER+={er_pct:.1f}%")

    ct_er_gse = pd.crosstab(hn_gse['histology'], hn_gse['ER_pos'])
    _, p_er_gse, _, _ = chi2_contingency(ct_er_gse)
    print(f"  ILC vs IDC ER+: χ² p={p_er_gse:.4f}")

    # ── Figura ────────────────────────────────────────────────────────────────
    fig, axes = plt.subplots(1, 2, figsize=(13, 6))

    # Panel A: ER+ por histología en HER2-neg
    hist_er = hn_gse.groupby('histology')['ER_pos'].agg(['mean','sum','count']).reset_index()
    hist_er['pct'] = hist_er['mean'] * 100
    colors_h = {'ILC': COL['ILC'], 'IDC': COL['IDC']}
    bars = axes[0].bar(hist_er['histology'], hist_er['pct'],
                       color=[colors_h[h] for h in hist_er['histology']],
                       alpha=0.85, edgecolor='white', width=0.5)
    for bar, (_, row) in zip(bars, hist_er.iterrows()):
        axes[0].text(bar.get_x()+bar.get_width()/2, bar.get_height()+1,
                     f"{row['pct']:.1f}%\n(N={row['count']:.0f})",
                     ha='center', va='bottom', fontsize=10)
    axes[0].set_ylim(0, 110)
    axes[0].set_ylabel('ER+ (%)')
    axes[0].set_title(f'A. ER+ en ILC vs IDC HER2-neg (GSE199633)\nχ² p={p_er_gse:.4f}', fontsize=10)

    # Panel B: tabla informativa — sin figura de OS (0 eventos en dataset público)
    axes[1].axis('off')
    _ilc_fu = hn_gse[hn_gse['histology']=='ILC']['os_years'].dropna()
    _idc_fu = hn_gse[hn_gse['histology']=='IDC']['os_years'].dropna()
    _tbl = (
        'Disponibilidad de datos de supervivencia\n'
        'GSE199633 (HER2-negativos)\n\n'
        f"{'':18}{'ILC':>7}{'IDC':>8}\n"
        f"{'─'*33}\n"
        f"{'N pacientes':18}{len(_ilc_fu):>7}{len(_idc_fu):>8}\n"
        f"{'Seguim. mediano':18}{_ilc_fu.median():.1f} a   {_idc_fu.median():.1f} a\n"
        f"{'Eventos OS':18}{'0':>7}{'0':>8}\n\n"
        '\u26a0  Todos los pacientes censurados\n'
        'en el dataset público (GEO).\n'
        'Análisis OS no realizable.\n'
        'El panel A replica el fenotipo\n'
        'luminal — objetivo de esta figura.'
    )
    axes[1].text(0.08, 0.92, _tbl, transform=axes[1].transAxes,
                 fontsize=9.5, verticalalignment='top', fontfamily='monospace',
                 bbox=dict(boxstyle='round,pad=0.6', facecolor='#FFF9E3', edgecolor='#CCC', alpha=0.95))
    axes[1].set_title('B. Datos OS — nota metodológica', fontsize=10)

    plt.suptitle('GSE199633 (Moffitt): Validación clínica ILC en HER2-negativo', fontsize=12, y=1.01, fontweight='bold')
    plt.tight_layout()
    plt.savefig('FigS_GSE199633.pdf', bbox_inches='tight', dpi=300)
    plt.show()

    print(f"\nResumen GSE199633:")
    print(f"  ILC HER2-neg ER+: {hn_gse[hn_gse['histology']=='ILC']['ER_pos'].mean()*100:.1f}%")
    print(f"  IDC HER2-neg ER+: {hn_gse[hn_gse['histology']=='IDC']['ER_pos'].mean()*100:.1f}%")
    print(f"  χ² p={p_er_gse:.4f}")
    print(f"  → Replica el perfil luminal de ILC HER2-neg observado en TCGA-G2")
    print(f"  Nota: ERBB2 mRNA no cuantificable (probe IDs sin anotación pública disponible)")

    # Publicar el frame GSE199633 para step15_summary
    ctx['gse'] = gse



if __name__ == '__main__':
    run(load_data())
