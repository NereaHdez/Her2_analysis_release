"""
step13_sensitivity.py -- Sensibilidad: umbral + caracterizacion de excluidos
Extraido de her2_study_clean_v5.ipynb (celda(s) 36,37,38).

Ejecutar suelto:    python step13_sensitivity.py
Via orquestador:    python ../run_tcga.py --steps 13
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
    print("\n============================================================\n# step13_sensitivity: Sensibilidad: umbral + caracterizacion de excluidos\n============================================================")
    # ----- celda 36 del notebook -----
    # ══════════════════════════════════════════════════════════════════════════════
    # ANÁLISIS DE SENSIBILIDAD: robustez del umbral de estratificación (M2)
    # ══════════════════════════════════════════════════════════════════════════════

    her2neg = ds[ds['her2_class'] == 'Negative'].copy().reset_index(drop=True)
    MEDIAN_COHORT = ds['ERBB2_log2'].median()

    thresholds = {
        'Q25':                    her2neg['ERBB2_log2'].quantile(0.25),
        'Q33':                    her2neg['ERBB2_log2'].quantile(1/3),
        f'Q50 ★\n({MEDIAN_COHORT:.3f})': MEDIAN_COHORT,
        'Q67':                    her2neg['ERBB2_log2'].quantile(2/3),
        'Q75':                    her2neg['ERBB2_log2'].quantile(0.75),
        'ISH-opt\n(5.767)':       5.767,
    }

    tests = [
        ('ILC',  'histologic_type', 'Infiltrating Lobular Carcinoma'),
        ('ER+',  'er_ihc_status',   'Positive'),
        ('LumA', 'Subtype',         'BRCA_LumA'),
    ]

    print("Columnas:", {col: col in her2neg.columns for _, col, _ in tests})
    print(f"Mediana cohort-wide: {MEDIAN_COHORT:.3f}\n")

    rows = []
    for thr_name, thr_val in thresholds.items():
        lo = her2neg[her2neg['ERBB2_log2'] <  thr_val].reset_index(drop=True)
        hi = her2neg[her2neg['ERBB2_log2'] >= thr_val].reset_index(drop=True)
        row = {'Threshold': thr_name.replace('\n',' '), 'Value': round(thr_val,3),
               'N_low': len(lo), 'N_high': len(hi),
               'pct_high': round(len(hi)/len(her2neg)*100,1)}
        for label, col, cat in tests:
            if col not in her2neg.columns:
                row[f'{label}_low%'] = row[f'{label}_high%'] = row[f'{label}_p'] = np.nan
                continue
            p_lo = lo[col].eq(cat).mean()*100
            p_hi = hi[col].eq(cat).mean()*100
            ct = pd.crosstab(
                np.concatenate([lo[col].eq(cat).values, hi[col].eq(cat).values]),
                np.array(['low']*len(lo)+['high']*len(hi)))
            try:    _, p, _, _ = chi2_contingency(ct)
            except: p = np.nan
            row[f'{label}_low%']  = round(p_lo,1)
            row[f'{label}_high%'] = round(p_hi,1)
            row[f'{label}_p']     = p
        rows.append(row)

    sens = pd.DataFrame(rows)

    def sig(p):
        if pd.isna(p): return 'n/a'
        if p < 0.001:  return f'{p:.2e}***'
        if p < 0.01:   return f'{p:.4f}**'
        if p < 0.05:   return f'{p:.4f}*'
        return                f'{p:.4f} ns'

    print("="*100)
    print(f"{'Threshold':22s} {'Val':>6s} {'N↓':>5s} {'N↑':>5s} {'%↑':>5s}  "
          f"{'ILC↓':>5s} {'ILC↑':>5s} {'p_ILC':>13s}  "
          f"{'ER+↓':>5s} {'ER+↑':>5s} {'p_ER':>13s}  "
          f"{'LumA↓':>6s} {'LumA↑':>6s} {'p_LumA':>13s}")
    print("-"*100)
    for _, r in sens.iterrows():
        print(f"{r['Threshold']:22s} {r['Value']:>6.3f} {r['N_low']:>5.0f} {r['N_high']:>5.0f} "
              f"{r['pct_high']:>4.1f}%  "
              f"{r['ILC_low%']:>5.1f} {r['ILC_high%']:>5.1f} {sig(r['ILC_p']):>13s}  "
              f"{r['ER+_low%']:>5.1f} {r['ER+_high%']:>5.1f} {sig(r['ER+_p']):>13s}  "
              f"{r['LumA_low%']:>6.1f} {r['LumA_high%']:>6.1f} {sig(r['LumA_p']):>13s}")
    print("="*100)

    # ── Figura ────────────────────────────────────────────────────────────────────
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.5))
    fig.patch.set_facecolor('white')
    x = np.arange(len(sens)); w = 0.32
    x_labels = [list(thresholds.keys())[i].replace('★ ','★\n') for i in range(len(sens))]

    for ax, var, title in zip(axes,
        ['ILC','ER+','LumA'],
        ['ILC prevalence','ER+ prevalence','PAM50 Luminal A']):
        lo_v = sens[f'{var}_low%'].values.astype(float)
        hi_v = sens[f'{var}_high%'].values.astype(float)
        p_v  = sens[f'{var}_p'].values.astype(float)
        ax.bar(x-w/2, lo_v, w, color='#4393c3', label='mRNA-low',
               edgecolor='white', lw=0.4, zorder=3)
        ax.bar(x+w/2, hi_v, w, color='#d6604d', label='mRNA-high',
               edgecolor='white', lw=0.4, zorder=3)
        for i,(pl,ph,p) in enumerate(zip(lo_v,hi_v,p_v)):
            sym = '***' if p<0.001 else ('**' if p<0.01 else ('*' if p<0.05 else 'ns'))
            ax.text(i, max(pl,ph)+1.2, sym, ha='center', fontsize=11,
                    color='#222' if sym!='ns' else '#aaa', fontweight='bold')
        act = [i for i,k in enumerate(thresholds.keys()) if '★' in k]
        if act: ax.axvspan(act[0]-.5, act[0]+.5, color='#fff8dc', alpha=0.7, zorder=0)
        ax.set_xticks(x); ax.set_xticklabels(x_labels, fontsize=8)
        ax.set_ylabel(f'{title} (%)', fontsize=10)
        ax.set_title(title, fontsize=11.5, fontweight='bold')
        ax.set_ylim(0, max(hi_v.max(),lo_v.max())*1.3)
        ax.legend(fontsize=8); ax.grid(axis='y', alpha=0.25, lw=0.7)
        ax.spines[['top','right']].set_visible(False)

    fig.text(0.5,-0.03,
        '★ = current threshold  *** p<0.001  ** p<0.01  * p<0.05  ns = not significant\n'
        'Q percentiles within HER2-negative; Q50★ = cohort-wide median (5.276 log2 FPKM-UQ+1)',
        ha='center', fontsize=8, color='#555')
    plt.suptitle('Sensitivity Analysis: ERBB2 mRNA Threshold Robustness',
                 fontsize=12, fontweight='bold', y=1.02)
    plt.tight_layout()
    plt.savefig('her2_lnbi_paper/figures/fig_sensitivity_threshold.pdf', bbox_inches='tight', dpi=300)
    plt.savefig('her2_lnbi_paper/figures/fig_sensitivity_threshold.png', bbox_inches='tight', dpi=150)
    plt.show()
    print("Guardado: fig_sensitivity_threshold.pdf")


    # ----- celda 37 del notebook -----
    # M1a: Pacientes excluidos vs. cohorte analitica

    excluded = df[
        (df['her2_ihc_score'] == '2+') &
        (~df['her2_fish_status'].isin(['Positive','Negative']))
    ].copy().reset_index(drop=True)
    included = ds.copy().reset_index(drop=True)
    print(f'Excluidos n={len(excluded)}, Incluidos n={len(included)}')
    print()

    cat_vars = [
        ('er_ihc_status',   'Positive',                        'ER+'),
        ('histologic_type', 'Infiltrating Lobular Carcinoma',  'ILC'),
        ('Subtype',         'BRCA_LumA',                       'PAM50 LumA'),
        ('er_ihc_status',   'Negative',                        'TNBC proxy'),
    ]
    print(f"{'Variable':30s}  {'Excl':>8s}  {'Incl':>8s}  {'p':>10s}  {'diff':>8s}")
    print('-'*70)
    for col, cat, label in cat_vars:
        if col not in excluded.columns:
            print(f'  !! {col} not found'); continue
        ea = excluded[col].eq(cat).values
        ia = included[col].eq(cat).values
        pe = ea.mean()*100; pi = ia.mean()*100
        ct = pd.crosstab(
            np.concatenate([ea, ia]),
            np.array(['E']*len(ea)+['I']*len(ia)))
        try:    _, p, _, _ = chi2_contingency(ct)
        except: p = float('nan')
        sig = '***' if p<0.001 else ('**' if p<0.01 else ('*' if p<0.05 else 'ns'))
        print(f'{label:30s}  {pe:7.1f}%  {pi:7.1f}%  {p:10.4f} {sig}  {pe-pi:+7.1f}pp')

    if 'ERBB2_log2' in excluded.columns:
        _, pm = mannwhitneyu(excluded['ERBB2_log2'].dropna(), included['ERBB2_log2'].dropna())
        me = excluded['ERBB2_log2'].median(); mi = included['ERBB2_log2'].median()
        sig = '***' if pm<0.001 else ('**' if pm<0.01 else ('*' if pm<0.05 else 'ns'))
        print(f"{'ERBB2 mRNA median':30s}  {me:7.3f}   {mi:7.3f}   {pm:10.4f} {sig}  {me-mi:+7.3f}")

    stage_col = next((c for c in df.columns if 'stage' in c.lower() and 'pathol' in c.lower()), None)
    if stage_col:
        for grp, lbl in [(excluded,'Excluded'),(included,'Included')]:
            e = grp[stage_col].str.contains('Stage I[^V]|Stage II', na=False, regex=True).mean()*100
            print(f'  {lbl} Stage I-II: {e:.1f}%')
    else:
        print('!! stage col not found — check df.columns')

    print('\nSi p > 0.05 en todas: exclusion no introduce sesgo sistematico.')
    print('Si p < 0.05: reportar magnitud en Limitaciones del paper.')


    # ----- celda 38 del notebook -----
    # M1b: Sensibilidad — IHC 2+/ISH desconocido tratados como HER2-negativos

    excl_neg = df[
        (df['her2_ihc_score'] == '2+') &
        (~df['her2_fish_status'].isin(['Positive','Negative']))
    ].copy()
    excl_neg['her2_class'] = 'Negative'

    ds_ext = pd.concat([ds, excl_neg], ignore_index=True)
    MED_EXT = ds_ext['ERBB2_log2'].median()
    her2neg_ext = ds_ext[ds_ext['her2_class'] == 'Negative'].copy()
    her2neg_ext['grp'] = np.where(her2neg_ext['ERBB2_log2'] >= MED_EXT, 'G2', 'G1')
    g1e = her2neg_ext[her2neg_ext['grp']=='G1']
    g2e = her2neg_ext[her2neg_ext['grp']=='G2']

    print(f'Extended HER2-neg: n={len(her2neg_ext)}  G1={len(g1e)}  G2={len(g2e)}')
    print(f'Median extended: {MED_EXT:.3f}  (original: {ds["ERBB2_log2"].median():.3f})')
    print()

    g1o = ds[ds['group']=='G1']; g2o = ds[ds['group']=='G2']
    vars_t = [
        ('histologic_type', 'Infiltrating Lobular Carcinoma', 'ILC'),
        ('er_ihc_status',   'Positive',                       'ER+'),
        ('Subtype',         'BRCA_LumA',                      'PAM50 LumA'),
    ]
    print(f"{'Variable':20s}  G1ext  G2ext  p_ext    | G1orig  G2orig  p_orig   Dir?")
    print('-'*80)
    for col, cat, label in vars_t:
        if col not in her2neg_ext.columns:
            print(f'  !! {col} not found'); continue
        p1e=g1e[col].eq(cat).mean()*100; p2e=g2e[col].eq(cat).mean()*100
        ct_e = pd.crosstab(
            np.concatenate([g1e[col].eq(cat).values, g2e[col].eq(cat).values]),
            np.array(['G1']*len(g1e)+['G2']*len(g2e)))
        try:    _,pe,_,_ = chi2_contingency(ct_e)
        except: pe = float('nan')
        p1o = g1o[col].eq(cat).mean()*100 if col in g1o.columns else float('nan')
        p2o = g2o[col].eq(cat).mean()*100 if col in g2o.columns else float('nan')
        ct_o = pd.crosstab(
            np.concatenate([g1o[col].eq(cat).values, g2o[col].eq(cat).values]),
            np.array(['G1']*len(g1o)+['G2']*len(g2o)))
        try:    _,po,_,_ = chi2_contingency(ct_o)
        except: po = float('nan')
        consistent = 'OK' if (p2e>p1e)==(p2o>p1o) else '!! DISCORDANT'
        se = '***' if pe<0.001 else ('**' if pe<0.01 else ('*' if pe<0.05 else 'ns'))
        so = '***' if po<0.001 else ('**' if po<0.01 else ('*' if po<0.05 else 'ns'))
        print(f'{label:20s}  {p1e:5.1f}% {p2e:5.1f}% {pe:.4f}{se} | {p1o:5.1f}% {p2o:5.1f}% {po:.4f}{so}  {consistent}')

    print('\nOK = finding directionally consistent between original and extended cohort.')
    print('!! DISCORDANT = result changes direction when excluded patients added.')



if __name__ == '__main__':
    run(load_data())
