"""
step04_logistic.py -- Regresion logistica multivariable (M1/M2/M3)
Extraido de her2_study_clean_v5.ipynb (celda(s) 13,39).

Ejecutar suelto:    python step04_logistic.py
Via orquestador:    python ../run_tcga.py --steps 04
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
from scipy.stats import chi2 as chi2_dist
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_curve, auc, roc_auc_score
import statsmodels.api as sm
from common import load_data, COL, FIGURES_DIR, DATA_DIR


def run(ctx):
    df = ctx['df']; ds = ctx['ds']; rppa_d = ctx['rppa_d']
    MEDIAN_ERBB2 = ctx['MEDIAN_ERBB2']; PROT_COLS = ctx['PROT_COLS']; pct = ctx['pct']
    print("\n============================================================\n# step04_logistic: Regresion logistica multivariable (M1/M2/M3)\n============================================================")
    # ----- celda 13 del notebook -----

    # ── Modelo 1: ILC + ER + IHC (sin PAM50) ──────────────────────────────────
    hn_mv = ds[ds['her2_class']=='Negative'].copy()
    hn_mv = hn_mv[hn_mv['histologic_type'].isin(
        ['Infiltrating Lobular Carcinoma','Infiltrating Ductal Carcinoma'])].copy()

    hn_mv['mRNA_high'] = (hn_mv['ERBB2_log2'] >= MEDIAN_ERBB2).astype(int)
    hn_mv['ILC']       = (hn_mv['histologic_type']=='Infiltrating Lobular Carcinoma').astype(int)
    hn_mv['ER_pos']    = (hn_mv['er_ihc_status']=='Positive').astype(int)
    hn_mv['ihc_num']   = hn_mv['her2_ihc_score_num'].fillna(1)

    m1 = sm.Logit(hn_mv['mRNA_high'],
                  sm.add_constant(hn_mv[['ILC','ER_pos','ihc_num']])
                  ).fit(disp=0)

    print("Modelo 1: mRNA-high ~ ILC + ER + IHC_score")
    print(f"{'Variable':<15} {'OR':>6} {'95%CI-lo':>10} {'95%CI-hi':>10} {'p':>8}")
    print("─"*55)
    for var in ['ILC','ER_pos','ihc_num']:
        c = m1.params[var]; lo,hi = m1.conf_int().loc[var]
        print(f"{var:<15} {np.exp(c):>6.2f} {np.exp(lo):>10.2f} {np.exp(hi):>10.2f} {m1.pvalues[var]:>8.4f}")

    # ── Modelo 2: + PAM50 LumA (mediación) ────────────────────────────────────
    hn_mv2 = hn_mv[hn_mv['Subtype'].notna()].copy()
    hn_mv2['LumA'] = (hn_mv2['Subtype']=='BRCA_LumA').astype(int)

    m2 = sm.Logit(hn_mv2['mRNA_high'],
                  sm.add_constant(hn_mv2[['ILC','ER_pos','ihc_num','LumA']])
                  ).fit(disp=0)

    print("\nModelo 2: mRNA-high ~ ILC + ER + IHC_score + LumA")
    print(f"{'Variable':<15} {'OR':>6} {'95%CI-lo':>10} {'95%CI-hi':>10} {'p':>8}")
    print("─"*55)
    for var in ['ILC','ER_pos','ihc_num','LumA']:
        c = m2.params[var]; lo,hi = m2.conf_int().loc[var]
        print(f"{var:<15} {np.exp(c):>6.2f} {np.exp(lo):>10.2f} {np.exp(hi):>10.2f} {m2.pvalues[var]:>8.4f}")

    print(f"\n→ OR(ILC) sin PAM50: {np.exp(m1.params['ILC']):.2f}  →  con PAM50: {np.exp(m2.params['ILC']):.2f}")
    print(f"→ OR(LumA): {np.exp(m2.params['LumA']):.2f} — es el predictor dominante")
    print(f"\n→ Interpretación: el efecto de ILC está MEDIADO por LumA.")
    print(f"   ILC → LumA (78% de ILC son LumA) → ERBB2 mRNA alto")


    # ----- celda 39 del notebook -----
    # m3: Logistic regression Model 3 — ER+ + ILC + PAM50 LumA

    g12 = ds[ds['group'].isin(['G1','G2'])].copy()
    g12['outcome'] = (g12['group']=='G2').astype(int)
    g12['is_ILC']  = (g12['histologic_type']=='Infiltrating Lobular Carcinoma').astype(int)
    g12['is_ER']   = g12['er_ihc_status'].eq('Positive').astype(int)
    g12['is_LumA'] = g12['Subtype'].eq('BRCA_LumA').astype(int)

    specs = [
        ('M1: ER+ only',         ['is_ER']),
        ('M2: ER+ + ILC',        ['is_ER','is_ILC']),
        ('M3: ER+ + ILC + LumA', ['is_ER','is_ILC','is_LumA']),
    ]

    prev_llf = None; prev_k = 0
    for name, preds in specs:
        sub = g12[['outcome']+preds].dropna()
        X = sm.add_constant(sub[preds])
        try:    res = sm.Logit(sub['outcome'], X).fit(disp=False)
        except Exception as e:
            print(f'{name}: ERROR {e}'); continue
        print(f'\n{name}  N={len(sub)}  AIC={res.aic:.1f}')
        print(f"  {'Predictor':20s}  OR      95%CI            p")
        for pred in preds:
            OR  = np.exp(res.params[pred])
            ci  = np.exp(res.conf_int().loc[pred])
            p   = res.pvalues[pred]
            sig = '***' if p<0.001 else ('**' if p<0.01 else ('*' if p<0.05 else ''))
            print(f'  {pred:20s}  {OR:.2f}  [{ci[0]:.2f}-{ci[1]:.2f}]      {p:.4f} {sig}')
        if prev_llf is not None:
            lr = 2*(res.llf - prev_llf); df = len(preds)-prev_k
            plr = chi2_dist.sf(lr, df)
            print(f'  LR test vs prev: chi2={lr:.2f} df={df} p={plr:.4f}')
        prev_llf = res.llf; prev_k = len(preds)

    print('\nInterpretation:')
    print('  M2 vs M1: LR p < 0.05 means ILC adds signal beyond ER+')
    print('  M3 vs M2: OR(ILC) attenuation = PAM50 LumA mediates ILC effect')
    print('  OR(ILC) in M3 = ILC effect independent of ER+ AND LumA')
    print('  -> Update Table logit in main.tex with M1/M2/M3 values')



if __name__ == '__main__':
    run(load_data())
