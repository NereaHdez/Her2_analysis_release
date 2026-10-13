"""
step02_table1.py -- Tabla 1 - Caracteristicas clinico-patologicas G1-G4
Extraido de her2_study_clean_v5.ipynb (celda(s) 9).

Ejecutar suelto:    python step02_table1.py
Via orquestador:    python ../run_tcga.py --steps 02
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
    print("\n============================================================\n# step02_table1: Tabla 1 - Caracteristicas clinico-patologicas G1-G4\n============================================================")
    # ----- celda 9 del notebook -----
    def pct(series, val): return (series==val).mean()*100
    def chi2p(col, val, df_sub=None):
        s = df_sub or ds
        g1 = s[s['group']=='G1']; g2 = s[s['group']=='G2']
        ct = pd.crosstab(
            pd.concat([g1.assign(grp='G1'), g2.assign(grp='G2')])['grp'],
            pd.concat([g1[col]==val, g2[col]==val]))
        _, p, _, _ = chi2_contingency(ct); return p

    # Construir tabla
    rows = []
    groups = ['G1','G2','G3','G4']
    ns = {g: len(ds[ds['group']==g]) for g in groups}

    def row(label, fn, fmt='{:.1f}%'):
        vals = {g: fn(ds[ds['group']==g]) for g in groups}
        return {'Variable': label, **{g: fmt.format(vals[g]) for g in groups}}

    # Histología
    rows.append({'Variable':'─── HISTOLOGÍA ──────────', 'G1':'','G2':'','G3':'','G4':''})
    rows.append(row('ILC, %', lambda s: pct(s['histologic_type'],'Infiltrating Lobular Carcinoma')))
    rows.append(row('IDC, %', lambda s: pct(s['histologic_type'],'Infiltrating Ductal Carcinoma')))
    rows.append(row('Otras, %', lambda s: 100 - pct(s['histologic_type'],'Infiltrating Lobular Carcinoma')
                                              - pct(s['histologic_type'],'Infiltrating Ductal Carcinoma')))

    # Receptor status
    rows.append({'Variable':'─── RECEPTORES ──────────', 'G1':'','G2':'','G3':'','G4':''})
    rows.append(row('ER+, %',  lambda s: pct(s['er_ihc_status'],'Positive')))
    rows.append(row('PR+, %',  lambda s: pct(s['pr_ihc_status'],'Positive')))
    rows.append(row('TNBC, %', lambda s: ((s['er_ihc_status']=='Negative')&(s['pr_ihc_status']=='Negative')).mean()*100))

    # PAM50
    pam_valid = {g: ds[(ds['group']==g) & ds['Subtype'].notna()] for g in groups}
    rows.append({'Variable':'─── PAM50 ──────────────', 'G1':'','G2':'','G3':'','G4':''})
    for sub, label in [('BRCA_LumA','LumA'),('BRCA_LumB','LumB'),
                       ('BRCA_Basal','Basal-like'),('BRCA_Her2','HER2-enriched'),('BRCA_Normal','Normal-like')]:
        rows.append({'Variable':f'{label}, %',
                     **{g: f"{pct(pam_valid[g]['Subtype'], sub):.1f}%" for g in groups}})

    # Molecular/genomic
    rows.append({'Variable':'─── MOLECULAR ──────────', 'G1':'','G2':'','G3':'','G4':''})
    rows.append(row('ERBB2 mRNA, mediana', lambda s: s['ERBB2_log2'].median(), fmt='{:.3f}'))
    rows.append(row('CDH1 mRNA, mediana',  lambda s: s['CDH1_log2'].median(),  fmt='{:.3f}'))
    rows.append(row('FGA, mediana', lambda s: pd.to_numeric(s['Fraction Genome Altered'], errors='coerce').median(), fmt='{:.3f}'))

    # Stage
    rows.append({'Variable':'─── ESTADIO ─────────────', 'G1':'','G2':'','G3':'','G4':''})
    rows.append(row('Estadio I–II, %', lambda s: s['stage_simple'].isin(['I','II']).mean()*100))
    rows.append(row('Estadio III–IV, %', lambda s: s['stage_simple'].isin(['III','IV']).mean()*100))

    tab = pd.DataFrame(rows).set_index('Variable')

    # Añadir N en header
    tab.columns = [f'{g}\n(N={ns[g]})' for g in groups]
    print("═"*80)
    print("TABLA 1 — CARACTERÍSTICAS CLÍNICO-PATOLÓGICAS Y MOLECULARES")
    print("═"*80)
    print(tab.to_string())

    # p-values G1 vs G2
    print("\n── p-values G1 vs G2 (χ²) ──")
    for var, col, val in [
        ('ILC',        'histologic_type','Infiltrating Lobular Carcinoma'),
        ('ER+',        'er_ihc_status',  'Positive'),
        ('PR+',        'pr_ihc_status',  'Positive'),
    ]:
        p = chi2p(col, val)
        print(f"  {var}: p={p:.4f}")

    # PAM50 global
    g12_pam = ds[ds['group'].isin(['G1','G2']) & ds['Subtype'].notna()]
    ct_pam = pd.crosstab(g12_pam['group'], g12_pam['Subtype'])
    _, p_pam, _, _ = chi2_contingency(ct_pam)
    print(f"  PAM50 (global χ²): p={p_pam:.2e}")

    # TNBC
    g12 = ds[ds['group'].isin(['G1','G2'])].copy()
    g12['TNBC'] = (g12['er_ihc_status']=='Negative') & (g12['pr_ihc_status']=='Negative')
    ct_tnbc = pd.crosstab(g12['group'], g12['TNBC'])
    _, p_tnbc, _, _ = chi2_contingency(ct_tnbc)
    print(f"  TNBC: p={p_tnbc:.4f}")

    # Mann-Whitney ERBB2
    u_e2, p_e2 = mannwhitneyu(ds[ds['group']=='G1']['ERBB2_log2'], ds[ds['group']=='G2']['ERBB2_log2'])
    print(f"  ERBB2 mRNA (Mann-Whitney): p={p_e2:.2e}")



if __name__ == '__main__':
    run(load_data())
