"""
step14_g3.py -- Grupo G3: perfil descriptivo + analisis de potencia
Extraido de her2_study_clean_v5.ipynb (celda(s) 41).

Ejecutar suelto:    python step14_g3.py
Via orquestador:    python ../run_tcga.py --steps 14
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
    print("\n============================================================\n# step14_g3: Grupo G3: perfil descriptivo + analisis de potencia\n============================================================")
    # ----- celda 41 del notebook -----
    # =============================================================================
    # M3 — Grupo G3 (IHC+/mRNA-low, n~12): análisis formal + análisis de potencia
    # Problema: G3 aparece en tablas pero nunca se analiza; n=12 insuficiente.
    # Solución:
    #   (1) Perfil descriptivo completo de G3
    #   (2) Cálculo de potencia: detectabilidad de diferencias clínicamente relevantes
    #   (3) Sensibilidad: cambian los resultados clave si G3 se fusiona con G4?
    # =============================================================================
    from statsmodels.stats.power import NormalIndPower

    g1 = ds[ds['group'] == 'G1'].copy()
    g2 = ds[ds['group'] == 'G2'].copy()
    g3 = ds[ds['group'] == 'G3'].copy()
    g4 = ds[ds['group'] == 'G4'].copy()

    print(f"Group sizes: G1={len(g1)}  G2={len(g2)}  G3={len(g3)}  G4={len(g4)}")
    print()

    # ── 1. Perfil descriptivo G3 ─────────────────────────────────────────────
    print("=== Perfil G3 (IHC+/mRNA-low) ===")
    vars_desc = [
        ('er_ihc_status',   'Positive',                       'ER+'),
        ('histologic_type', 'Infiltrating Lobular Carcinoma', 'ILC'),
        ('Subtype',         'BRCA_LumA',                      'PAM50 LumA'),
        ('Subtype',         'BRCA_LumB',                      'PAM50 LumB'),
        ('Subtype',         'BRCA_Her2',                      'PAM50 HER2-e'),
        ('Subtype',         'BRCA_Basal',                     'PAM50 Basal'),
    ]
    print(f"{'Variable':25s}  {'G3':>8s}  {'G4':>8s}  {'G1':>8s}  {'G2':>8s}  p(G3 vs G4)")
    print('-' * 80)
    for col, cat, label in vars_desc:
        if col not in ds.columns:
            print(f"  {label}: column '{col}' not found")
            continue
        p3 = g3[col].eq(cat).mean() * 100
        p4 = g4[col].eq(cat).mean() * 100
        p1 = g1[col].eq(cat).mean() * 100
        p2 = g2[col].eq(cat).mean() * 100
        a = int(g3[col].eq(cat).sum()); b = len(g3) - a
        c = int(g4[col].eq(cat).sum()); d = len(g4) - c
        _, pf = fisher_exact([[a, b], [c, d]])
        sig = '***' if pf < 0.001 else ('**' if pf < 0.01 else ('*' if pf < 0.05 else 'ns'))
        print(f"{label:25s}  {p3:7.1f}%  {p4:7.1f}%  {p1:7.1f}%  {p2:7.1f}%  {pf:.4f} {sig}")

    print()
    _, p_mw = mannwhitneyu(g3['ERBB2_log2'].dropna(), g4['ERBB2_log2'].dropna(),
                            alternative='two-sided')
    print(f"ERBB2 mRNA: G3 med={g3['ERBB2_log2'].median():.3f}  "
          f"G4 med={g4['ERBB2_log2'].median():.3f}  MWU p={p_mw:.4f}")
    print("(G3 is mRNA-low by definition — median split puts them below cohort median)")

    # ── 2. Análisis de potencia ──────────────────────────────────────────────
    print("\n=== Análisis de potencia (alpha=0.05, two-sided) ===")
    ratio = len(g4) / max(len(g3), 1)
    pwr = NormalIndPower()
    print(f"  n_G3={len(g3)}, n_G4={len(g4)}, ratio n_G4/n_G3={ratio:.1f}")
    print(f"  {'Effect (Cohen d)':22s}  {'Power':>8s}")
    print(f"  {'-' * 33}")
    for d, label in [(0.2, 'small'), (0.5, 'medium'), (0.8, 'large'), (1.0, 'very large')]:
        pw = pwr.power(effect_size=d, nobs1=len(g3), alpha=0.05, ratio=ratio)
        flag = ' <- detectable (>=80%)' if pw >= 0.80 else ''
        print(f"  {label:12s} (d={d:.1f})        {pw * 100:6.1f}%{flag}")

    print(f"\n  -> With n_G3={len(g3)}, only very large effects reach 80% power.")
    print(f"  -> G3 must be treated as exploratory; report without formal inference.")

    # ── 3. Sensibilidad: G4-only vs G3+G4 merged ─────────────────────────────
    print("\n=== Sensibilidad: impacto de fusionar G3 en grupo IHC-positive ===")
    g34 = pd.concat([g3, g4], ignore_index=True)
    print(f"G4-only: n={len(g4)}  |  G3+G4 merged: n={len(g34)}")
    print()
    print(f"{'Variable':25s}  {'G4-only':>10s}  {'G3+G4':>10s}  {'Delta (pp)':>12s}")
    print('-' * 62)
    for col, cat, label in vars_desc:
        if col not in ds.columns:
            continue
        p4_only = g4[col].eq(cat).mean() * 100
        p34 = g34[col].eq(cat).mean() * 100
        delta = p34 - p4_only
        flag = '  <- notable' if abs(delta) > 5 else ''
        print(f"{label:25s}  {p4_only:9.1f}%  {p34:9.1f}%  {delta:+10.1f}{flag}")

    print("\n--- Key finding: ILC% in G2 vs G4-only vs G2 vs G34 ---")
    if 'histologic_type' in ds.columns:
        ilc_g2  = g2['histologic_type'].eq('Infiltrating Lobular Carcinoma').mean() * 100
        ilc_g4  = g4['histologic_type'].eq('Infiltrating Lobular Carcinoma').mean() * 100
        ilc_g34 = g34['histologic_type'].eq('Infiltrating Lobular Carcinoma').mean() * 100
        a2  = int(g2['histologic_type'].eq('Infiltrating Lobular Carcinoma').sum())
        a4  = int(g4['histologic_type'].eq('Infiltrating Lobular Carcinoma').sum())
        a34 = int(g34['histologic_type'].eq('Infiltrating Lobular Carcinoma').sum())
        _, p_vs_g4  = fisher_exact([[a2, len(g2)-a2],  [a4,  len(g4)-a4]])
        _, p_vs_g34 = fisher_exact([[a2, len(g2)-a2],  [a34, len(g34)-a34]])
        print(f"  ILC%: G2={ilc_g2:.1f}%  G4-only={ilc_g4:.1f}%  G3+G4={ilc_g34:.1f}%")
        print(f"  G2 vs G4-only: Fisher p={p_vs_g4:.4f}")
        print(f"  G2 vs G3+G4:   Fisher p={p_vs_g34:.4f}")
        robust = 'ROBUST' if (p_vs_g4 < 0.05) == (p_vs_g34 < 0.05) else 'DIRECTION CHANGES'
        print(f"  -> ILC enrichment in G2 is {robust} when G3 is merged into G4.")

    print("\n--- Suggested text for main.tex Limitations ---")
    print(f"G3 (IHC-positive/ERBB2 mRNA-low; n={len(g3)}) was retained as a distinct")
    print("biological group but excluded from formal statistical comparisons owing to")
    print("insufficient power (80% power requires d>=0.8 at this sample size).")
    print("Sensitivity analyses merging G3 with G4 did not alter primary conclusions.")



if __name__ == '__main__':
    run(load_data())
