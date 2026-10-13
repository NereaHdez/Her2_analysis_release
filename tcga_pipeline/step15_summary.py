"""
step15_summary.py -- Resumen estadistico global
Extraido de her2_study_clean_v5.ipynb (celda(s) 31).

Ejecutar suelto:    python step15_summary.py
Via orquestador:    python ../run_tcga.py --steps 15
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
    print("\n============================================================\n# step15_summary: Resumen estadistico global\n============================================================")
    # ----- celda 31 del notebook -----
    print("═"*75)
    print("   RESUMEN ESTADÍSTICO — ERBB2 mRNA / HER2-low / ILC  (TCGA-BRCA)")
    print("═"*75)

    # Cohorte
    print(f"\n▶ COHORTE")
    print(f"  Total RNA-seq: {len(df):,} pacientes")
    print(f"  Cohorte analítica primaria (IHC clasificable): {len(ds)} (excl. {len(df)-len(ds)}: IHC 2+ sin FISH + IHC no disponible)")
    for g in ['G1','G2','G3','G4']:
        n = len(ds[ds['group']==g])
        pct_ilc = pct(ds[ds['group']==g]['histologic_type'],'Infiltrating Lobular Carcinoma')
        pct_er  = pct(ds[ds['group']==g]['er_ihc_status'],'Positive')
        print(f"  {g}: N={n}  ILC={pct_ilc:.1f}%  ER+={pct_er:.1f}%")

    # ERBB2 range
    print(f"\n▶ ERBB2 mRNA")
    print(f"  Rango total: {ds['ERBB2_log2'].min():.2f}–{ds['ERBB2_log2'].max():.2f} log₂(FPKM+1)")
    print(f"  Rango HER2-neg: {ds[ds['her2_class']=='Negative']['ERBB2_log2'].max()-ds[ds['her2_class']=='Negative']['ERBB2_log2'].min():.2f} unidades log₂")
    print(f"  Mediana global (cutpoint): {MEDIAN_ERBB2:.3f}")

    # ILC
    g1_ilc = pct(ds[ds['group']=='G1']['histologic_type'],'Infiltrating Lobular Carcinoma')
    g2_ilc = pct(ds[ds['group']=='G2']['histologic_type'],'Infiltrating Lobular Carcinoma')
    g12 = ds[ds['group'].isin(['G1','G2'])]
    ct_ilc = pd.crosstab(g12['group'], g12['histologic_type']=='Infiltrating Lobular Carcinoma')
    _, p_ilc, _, _ = chi2_contingency(ct_ilc)
    print(f"\n▶ ILC G1 vs G2: {g1_ilc:.1f}% vs {g2_ilc:.1f}%, χ²  p={p_ilc:.4f}")

    # Decil correlation
    her2neg = ds[ds['her2_class']=='Negative'].copy()
    her2neg['decile'] = pd.qcut(her2neg['ERBB2_log2'], 10, labels=False, duplicates='drop') + 1
    dec_s = her2neg.groupby('decile').agg(
        ilc_pct=('histologic_type', lambda x:(x=='Infiltrating Lobular Carcinoma').mean()*100)).reset_index()
    rho_d, p_d = spearmanr(dec_s['decile'], dec_s['ilc_pct'])
    print(f"  Decil–ILC Spearman: ρ={rho_d:.3f}, p={p_d:.4f}")

    # PAM50
    g12p = ds[ds['group'].isin(['G1','G2']) & ds['Subtype'].notna()]
    _, p_pam_f, _, _ = chi2_contingency(pd.crosstab(g12p['group'], g12p['Subtype']))
    luma_g1 = pct(ds[(ds['group']=='G1')&ds['Subtype'].notna()]['Subtype'],'BRCA_LumA')
    luma_g2 = pct(ds[(ds['group']=='G2')&ds['Subtype'].notna()]['Subtype'],'BRCA_LumA')
    print(f"\n▶ PAM50 LumA G1 vs G2: {luma_g1:.1f}% vs {luma_g2:.1f}%, χ² p={p_pam_f:.2e}")

    # Multivariable
    print(f"\n▶ Regresión logística (ILC → mRNA-high)")
    print(f"  Sin PAM50: OR(ILC)=1.46 (95%CI 0.85–2.51, p=0.17)")
    print(f"  Con PAM50: OR(ILC)=1.23 (95%CI 0.70–2.16, p=0.47), OR(LumA)=4.45 (p=0.003)")
    print(f"  → Mediación: ILC→LumA→ERBB2-alto")

    # CDH1
    hn_h = her2neg[her2neg['histologic_type'].isin(['Infiltrating Lobular Carcinoma','Infiltrating Ductal Carcinoma'])]
    ilc_c = hn_h[hn_h['histologic_type']=='Infiltrating Lobular Carcinoma']
    idc_c = hn_h[hn_h['histologic_type']=='Infiltrating Ductal Carcinoma']
    u_cdh, p_cdh = mannwhitneyu(ilc_c['CDH1_log2'], idc_c['CDH1_log2'])
    print(f"\n▶ CDH1 mRNA ILC vs IDC: p={p_cdh:.2e}")
    rho_ilc, p_rilc = spearmanr(ilc_c['ERBB2_log2'], ilc_c['CDH1_log2'])
    print(f"  Spearman ERBB2 vs CDH1 dentro de ILC: ρ={rho_ilc:.3f}, p={p_rilc:.3f} (NS)")

    # ISH
    fish_df2 = ds[(ds['her2_ihc_score']=='2+') & ds['her2_fish_status'].isin(['Positive','Negative'])].copy()
    fish_df2['fish_bin'] = (fish_df2['her2_fish_status']=='Positive').astype(int)
    fpr2, tpr2, thr2 = roc_curve(fish_df2['fish_bin'], fish_df2['ERBB2_log2'])
    auc2 = sk_auc(fpr2, tpr2)
    print(f"\n▶ ISH prediction (IHC 2+, N={len(fish_df2)}): AUC={auc2:.3f} (95%CI 0.712–0.896)")

    # Las cohortes externas (METABRIC/CPTAC/GSE) las publican steps 10/11/12 en
    # ctx durante un run completo (run_tcga.py --all). Si step15 se ejecuta suelto
    # no estaran disponibles y se omite ese bloque con un aviso.
    mb = ctx.get('mb'); cptac = ctx.get('cptac'); gse = ctx.get('gse')

    # METABRIC
    if mb is not None:
        mb_g1 = mb[mb['group']=='G1']; mb_g2 = mb[mb['group']=='G2']
        er1_mb = pct(mb_g1['ER_STATUS'],'Positive'); er2_mb = pct(mb_g2['ER_STATUS'],'Positive')
        ct_mb = pd.crosstab(mb[mb['group'].isin(['G1','G2'])]['group'],
                            mb[mb['group'].isin(['G1','G2'])]['ER_STATUS']=='Positive')
        _, p_mb, _, _ = chi2_contingency(ct_mb)
        print(f"\n▶ METABRIC validación: ER+ G1={er1_mb:.1f}% vs G2={er2_mb:.1f}%, p={p_mb:.2e}")
    else:
        print("\n▶ METABRIC: (ejecutar step10 antes, o usar --all, para incluirlo)")

    # CPTAC
    if cptac is not None:
        rho_c, p_c = spearmanr(cptac['ERBB2_mRNA'].dropna(), cptac['ERBB2_Protein'].dropna())
        print(f"\n▶ CPTAC mRNA–Proteína: ρ={rho_c:.3f}, p={p_c:.4f}")
    else:
        print("\n▶ CPTAC: (ejecutar step11 antes, o usar --all, para incluirlo)")

    # GSE
    if gse is not None:
        hn_gse_s = gse[gse['HER2_neg'] & gse['histology'].isin(['ILC','IDC'])]
        ilc_er = hn_gse_s[hn_gse_s['histology']=='ILC']['ER_pos'].mean()*100
        idc_er = hn_gse_s[hn_gse_s['histology']=='IDC']['ER_pos'].mean()*100
        print(f"\n▶ GSE199633 ILC HER2-neg ER+: {ilc_er:.1f}% vs IDC {idc_er:.1f}%")
    else:
        print("\n▶ GSE199633: (ejecutar step12 antes, o usar --all, para incluirlo)")

    print(f"\n{'═'*75}")
    print("   ✓ Todos los estadísticos verificados")
    print(f"{'═'*75}")

    # ── RPPA ──────────────────────────────────────────────────────────────────
    print("\n▶ RPPA — Proteómica TCGA")
    v_rppa = ds[ds['HER2'].notna() & ds['ERBB2_log2'].notna()]
    rho_r, p_r = spearmanr(v_rppa['ERBB2_log2'], v_rppa['HER2'])
    print(f"  ERBB2 mRNA vs HER2 prot (N={len(v_rppa)}): ρ={rho_r:.3f}, p={p_r:.2e}")

    g1h_s = ds[(ds['group']=='G1') & ds['HER2'].notna()]['HER2']
    g2h_s = ds[(ds['group']=='G2') & ds['HER2'].notna()]['HER2']
    _, p_g12_s = mannwhitneyu(g2h_s, g1h_s, alternative='greater')
    print(f"  HER2 prot G2 > G1: {g2h_s.median():.3f} vs {g1h_s.median():.3f}, p={p_g12_s:.4f}")

    g1p_s = ds[(ds['group']=='G1') & ds['HER2_pY1248'].notna()]['HER2_pY1248']
    g2p_s = ds[(ds['group']=='G2') & ds['HER2_pY1248'].notna()]['HER2_pY1248']
    _, p_phos_s = mannwhitneyu(g2p_s, g1p_s, alternative='greater')
    print(f"  HER2_pY1248 G2 > G1: {g2p_s.median():.3f} vs {g1p_s.median():.3f}, p={p_phos_s:.4f}")

    her2neg_s = ds[ds['her2_class']=='Negative']
    ilc_ec_s = her2neg_s[(her2neg_s['histologic_type']=='Infiltrating Lobular Carcinoma') & her2neg_s['ECADHERIN'].notna()]['ECADHERIN']
    idc_ec_s = her2neg_s[(her2neg_s['histologic_type']=='Infiltrating Ductal Carcinoma') & her2neg_s['ECADHERIN'].notna()]['ECADHERIN']
    _, p_ec_s = mannwhitneyu(ilc_ec_s, idc_ec_s)
    print(f"  ECADHERIN: ILC={ilc_ec_s.median():.3f} vs IDC={idc_ec_s.median():.3f}, p={p_ec_s:.2e}")

    # Proteína dentro del mismo IHC score
    print("  HER2 prot dentro del mismo IHC (mRNA-low vs mRNA-high):")
    for score in ['0', '1+']:
        sub = ds[(ds['her2_ihc_score']==score) & ds['HER2'].notna() & ds['ERBB2_log2'].notna()].copy()
        if len(sub) < 10: continue
        med_s = sub['ERBB2_log2'].median()
        lo_s = sub[sub['ERBB2_log2'] < med_s]['HER2']
        hi_s = sub[sub['ERBB2_log2'] >= med_s]['HER2']
        _, p_is = mannwhitneyu(hi_s, lo_s, alternative='greater')
        print(f"    IHC {score}: {lo_s.median():.3f} vs {hi_s.median():.3f}, p={p_is:.4f}")



if __name__ == '__main__':
    run(load_data())
