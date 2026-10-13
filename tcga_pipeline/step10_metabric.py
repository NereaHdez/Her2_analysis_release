"""
step10_metabric.py -- Validacion externa METABRIC
Extraido de her2_study_clean_v5.ipynb (celda(s) 25).

Ejecutar suelto:    python step10_metabric.py
Via orquestador:    python ../run_tcga.py --steps 10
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
    print("\n============================================================\n# step10_metabric: Validacion externa METABRIC\n============================================================")
    # ----- celda 25 del notebook -----
    import tarfile, os

    # ── Extraer METABRIC ──────────────────────────────────────────────────────
    MB_TAR = DATA_DIR + 'brca_metabric.tar.gz'
    # El tar se expande con prefijo 'brca_metabric/'; usar la carpeta ya
    # presente en la raiz si existe, si no extraer.
    MB_DIR = DATA_DIR + 'brca_metabric/'

    if not os.path.exists(MB_DIR + 'data_mrna_illumina_microarray.txt'):
        with tarfile.open(MB_TAR, 'r:gz') as t:
            t.extractall(DATA_DIR)

    # Leer ERBB2 mRNA (fila de la matriz de expresión)
    mb_mrna_path = MB_DIR + 'data_mrna_illumina_microarray.txt'
    erbb2_mb_row = None
    with open(mb_mrna_path) as f:
        header_mb = f.readline().strip().split('\t')
        for line in f:
            if line.startswith('ERBB2\t'):
                erbb2_mb_row = line.strip().split('\t'); break

    mb_erbb2 = pd.DataFrame({
        'PATIENT_ID': header_mb[2:],
        'ERBB2_mRNA': [float(x) for x in erbb2_mb_row[2:]]
    })

    mb_pat  = pd.read_csv(MB_DIR + 'data_clinical_patient.txt', sep='\t', comment='#')
    mb_samp = pd.read_csv(MB_DIR + 'data_clinical_sample.txt',  sep='\t', comment='#')
    mb_clin = mb_pat.merge(mb_samp[['PATIENT_ID','HER2_STATUS','ER_STATUS','PR_STATUS']], on='PATIENT_ID', how='left')
    mb = mb_clin.merge(mb_erbb2, on='PATIENT_ID', how='inner')

    # Grupos equivalentes
    mb_median = mb['ERBB2_mRNA'].median()
    mb['group'] = np.where(
        (mb['HER2_STATUS']=='Negative') & (mb['ERBB2_mRNA'] <  mb_median), 'G1',
        np.where((mb['HER2_STATUS']=='Negative') & (mb['ERBB2_mRNA'] >= mb_median), 'G2',
        np.where((mb['HER2_STATUS']=='Positive') & (mb['ERBB2_mRNA'] <  mb_median), 'G3', 'G4')))

    print(f"METABRIC: N={len(mb)}, mediana ERBB2={mb_median:.3f}")
    print(f"Grupos: {mb['group'].value_counts().to_dict()}")

    # ── Tabla comparativa TCGA vs METABRIC ────────────────────────────────────
    def stats_row(label, tcga_fn, mb_fn, do_p=True):
        t1 = tcga_fn(ds[ds['group']=='G1']); t2 = tcga_fn(ds[ds['group']=='G2'])
        m1 = mb_fn(mb[mb['group']=='G1']);   m2 = mb_fn(mb[mb['group']=='G2'])
        return {'Variable': label,
                'TCGA G1': f'{t1:.1f}%', 'TCGA G2': f'{t2:.1f}%',
                'MB G1': f'{m1:.1f}%',   'MB G2': f'{m2:.1f}%'}

    comp_rows = [
        stats_row('ER+, %',
                  lambda s: pct(s['er_ihc_status'],'Positive'),
                  lambda s: pct(s['ER_STATUS'],'Positive')),
        stats_row('TNBC, %',
                  lambda s: ((s['er_ihc_status']=='Negative')&(s['pr_ihc_status']=='Negative')).mean()*100,
                  lambda s: ((s['ER_STATUS']=='Negative')&(s['PR_STATUS']=='Negative')&(s['HER2_STATUS']=='Negative')).mean()*100),
        stats_row('ILC, %',
                  lambda s: pct(s['histologic_type'],'Infiltrating Lobular Carcinoma'),
                  lambda s: pct(s['HISTOLOGICAL_SUBTYPE'],'Lobular')),
    ]
    # LumA
    t1_luma = pct(ds[(ds['group']=='G1')&ds['Subtype'].notna()]['Subtype'],'BRCA_LumA')
    t2_luma = pct(ds[(ds['group']=='G2')&ds['Subtype'].notna()]['Subtype'],'BRCA_LumA')
    # NOTA: con corte en mediana global, G2-METABRIC aprox 53-54% LumA (correcto para esta definicion).
    # El 76% en versiones previas usaba Q4 (cuartil superior dentro de HER2-neg), no mediana global.
    m1_luma = pct(mb[(mb['group']=='G1')&mb['CLAUDIN_SUBTYPE'].notna()]['CLAUDIN_SUBTYPE'],'LumA')
    m2_luma = pct(mb[(mb['group']=='G2')&mb['CLAUDIN_SUBTYPE'].notna()]['CLAUDIN_SUBTYPE'],'LumA')
    comp_rows.append({'Variable':'LumA (PAM50/Claudin), %',
                      'TCGA G1':f'{t1_luma:.1f}%','TCGA G2':f'{t2_luma:.1f}%',
                      'MB G1':f'{m1_luma:.1f}%','MB G2':f'{m2_luma:.1f}%'})

    comp_tab = pd.DataFrame(comp_rows).set_index('Variable')
    comp_tab.columns = [f'TCGA N-Low\n(N={len(ds[ds["group"]=="G1"])})',
                        f'TCGA N-High\n(N={len(ds[ds["group"]=="G2"])})',
                        f'METABRIC N-Low\n(N={len(mb[mb["group"]=="G1"])})',
                        f'METABRIC N-High\n(N={len(mb[mb["group"]=="G2"])})']
    print("\nTabla comparativa TCGA vs METABRIC:")
    print(comp_tab.to_string())

    # p-values METABRIC
    mb_g12 = mb[mb['group'].isin(['G1','G2'])]
    ct_er = pd.crosstab(mb_g12['group'], mb_g12['ER_STATUS']=='Positive')
    _, p_mb_er, _, _ = chi2_contingency(ct_er)
    mb_g12['TNBC'] = (mb_g12['ER_STATUS']=='Negative')&(mb_g12['PR_STATUS']=='Negative')&(mb_g12['HER2_STATUS']=='Negative')
    ct_tnbc = pd.crosstab(mb_g12['group'], mb_g12['TNBC'])
    _, p_mb_tnbc, _, _ = chi2_contingency(ct_tnbc)
    ct_ilc = pd.crosstab(mb_g12['group'], mb_g12['HISTOLOGICAL_SUBTYPE']=='Lobular')
    _, p_mb_ilc, _, _ = chi2_contingency(ct_ilc)
    print(f"\np-values METABRIC G1 vs G2: ER+ p={p_mb_er:.2e}  TNBC p={p_mb_tnbc:.2e}  ILC p={p_mb_ilc:.3f}")

    # ── Comparar mediana global vs Q4 para LumA en METABRIC ───────────────────
    # Q4 = cuartil superior dentro de HER2-neg (definición alternativa de G2)
    mb_neg = mb[mb['HER2_STATUS']=='Negative'].copy()
    q75 = mb_neg['ERBB2_mRNA'].quantile(0.75)
    mb_neg['group_q4'] = np.where(mb_neg['ERBB2_mRNA'] >= q75, 'G2_Q4', 'G1_Q4')
    luma_q4_g2 = pct(mb_neg[(mb_neg['group_q4']=='G2_Q4')&mb_neg['CLAUDIN_SUBTYPE'].notna()]['CLAUDIN_SUBTYPE'],'LumA')
    luma_q4_g1 = pct(mb_neg[(mb_neg['group_q4']=='G1_Q4')&mb_neg['CLAUDIN_SUBTYPE'].notna()]['CLAUDIN_SUBTYPE'],'LumA')
    print(f"\n── Definición G2 METABRIC — comparativa:")
    print(f"  Mediana global  → G1={m1_luma:.1f}% LumA  G2={m2_luma:.1f}% LumA  (N_G2={len(mb[mb['group']=='G2'])})")
    print(f"  Q4 (top 25%%)   → G1={luma_q4_g1:.1f}% LumA  G2={luma_q4_g2:.1f}% LumA  (N_G2={len(mb_neg[mb_neg['group_q4']=='G2_Q4'])})")
    print(f"  → Usar la misma definición que en TCGA (mediana global) = {m2_luma:.1f}%")
    print(f"  → Q4 replica mejor el 76% previo pero cambia N y hace G2 más selecto")

    # Publicar el frame METABRIC para que step15_summary pueda reutilizarlo
    ctx['mb'] = mb



if __name__ == '__main__':
    run(load_data())
