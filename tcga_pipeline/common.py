"""
common.py — carga compartida y clasificacion G1-G4 (TCGA)
==========================================================
Extraido de her2_study_clean_v5.ipynb (celdas 2, 3, 5).
Provee load_data() que devuelve el contexto (ctx) con df, ds, rppa_d,
mediana y constantes, usado por todos los pasos step01..step15.

Cachea ds/df/rppa_d en _cache/ para no releer la matriz de counts (~1 GB)
en cada paso. Usar load_data(force=True) para forzar recarga.
"""
import os, sys, pickle
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')   # headless: guarda figuras sin display
import matplotlib.pyplot as plt

try:
    sys.stdout.reconfigure(encoding='utf-8')
except Exception:
    pass

# Raiz del proyecto (un nivel por encima de tcga_pipeline/)
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.environ.get('HER2_DATA_DIR', ROOT) + os.sep
FIGURES_DIR = os.path.join(ROOT, 'her2_lnbi_paper', 'figures', '')
CACHE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), '_cache', '')
os.makedirs(FIGURES_DIR, exist_ok=True)
os.makedirs(CACHE_DIR, exist_ok=True)

# Paleta de publicacion (G1-G4)
COL = {
    'G1': '#4393C3', 'G2': '#D6604D', 'G3': '#92C5DE', 'G4': '#B2182B',
    'ILC': '#7B2D8B', 'IDC': '#888888',
    'LumA': '#E8A838', 'LumB': '#F4D03F', 'Basal': '#E74C3C', 'Her2e': '#27AE60',
}
matplotlib.rcParams.update({
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.linewidth': 0.8, 'font.size': 11,
    'xtick.major.width': 0.8, 'ytick.major.width': 0.8, 'figure.dpi': 150,
})

PROT_COLS = ['HER2', 'HER2_pY1248', 'HER3', 'HER3_pY1289',
             'ECADHERIN', 'NCADHERIN', 'HEREGULIN']


def pct(series, val):
    """Porcentaje de `val` en una serie (helper compartido)."""
    return (series == val).mean() * 100


def _build():
    """Carga y clasifica desde cero (celdas 3 + 5)."""
    clin = pd.read_csv(DATA_DIR + 'clinical_master.csv', low_memory=False)
    pancan = pd.read_csv(DATA_DIR + 'brca_tcga_pan_can_atlas_2018_clinical_data (2).tsv',
                         sep='\t', low_memory=False)

    # ERBB2 y CDH1 desde raw counts -> log2(CPM+1)
    counts = pd.read_parquet(DATA_DIR + 'TCGA_BRCA_star_counts_matrix.parquet')
    lib = counts.sum(axis=0)
    GENE_IDS = {'ENSG00000141736': 'ERBB2_log2', 'ENSG00000039068': 'CDH1_log2'}
    expr = {}
    for ens, name in GENE_IDS.items():
        log2cpm = np.log2(counts.loc[ens] / lib * 1e6 + 1).reset_index()
        log2cpm.columns = ['pid', name]
        expr[name] = log2cpm

    clin['pid'] = clin['patient_id'].str[:12]
    pancan['pid'] = pancan['Patient ID'].str[:12]
    df = (clin
          .merge(expr['ERBB2_log2'], on='pid', how='inner')
          .merge(expr['CDH1_log2'], on='pid', how='inner')
          .merge(pancan[['pid', 'Subtype', 'Disease Free (Months)',
                         'Disease Free Status', 'Fraction Genome Altered']],
                 on='pid', how='left'))

    df['her2_ihc_score_num'] = df['her2_ihc_score'].map({'0': 0, '1+': 1, '2+': 2, '3+': 3})
    df['os_years'] = pd.to_numeric(df['os_days'], errors='coerce') / 365.25
    df['os_event'] = pd.to_numeric(df['os_event'], errors='coerce')
    df['dfs_months'] = pd.to_numeric(df['Disease Free (Months)'], errors='coerce')
    df['dfs_event'] = df['Disease Free Status'].apply(
        lambda x: 1 if '1:' in str(x) else (0 if '0:' in str(x) else np.nan))

    # RPPA
    rppa_raw = pd.read_csv(DATA_DIR + 'RPPA_expression_matrix (1).csv', index_col=0)
    rppa = rppa_raw.T.copy()
    rppa.index.name = 'barcode'
    rppa.reset_index(inplace=True)
    rppa['pid'] = rppa['barcode'].str[:12]
    for c in PROT_COLS:
        rppa[c] = pd.to_numeric(rppa[c], errors='coerce')
    rppa_d = rppa.sort_values('barcode').groupby('pid').first().reset_index()

    # Clasificacion HER2 + grupos G1-G4
    def classify(row):
        score = str(row.get('her2_ihc_score', '')).strip()
        fish = str(row.get('her2_fish_status', '')).strip()
        if score in ['0', '1+']:
            return 'Negative'
        if score == '2+':
            return 'Positive' if fish == 'Positive' else ('Negative' if fish == 'Negative' else None)
        if score == '3+':
            return 'Positive'
        return None

    df['her2_class'] = df.apply(classify, axis=1)
    ds = df[df['her2_class'].notna()].copy()
    MEDIAN = ds['ERBB2_log2'].median()
    ds['group'] = np.where(
        (ds['her2_class'] == 'Negative') & (ds['ERBB2_log2'] < MEDIAN), 'G1',
        np.where((ds['her2_class'] == 'Negative') & (ds['ERBB2_log2'] >= MEDIAN), 'G2',
        np.where((ds['her2_class'] == 'Positive') & (ds['ERBB2_log2'] < MEDIAN), 'G3', 'G4')))
    ds = ds.merge(rppa_d[['pid'] + PROT_COLS], on='pid', how='left')
    return df, ds, rppa_d, MEDIAN


def load_data(force=False):
    """Devuelve ctx (dict). Usa cache si existe salvo force=True."""
    cache = CACHE_DIR + 'analytic.pkl'
    if os.path.exists(cache) and not force:
        with open(cache, 'rb') as f:
            df, ds, rppa_d, MEDIAN = pickle.load(f)
        print(f'[common] cargado de cache (ds n={len(ds)}, mediana={MEDIAN:.3f})')
    else:
        print('[common] construyendo desde datos crudos...')
        df, ds, rppa_d, MEDIAN = _build()
        with open(cache, 'wb') as f:
            pickle.dump((df, ds, rppa_d, MEDIAN), f)
        print(f'[common] cacheado (ds n={len(ds)}, mediana={MEDIAN:.3f})')
    return {'df': df, 'ds': ds, 'rppa_d': rppa_d, 'MEDIAN_ERBB2': MEDIAN,
            'PROT_COLS': PROT_COLS, 'COL': COL, 'FIGURES_DIR': FIGURES_DIR, 'pct': pct}


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--force', action='store_true', help='reconstruir cache')
    a = ap.parse_args()
    ctx = load_data(force=a.force)
    ds = ctx['ds']
    print('\nDistribucion de grupos:')
    print(ds['group'].value_counts().reindex(['G1', 'G2', 'G3', 'G4']).to_string())
