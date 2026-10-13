"""
export_counts_for_r.py -- Puente Python -> R para DEG genome-wide
=================================================================
Exporta la matriz de counts CRUDOS (genes x muestras) de los pacientes G1/G2
mas su coldata (group, ER status), usando la clasificacion canonica de
common.py. DESeq2/limma en R necesitan counts enteros sin normalizar.

common.py sigue siendo la unica fuente de la asignacion G1-G4.

Ejecutar:   python export_counts_for_r.py
Salidas:    _cache/counts_g1g2.parquet   (genes x muestras, int)
            _cache/coldata_g1g2.csv      (pid, group, er_status)
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from common import load_data, CACHE_DIR, DATA_DIR

ctx = load_data()
ds = ctx['ds']

# Muestras G1/G2 con grupo y ER (covariable del modelo, como en run_pydeseq2.py)
g12 = (ds[ds['group'].isin(['G1', 'G2'])]
       [['pid', 'group', 'er_ihc_status']]
       .dropna(subset=['group'])
       .drop_duplicates('pid')
       .set_index('pid'))
g12['er_status'] = g12['er_ihc_status'].fillna('Unknown')

# Counts crudos (genes x muestras); columnas = pid de 12 caracteres
counts = pd.read_parquet(DATA_DIR + 'TCGA_BRCA_star_counts_matrix.parquet')
shared = [p for p in g12.index if p in counts.columns]
counts_sub = counts[shared].astype('int32')          # genes x muestras
counts_sub.index.name = 'ensembl'
coldata = g12.loc[shared, ['group', 'er_status']].copy()
coldata.index.name = 'pid'

# Guardar. Columna 'ensembl' explicita + sin indice de pandas -> R lee limpio.
counts_out = os.path.join(CACHE_DIR, 'counts_g1g2.parquet')
coldata_out = os.path.join(CACHE_DIR, 'coldata_g1g2.csv')
counts_sub.reset_index().to_parquet(counts_out, index=False)
coldata.reset_index().to_csv(coldata_out, index=False)

print(f'[export_counts] counts -> {counts_out}  ({counts_sub.shape[0]} genes x {counts_sub.shape[1]} muestras)')
print(f'[export_counts] coldata -> {coldata_out}')
print(f'[export_counts] G1={int((coldata.group=="G1").sum())}, G2={int((coldata.group=="G2").sum())}')
print(f'[export_counts] ER: {coldata.er_status.value_counts().to_dict()}')
