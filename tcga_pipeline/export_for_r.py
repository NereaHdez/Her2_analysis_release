"""
export_for_r.py -- Puente Python -> R
=====================================
Exporta el dataset analitico (ds) construido por common.py a CSV para que
los pasos en R (r/step*.R) trabajen EXACTAMENTE sobre los mismos datos y la
misma clasificacion G1-G4. common.py sigue siendo la unica fuente de verdad.

Ejecutar:   python export_for_r.py
Salida:     _cache/ds.csv  (dataset analitico, 1 fila por paciente clasificado)

Re-ejecutar cada vez que cambie common.py o los datos crudos.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_data, CACHE_DIR

ctx = load_data()
ds = ctx['ds']

out = os.path.join(CACHE_DIR, 'ds.csv')
ds.to_csv(out, index=False, encoding='utf-8')
print(f'[export_for_r] ds exportado -> {out}  (n={len(ds)}, {ds.shape[1]} columnas)')
print(f'[export_for_r] mediana ERBB2 = {ctx["MEDIAN_ERBB2"]:.4f}')
print('[export_for_r] distribucion de grupos:')
print(ds['group'].value_counts().reindex(['G1', 'G2', 'G3', 'G4']).to_string())
