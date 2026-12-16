"""Construye la matriz de TCGA-BRCA (log2(CPM+1)) desde la matriz STAR del hub GDC de UCSC Xena.

Xena guarda log2(conteo+1) de los conteos STAR `unstranded` del GDC (60.660 genes, una columna por muestra).
Se recuperan los conteos (2^x - 1), el tamaño de librería es la suma sobre todos los genes y se guardan
solo los genes necesarios. Una muestra por paciente: tumor primario (código 01) y, si hay varias, la primera
por orden alfabético (01A antes que 01B).
Salida: datos/tcga_expr.csv (paciente x genes) y datos/tcga_muestras.csv.
"""
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(__file__).resolve().parents[1] / 'datos'
NUEVO = {'CDCA1': 'NUF2', 'KNTC2': 'NDC80', 'ORC6L': 'ORC6'}
GENES = set(NUEVO.get(g, g) for g in pd.read_csv(D / 'pam50_centroides.csv', index_col=0).index) | {'ERBB2', 'CDH1', 'ESR1', 'GRB7'}
mapa = pd.read_csv(D / 'mapa_ensembl_simbolo.csv').set_index('gene_id')['gene_name']

lib, sel = None, []
for trozo in pd.read_csv(D / 'TCGA-BRCA.star_counts.tsv.gz', sep='\t', index_col=0, chunksize=5000):
    cnt = np.power(2.0, trozo) - 1
    lib = cnt.sum() if lib is None else lib + cnt.sum()
    nombres = mapa.reindex(trozo.index)
    sel.append(cnt[nombres.isin(GENES).values].assign(gen=nombres[nombres.isin(GENES)].values))

sel = pd.concat(sel).groupby('gen').sum()  # genes con varios Ensembl ID: suma de conteos
faltan = GENES - set(sel.index)
print('genes que faltan:', faltan, '| muestras:', len(lib))
expr = np.log2(sel.div(lib, axis=1) * 1e6 + 1).T

info = pd.DataFrame({'muestra': expr.index, 'libreria': lib.reindex(expr.index).values})
info['paciente'] = info.muestra.str[:12]
info['tipo'] = info.muestra.str[13:15]
prim = info[info.tipo == '01'].sort_values('muestra').groupby('paciente').head(1)
print('muestras de tumor primario:', (info.tipo == '01').sum(), '| pacientes:', len(prim))
expr = expr.loc[prim.muestra]
expr.index = prim.paciente.values
expr.index.name = 'paciente'
expr.to_csv(D / 'tcga_expr.csv')
prim.to_csv(D / 'tcga_muestras.csv', index=False)
