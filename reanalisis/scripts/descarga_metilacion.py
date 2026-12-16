"""C3 (TCGA): β de las 51 sondas 450K de ERBB2 desde el hub GDC de UCSC Xena (necesita xenaPython).
Salida: datos/capas/tcga_metilacion_erbb2.csv (muestra x sonda) y tcga_metilacion_sondas.csv (posición hg38)."""
from pathlib import Path

import pandas as pd
import xenaPython as xena

D = Path(__file__).resolve().parents[1] / 'datos' / 'capas'
h, ds = 'https://gdc.xenahubs.net', 'TCGA-BRCA.methylation450.tsv'
muestras = xena.dataset_samples(h, ds, None)
pos, vals = xena.dataset_gene_probes_values(h, ds, muestras, ['ERBB2'])
sondas = pd.DataFrame(pos['position'], index=pos['name'])
sondas.to_csv(D / 'tcga_metilacion_sondas.csv')
pd.DataFrame(vals, index=pos['name'], columns=muestras).T.to_csv(D / 'tcga_metilacion_erbb2.csv')
print(len(muestras), 'muestras,', len(sondas), 'sondas')
