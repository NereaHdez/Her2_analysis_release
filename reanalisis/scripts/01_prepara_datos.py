"""Prepara las tablas auxiliares a partir de las descargas (paso 1, tras 00_descarga_datos.sh).

- cbio_*_{PATIENT,SAMPLE}.csv: clínica de cBioPortal en formato ancho (una fila por paciente o muestra).
- mapa_ensembl_simbolo.csv: gene_id, gene_name y gene_type de un fichero STAR del GDC.
- pam50_centroides.csv y pam50_mapa.csv: centroides de genefu::pam50.robust (necesita el paquete `rdata`).
"""
import json
from pathlib import Path

import pandas as pd
import rdata

D = Path(__file__).resolve().parents[1] / 'datos'

for st in ['brca_tcga', 'brca_tcga_pan_can_atlas_2018']:
    for t in ['PATIENT', 'SAMPLE']:
        d = pd.DataFrame(json.load(open(D / f'cbio_{st}_{t}.json')))
        clave = 'patientId' if t == 'PATIENT' else 'sampleId'
        d.pivot_table(index=clave, columns='clinicalAttributeId', values='value', aggfunc='first').to_csv(D / f'cbio_{st}_{t}.csv')

g = pd.read_csv(D / 'gdc_star_ejemplo.tsv', sep='\t', comment='#')
g = g[g.gene_id.str.startswith('ENSG')][['gene_id', 'gene_name', 'gene_type']]
g.to_csv(D / 'mapa_ensembl_simbolo.csv', index=False)

o = rdata.read_rda(str(D / 'pam50.robust.rda'))['pam50.robust']
o['centroids'].to_pandas().to_csv(D / 'pam50_centroides.csv')
o['centroids.map'].to_csv(D / 'pam50_mapa.csv', index=False)
print('Tablas auxiliares listas en', D)
