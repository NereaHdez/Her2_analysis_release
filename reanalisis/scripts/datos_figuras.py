"""Tablas por paciente para las figuras (mismas definiciones que analisis.py y analisis2.py).

Salida: resultados/fig_tcga.csv (cohorte analítica de TCGA) y resultados/fig_scanb.csv (SCAN-B con HER2 conocido).
"""
import json
import warnings

import numpy as np
import pandas as pd

import analisis as A

warnings.simplefilter('ignore')


def tcga():
    tc = A.carga_tcga()
    coh = tc[~tc.excluir].copy()
    coh['grupo'] = A.grupos(coh, coh.ERBB2.median())
    fish = coh.HER2_FISH_STATUS
    coh['ihc_cat'] = np.select([coh.ihc == 0, coh.ihc == 1, (coh.ihc == 2) & (fish == 'Negative'), (coh.ihc == 2) & (fish == 'Positive'), coh.ihc == 3],
                               ['0', '1+', '2+/ISH−', '2+/ISH+', '3+'], default='')
    for p in ['gistic', 'log2CNA']:
        d = pd.DataFrame(json.load(open(A.D / f'cn_erbb2_{p}.json')))
        coh[p] = d[d.sampleId.str[13:15] == '01'].groupby('patientId')['value'].first().reindex(coh.index)
    pc = pd.read_csv(A.D / 'cbio_brca_tcga_pan_can_atlas_2018_PATIENT.csv', index_col=0)
    coh = coh.join(pc[['PFS_MONTHS', 'PFS_STATUS']])
    cols = ['grupo', 'ihc', 'ihc_cat', 'her2pos', 'ERBB2', 'CDH1', 'ILC', 'ER', 'PR', 'TNBC', 'pam50_oficial', 'pam50_50', 'pam50_48',
            'gistic', 'log2CNA', 'PFS_MONTHS', 'PFS_STATUS']
    coh[cols].to_csv(A.OUT / 'fig_tcga.csv')
    print('TCGA', len(coh), coh.grupo.value_counts().to_dict())


def scanb():
    sb = A.carga_scanb()
    sb['grupo'] = A.grupos(sb, sb.ERBB2.median())
    num = lambda c: pd.to_numeric(sb[c].replace('NA', np.nan), errors='coerce')  # noqa: E731
    sb['RFI_t'], sb['RFI'] = num('relapse free interval days'), num('relapse free interval event')
    sb['OS_t'], sb['OS'] = num('overall survival days'), num('overall survival event')
    cols = ['grupo', 'her2pos', 'ERBB2', 'ILC', 'ER', 'PR', 'TNBC', 'pam50_oficial', 'pam50_50', 'pam50_48', 'RFI_t', 'RFI', 'OS_t', 'OS']
    sb[cols].to_csv(A.OUT / 'fig_scanb.csv')
    print('SCAN-B', len(sb), sb.grupo.value_counts().to_dict())


if __name__ == '__main__':
    tcga()
    scanb()
