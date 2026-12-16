"""Adenda D2, comprobación externa en CPTAC 2020 (proteína HER2 por espectrometría de masas, HER2-negativos clínicos).
Reproduce el bloque CPTAC de analisis_varianza_prediccion.py (mismos modelos M0, M1, M2 ajustados en todo TCGA) y añade
la correlación de M0 sobre los mismos tumores que M1 y M2, porque MIEN1 y PGAP3 faltan en parte de CPTAC.
Escribe resultados/capas/D2_cptac.tsv.
"""
import json
import os
import warnings

os.environ.setdefault('OMP_NUM_THREADS', '2')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '2')

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

import analisis as A

warnings.simplefilter('ignore')
D = A.D
C = D / 'capas'
OUT = A.OUT / 'capas'

LUM = ['ESR1', 'FOXA1', 'GATA3']
AMP = ['ERBB2', 'GRB7', 'STARD3', 'MIEN1', 'PGAP3']
ENTREZ = {2064: 'ERBB2', 2099: 'ESR1', 3169: 'FOXA1', 2625: 'GATA3', 2886: 'GRB7', 10948: 'STARD3', 84299: 'MIEN1',
          93210: 'PGAP3'}
MOD = {'M0': ['ERBB2'], 'M1': AMP, 'M2': AMP + LUM}

# TCGA: mismos pacientes y mismo desenlace que D2
t = pd.read_csv(A.OUT / 'fig_tcga.csv', index_col=0)
E = pd.read_pickle(C / 'tcga_log2cpm_analitica.pkl')       # caché de analisis_varianza_prediccion.py
assert (E['ERBB2'].astype(float) - t.ERBB2).abs().max() < 1e-3
for g in LUM + AMP:
    t[g] = E[g].astype(float)
neg = t[~t.her2pos].copy()
rp = pd.DataFrame(json.load(open(C / 'tcga_rppa.json')))
rp = rp[rp.entrezGeneId == 2064].sort_values('sampleId').groupby('patientId').value.first()
t['HER2p'] = rp.reindex(t.index)
umbral = t.loc[t.her2pos, 'HER2p'].dropna().quantile(0.25)
p2 = neg.join(t[['HER2p']]).dropna(subset=['HER2p']).copy()
p2['y'] = (p2.HER2p >= umbral).astype(int)
p2 = p2[p2.ihc.isin([0, 1, 2])]
y = p2.y.values
print(f'TCGA: n = {len(p2)}, proteína alta = {y.sum()}')

# CPTAC 2020
d = pd.DataFrame(json.load(open(C / 'cptac_mrna_d.json')))
d['gen'] = d.entrezGeneId.map(ENTREZ)
cg = d.sort_values('sampleId').pivot_table(index='patientId', columns='gen', values='value', aggfunc='first')
cp = pd.DataFrame(json.load(open(C / 'cptac_prot.json'))).groupby('patientId').value.first().rename('prot')
cs = pd.concat([pd.DataFrame(json.load(open(C / f))) for f in ('cptac_PATIENT.json', 'cptac_SAMPLE.json')])
cs = cs.pivot_table(index='patientId', columns='clinicalAttributeId', values='value', aggfunc='first')
cx = cg.join(cp, how='inner').join(cs[['ERBB2_UPDATED_CLINICAL_STATUS']])
cx = cx[cx.ERBB2_UPDATED_CLINICAL_STATUS.astype(str).str.lower().str.startswith('neg')]
print(f'CPTAC HER2−: {len(cx)}')

filas = []
for k, cols in MOD.items():
    m = make_pipeline(StandardScaler(), LogisticRegression(penalty=None, max_iter=5000)).fit(p2[cols].astype(float), y)
    dd = cx.dropna(subset=cols + ['prot'])
    Zc = (dd[cols] - dd[cols].mean()) / dd[cols].std(ddof=0)
    Zc = Zc * p2[cols].std(ddof=0).values + p2[cols].mean().values   # misma escala que TCGA, posición y dispersión propias
    s = spearmanr(m.predict_proba(Zc.astype(float).values)[:, 1], dd.prot)
    s0 = spearmanr(dd.ERBB2, dd.prot)                                 # M0 sobre los mismos tumores (un solo predictor: orden de ERBB2)
    filas.append(dict(modelo=k, n=len(dd), rho=s.correlation, p=s.pvalue, rho_M0_mismos=s0.correlation, p_M0_mismos=s0.pvalue))
    print(f'{k}: n = {len(dd)}; rho = {s.correlation:.3f} (p = {s.pvalue:.3f}); ERBB2 solo en los mismos: '
          f'{s0.correlation:.3f} (p = {s0.pvalue:.3f})')

pd.DataFrame(filas).to_csv(OUT / 'D2_cptac.tsv', sep='\t', index=False)
print('->', OUT / 'D2_cptac.tsv')
