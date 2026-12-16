"""Adenda D (ADENDA_20261216d_varianza_y_prediccion.md).
D1: descomposición de la varianza del ARNm de ERBB2 en los HER2-negativos (número de copias, metilación del promotor,
programa luminal) en TCGA, con réplica en METABRIC y SCAN-B.
D2: ¿predice el transcriptoma la proteína HER2 (RPPA) mejor que ERBB2 solo? Validación cruzada repetida en TCGA y
comprobación externa en CPTAC 2020. Escribe resultados/capas/D*.tsv y resultados/RESUMEN_D.md.
"""
import itertools
import json
import os
import sys
import warnings

os.environ.setdefault('OMP_NUM_THREADS', '4')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '4')

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import pearsonr, spearmanr
from sklearn.linear_model import ElasticNetCV, LinearRegression, LogisticRegression, LogisticRegressionCV
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import KFold, RepeatedStratifiedKFold, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

import analisis as A

warnings.simplefilter('ignore')
R, D = A.R, A.D
C = D / 'capas'
OUT = A.OUT / 'capas'
SEM, NB = A.SEMILLA, A.NBOOT
rng = np.random.default_rng(SEM)
lineas = []


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    lineas.append(s)


LUM = ['ESR1', 'FOXA1', 'GATA3']
AMP = ['ERBB2', 'GRB7', 'STARD3', 'MIEN1', 'PGAP3']
EXTRA = ['TFAP2C', 'TFAP2A', 'PAX2']
ENTREZ = {2064: 'ERBB2', 2099: 'ESR1', 3169: 'FOXA1', 2625: 'GATA3', 2886: 'GRB7', 10948: 'STARD3', 84299: 'MIEN1',
          93210: 'PGAP3', 7022: 'TFAP2C', 7020: 'TFAP2A', 5076: 'PAX2'}


# ── datos ───────────────────────────────────────────────────────────────────────────────────────────────
def tcga_log2cpm(pacientes):
    """log2(CPM+1) de todos los genes, como construye_tcga_xena.py (librería = suma de todos los genes, sin redondear)."""
    cache = C / 'tcga_log2cpm_analitica.pkl'
    if cache.exists():
        return pd.read_pickle(cache)
    mu = pd.read_csv(D / 'tcga_muestras.csv').set_index('paciente').loc[pacientes, 'muestra']
    mapa = pd.read_csv(D / 'mapa_ensembl_simbolo.csv').set_index('gene_id')['gene_name']
    partes, lib = [], None
    for tr in pd.read_csv(D / 'TCGA-BRCA.star_counts.tsv.gz', sep='\t', index_col=0, chunksize=5000,
                          usecols=lambda c: c == 'Ensembl_ID' or c in set(mu.values)):
        c = np.power(2.0, tr) - 1
        lib = c.sum() if lib is None else lib + c.sum()
        c['gen'] = mapa.reindex(c.index).values
        partes.append(c.dropna(subset=['gen']))
    c = pd.concat(partes).groupby('gen').sum()
    e = np.log2(c.div(lib, axis=1) * 1e6 + 1)[mu.values]
    e.columns = mu.index
    e = e.T.astype('float32')
    e.to_pickle(cache)
    return e


def cbio_genes(f):
    d = pd.DataFrame(json.load(open(C / f)))
    d['gen'] = d.entrezGeneId.map(ENTREZ)
    return d.sort_values('sampleId').pivot_table(index='patientId', columns='gen', values='value', aggfunc='first')


t = pd.read_csv(A.OUT / 'fig_tcga.csv', index_col=0)
E = tcga_log2cpm(list(t.index))
dif = (E['ERBB2'].astype(float) - t.ERBB2).abs().max()
log(f'TCGA: {E.shape[0]} pacientes × {E.shape[1]} genes; ERBB2 recalculado frente al de los grupos: máx. |dif| = {dif:.2e}')
assert dif < 1e-3
for g in LUM + AMP + EXTRA:
    t[g] = E[g].astype(float)
neg = t[~t.her2pos].copy()

# metilación del promotor (definición de C3)
TSS = 39687914
son = pd.read_csv(C / 'tcga_metilacion_sondas.csv', index_col=0)
met = pd.read_csv(C / 'tcga_metilacion_erbb2.csv', index_col=0)
met = met[met.index.str[13:15] == '01'].sort_index()
met.index = met.index.str[:12]
met = met[~met.index.duplicated()]
prom = son[(son.chromstart >= TSS - 1500) & (son.chromstart <= TSS + 500)].index
neg['beta_prom'] = met[prom].mean(axis=1).reindex(neg.index)


# ── D1. Descomposición de la varianza ───────────────────────────────────────────────────────────────────
def r2(y, X):
    if X.shape[1] == 0:
        return 0.0
    return LinearRegression().fit(X, y).score(X, y)


def descompone(d, bloques):
    """R² solo, único, LMG por bloque y R² total. bloques: dict nombre -> lista de columnas."""
    y = d['ERBB2'].values
    Z = {b: StandardScaler().fit_transform(d[cols].astype(float).values) for b, cols in bloques.items()}
    nombres = list(bloques)
    cache = {}

    def r2s(sub):
        k = tuple(sorted(sub))
        if k not in cache:
            cache[k] = r2(y, np.hstack([Z[b] for b in k]) if k else np.empty((len(y), 0)))
        return cache[k]

    tot = r2s(nombres)
    res = {'total': tot}
    for b in nombres:
        res[f'{b}_solo'] = r2s([b])
        res[f'{b}_unico'] = tot - r2s([x for x in nombres if x != b])
        lmg = []
        for orden in itertools.permutations(nombres):
            antes = list(orden[:orden.index(b)])
            lmg.append(r2s(antes + [b]) - r2s(antes))
        res[f'{b}_LMG'] = float(np.mean(lmg))
    return res


def bootstrap_desc(d, bloques, nb=NB):
    filas = []
    for _ in range(nb):
        i = rng.integers(0, len(d), len(d))
        filas.append(descompone(d.iloc[i], bloques))
    return pd.DataFrame(filas)


def r2_cv(d, cols, reps=10):
    y, X = d['ERBB2'].values, d[cols].astype(float).values
    v = []
    for r_ in range(reps):
        pred = np.zeros(len(y))
        for tr, te in KFold(5, shuffle=True, random_state=SEM + r_).split(X):
            m = make_pipeline(StandardScaler(), LinearRegression()).fit(X[tr], y[tr])
            pred[te] = m.predict(X[te])
        v.append(1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum())
    return np.mean(v), np.min(v), np.max(v)


PARC = []


def parciales(d, genes, ajuste, cohorte=None):
    """Correlación parcial (Pearson sobre residuos) de cada gen con ERBB2 ajustando por los otros genes y por `ajuste`."""
    out = {}
    for g in genes:
        otros = [x for x in genes if x != g] + ajuste
        Xo = sm.add_constant(d[otros].astype(float))
        ry = sm.OLS(d.ERBB2, Xo).fit().resid
        rg = sm.OLS(d[g].astype(float), Xo).fit().resid
        out[g] = tuple(pearsonr(ry, rg))
        if cohorte:
            PARC.append({'cohorte': cohorte, 'gen': g, 'r_parcial': out[g][0], 'p': out[g][1], 'n': len(d),
                         'rho_simple': spearmanr(d[g], d.ERBB2).correlation, 'r_simple': pearsonr(d[g], d.ERBB2)[0]})
    return out


def informe_d1(d, bloques, nombre, cv=True):
    d = d.dropna(subset=['ERBB2'] + sum(bloques.values(), []))
    res = descompone(d, bloques)
    bt = bootstrap_desc(d, bloques)
    log(f'\n### {nombre}: n = {len(d)}; R² total = {res["total"]:.3f} (IC95 {bt.total.quantile(.025):.3f}-{bt.total.quantile(.975):.3f})')
    if cv:
        m, lo, hi = r2_cv(d, sum(bloques.values(), []))
        log(f'  R² por validación cruzada 10×5: {m:.3f} (rango {lo:.3f}-{hi:.3f})')
    filas = []
    for b in bloques:
        ic = lambda k: f'{bt[k].quantile(.025):.3f} a {bt[k].quantile(.975):.3f}'  # noqa: E731
        log(f'  {b:<10} solo {res[b + "_solo"]:.3f} | único {res[b + "_unico"]:.3f} (IC95 {ic(b + "_unico")}) | LMG {res[b + "_LMG"]:.3f} (IC95 {ic(b + "_LMG")})')
        filas.append({'cohorte': nombre, 'n': len(d), 'bloque': b, 'R2_total': res['total'], 'R2_solo': res[b + '_solo'],
                      'unico': res[b + '_unico'], 'unico_lo': bt[b + '_unico'].quantile(.025), 'unico_hi': bt[b + '_unico'].quantile(.975),
                      'LMG': res[b + '_LMG'], 'LMG_lo': bt[b + '_LMG'].quantile(.025), 'LMG_hi': bt[b + '_LMG'].quantile(.975)})
    compartida = res['total'] - sum(res[b + '_unico'] for b in bloques)
    log(f'  compartida entre bloques: {compartida:.3f}')
    Z = d.copy()
    cols = sum(bloques.values(), [])
    Z[cols + ['ERBB2']] = (Z[cols + ['ERBB2']] - Z[cols + ['ERBB2']].mean()) / Z[cols + ['ERBB2']].std()
    m = sm.OLS(Z.ERBB2, sm.add_constant(Z[cols].astype(float))).fit()
    log('  coeficientes estandarizados: ' + ', '.join(f'{c} {m.params[c]:+.2f} (p={m.pvalues[c]:.1e})' for c in cols))
    return d, bt, filas


log('\n## D1. Descomposición de la varianza del ARNm de ERBB2 (HER2-negativos)')
bl_tcga = {'copias': ['log2CNA'], 'metilacion': ['beta_prom'], 'luminal': LUM}
d1, bt1, f_tcga = informe_d1(neg, bl_tcga, 'TCGA')
pc = parciales(d1, LUM, ['log2CNA', 'beta_prom'], 'TCGA')
log('  correlaciones parciales con ERBB2 (ajustadas por los otros luminales, número de copias y metilación): ' +
    ', '.join(f'{g} r = {r:+.3f} (p={p:.1e})' for g, (r, p) in pc.items()))
log('  correlación simple con ERBB2: ' + ', '.join(f'{g} rho = {spearmanr(d1[g], d1.ERBB2).correlation:+.3f}' for g in LUM))
log('  exploratorio, reguladores del promotor añadidos uno a uno al modelo completo:')
base_cols = sum(bl_tcga.values(), [])
r2b = r2(d1.ERBB2.values, StandardScaler().fit_transform(d1[base_cols]))
for g in EXTRA:
    dd = d1.dropna(subset=[g])
    m = sm.OLS((dd.ERBB2 - dd.ERBB2.mean()) / dd.ERBB2.std(), sm.add_constant(((dd[base_cols + [g]] - dd[base_cols + [g]].mean()) / dd[base_cols + [g]].std()).astype(float))).fit()
    log(f'    + {g}: ΔR² = {m.rsquared - r2b:+.3f}; coef. est. {m.params[g]:+.2f} (p={m.pvalues[g]:.1e}); rho simple {spearmanr(dd[g], dd.ERBB2).correlation:+.3f}')
# sensibilidad: sin metilación (más pacientes)
log('  sensibilidad sin el bloque de metilación (todos los HER2− con número de copias):')
_, _, f_tcga2 = informe_d1(neg, {'copias': ['log2CNA'], 'luminal': LUM}, 'TCGA sin metilación')

# METABRIC
mp = pd.DataFrame(json.load(open(C / 'metabric_PATIENT.json'))).pivot_table(index='patientId', columns='clinicalAttributeId', values='value', aggfunc='first')
ms = pd.DataFrame(json.load(open(C / 'metabric_SAMPLE.json'))).pivot_table(index='patientId', columns='clinicalAttributeId', values='value', aggfunc='first')
mb = mp.join(ms[[c for c in ms.columns if c not in mp.columns]], how='left').join(cbio_genes('metabric_mrna_d.json'))
cna = pd.DataFrame(json.load(open(C / 'metabric_cna.json'))).groupby('patientId').value.first()
rr = pd.DataFrame(json.load(open(C / 'metabric_rrbs.json'))).groupby('patientId').value.first()
mb['cna'] = pd.to_numeric(cna.reindex(mb.index), errors='coerce')
mb['rrbs'] = pd.to_numeric(rr.reindex(mb.index), errors='coerce')
mb = mb[mb.HER2_STATUS.isin(['Positive', 'Negative']) & mb.ERBB2.notna()]
mn = mb[mb.HER2_STATUS == 'Negative'].copy()
for k in [-1, 1, 2]:
    mn[f'cna_{k:+d}'] = (mn.cna == k).astype(float).where(mn.cna.notna())
log('\n  METABRIC GISTIC en HER2−: ' + str(mn.cna.value_counts(dropna=False).sort_index().to_dict()))
cna_cols = [c for c in ['cna_-1', 'cna_+1', 'cna_+2'] if mn[c].sum() >= 5]
_, _, f_mb = informe_d1(mn, {'copias': cna_cols, 'luminal': LUM}, 'METABRIC (copias + luminal)')
_, _, f_mb2 = informe_d1(mn, {'copias': cna_cols, 'metilacion': ['rrbs'], 'luminal': LUM}, 'METABRIC con RRBS')
d_mb = mn.dropna(subset=['ERBB2'] + cna_cols + LUM)
pc = parciales(d_mb, LUM, cna_cols, 'METABRIC')
log('  correlaciones parciales METABRIC: ' + ', '.join(f'{g} r = {r:+.3f} (p={p:.1e})' for g, (r, p) in pc.items()))
for g in EXTRA:
    log(f'    METABRIC {g}: rho simple con ERBB2 {spearmanr(d_mb[g], d_mb.ERBB2, nan_policy="omit").correlation:+.3f}')

# SCAN-B (solo luminal)
sb = pd.read_csv(A.OUT / 'fig_scanb.csv', index_col=0)
cnt = pd.read_csv(D / 'scanb' / 'GSE202203_RawCounts_gene_3207.tsv.gz', sep='\t', index_col=0)
lib = cnt.sum(axis=0)
for g in LUM + EXTRA + ['ERBB2']:
    sb[g + '_c'] = np.log2(cnt.loc[g] / lib * 1e6 + 1).reindex(sb.index) if g in cnt.index else np.nan
log(f'\n  SCAN-B: ERBB2 recalculado frente al de los grupos: máx. |dif| = {(sb.ERBB2_c - sb.ERBB2).abs().max():.2e}')
for g in LUM + EXTRA:
    sb[g] = sb[g + '_c']
sn = sb[~sb.her2pos].copy()
_, _, f_sb = informe_d1(sn, {'luminal': LUM}, 'SCAN-B (solo luminal)')
pc = parciales(sn.dropna(subset=LUM), LUM, [], 'SCAN-B')
log('  correlaciones parciales SCAN-B: ' + ', '.join(f'{g} r = {r:+.3f} (p={p:.1e})' for g, (r, p) in pc.items()))
for g in EXTRA:
    log(f'    SCAN-B {g}: rho simple con ERBB2 {spearmanr(sn[g], sn.ERBB2, nan_policy="omit").correlation:+.3f}')

pd.DataFrame(f_tcga + f_tcga2 + f_mb + f_mb2 + f_sb).to_csv(OUT / 'D1_varianza.tsv', sep='\t', index=False)
pd.DataFrame(PARC).to_csv(OUT / 'D1_parciales.tsv', sep='\t', index=False)
lum_tcga = [f for f in f_tcga if f['bloque'] == 'luminal'][0]
lum_mb = [f for f in f_mb if f['bloque'] == 'luminal'][0]
crit = lum_tcga['unico_lo'] > 0 and lum_mb['unico_lo'] > 0
log(f'\n  CRITERIO D1 («el programa luminal explica ERBB2 más allá de la dosis génica»): {"SE CUMPLE" if crit else "NO se cumple"} '
    f'(único luminal TCGA {lum_tcga["unico"]:.3f} [{lum_tcga["unico_lo"]:.3f}, {lum_tcga["unico_hi"]:.3f}]; '
    f'METABRIC {lum_mb["unico"]:.3f} [{lum_mb["unico_lo"]:.3f}, {lum_mb["unico_hi"]:.3f}])')

if os.environ.get('SOLO_D1'):
    (R / 'resultados' / 'RESUMEN_D1.md').write_text('# Adenda D, solo D1\n\n```\n' + '\n'.join(lineas) + '\n```\n')
    sys.exit(0)

# ── D2. Predicción de la proteína HER2 ──────────────────────────────────────────────────────────────────
log('\n## D2. ¿Predice el transcriptoma la proteína HER2 (RPPA) mejor que ERBB2 solo? (TCGA, HER2-negativos)')
rp = pd.DataFrame(json.load(open(C / 'tcga_rppa.json')))
rp = rp[rp.entrezGeneId == 2064].sort_values('sampleId').groupby('patientId').value.first()
t['HER2p'] = rp.reindex(t.index)
umbral = t.loc[t.her2pos, 'HER2p'].dropna().quantile(0.25)
p2 = neg.join(t[['HER2p']]).dropna(subset=['HER2p']).copy()
p2['y'] = (p2.HER2p >= umbral).astype(int)
p2 = p2[p2.ihc.isin([0, 1, 2])]
log(f'  n = {len(p2)}; proteína alta (≥ {umbral:.3f}, Q1 de HER2+): {p2.y.sum()} ({100 * p2.y.mean():.1f} %)')
for g in ['0', '1', '2']:
    p2[f'ihc_{g}'] = (p2.ihc == int(g)).astype(float)
EP = E.loc[p2.index]
EP = EP.loc[:, (EP.mean() > 1)]          # genes expresados (log2CPM medio > 1), definido sin mirar la proteína
log(f'  genes expresados disponibles para M3: {EP.shape[1]}')

MOD = {'M0': ['ERBB2'], 'M1': AMP, 'M2': AMP + LUM, 'MI': ['ihc_1', 'ihc_2'], 'MI+0': ['ihc_1', 'ihc_2', 'ERBB2']}


def ajusta_pequeno(Xtr, ytr, Xte, continuo=False):
    if continuo:
        m = make_pipeline(StandardScaler(), LinearRegression()).fit(Xtr, ytr)
        return m.predict(Xte)
    m = make_pipeline(StandardScaler(), LogisticRegression(penalty=None, max_iter=5000)).fit(Xtr, ytr)
    return m.predict_proba(Xte)[:, 1]


def ajusta_m3(tr_idx, te_idx, ytr, continuo=False):
    Xtr = EP.iloc[tr_idx]
    var = Xtr.var().sort_values(ascending=False).index[:5000]
    sc = StandardScaler().fit(Xtr[var])
    A_ = sc.transform(Xtr[var])
    B_ = sc.transform(EP.iloc[te_idx][var])
    if continuo:
        m = ElasticNetCV(l1_ratio=[0.1, 0.5, 0.9], n_alphas=20, cv=5, random_state=SEM, n_jobs=1, max_iter=5000).fit(A_, ytr)
        return m.predict(B_), int((m.coef_ != 0).sum())
    m = LogisticRegressionCV(penalty='elasticnet', solver='saga', l1_ratios=[0.1, 0.5, 0.9], Cs=np.logspace(-3, 0, 8),
                             cv=StratifiedKFold(5, shuffle=True, random_state=SEM), scoring='roc_auc', max_iter=3000,
                             n_jobs=1, random_state=SEM, tol=1e-3).fit(A_, ytr)
    return m.predict_proba(B_)[:, 1], int((m.coef_ != 0).sum())


REPS = 10
y = p2.y.values
oof = {k: np.zeros((REPS, len(y))) for k in list(MOD) + ['M3']}
auc_rep = {k: [] for k in oof}
nsel = []
cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=REPS, random_state=SEM)
for i, (tr, te) in enumerate(cv.split(p2, y)):
    r_ = i // 5
    for k, cols in MOD.items():
        X = p2[cols].astype(float).values
        oof[k][r_, te] = ajusta_pequeno(X[tr], y[tr], X[te])
    pr, ns = ajusta_m3(tr, te, y[tr])
    oof['M3'][r_, te] = pr
    nsel.append(ns)
    print(f'  pliegue {i + 1}/50 (M3 con {ns} genes)', flush=True)
for k in oof:
    auc_rep[k] = [roc_auc_score(y, oof[k][r_]) for r_ in range(REPS)]
media = {k: oof[k].mean(0) for k in oof}
log(f'  M3: genes con coeficiente ≠ 0 por pliegue: mediana {int(np.median(nsel))} (rango {min(nsel)}-{max(nsel)})')


def auc_boot(a, b):
    v = []
    for _ in range(NB):
        i = rng.integers(0, len(y), len(y))
        if y[i].min() == y[i].max():
            continue
        v.append(roc_auc_score(y[i], media[a][i]) - roc_auc_score(y[i], media[b][i]))
    return np.percentile(v, [2.5, 97.5])


def pendiente(p):
    p = np.clip(p, 1e-6, 1 - 1e-6)
    lg = np.log(p / (1 - p))
    return sm.Logit(y, sm.add_constant(lg)).fit(disp=0).params[1]


filas = []
for k in ['M0', 'M1', 'M2', 'M3', 'MI', 'MI+0']:
    ref = 'MI' if k == 'MI+0' else 'M0'
    auc = roc_auc_score(y, media[k])
    fila = {'modelo': k, 'auc_oof_media': auc, 'auc_rep_media': np.mean(auc_rep[k]), 'auc_rep_min': np.min(auc_rep[k]),
            'auc_rep_max': np.max(auc_rep[k]), 'AP': average_precision_score(y, media[k]), 'pendiente_calibracion': pendiente(media[k])}
    if k not in ('M0', 'MI'):
        lo, hi = auc_boot(k, ref)
        fila.update({'ref': ref, 'dAUC': auc - roc_auc_score(y, media[ref]), 'dAUC_lo': lo, 'dAUC_hi': hi})
    filas.append(fila)
    log(f'  {k:<5} AUC {auc:.3f} (repeticiones {np.min(auc_rep[k]):.3f}-{np.max(auc_rep[k]):.3f}); AP {fila["AP"]:.3f}; pendiente {fila["pendiente_calibracion"]:.2f}'
        + (f'; ΔAUC frente a {ref} {fila["dAUC"]:+.3f} (IC95 {fila["dAUC_lo"]:+.3f} a {fila["dAUC_hi"]:+.3f})' if 'dAUC' in fila else ''))
td2 = pd.DataFrame(filas)
td2.to_csv(OUT / 'D2_prediccion_proteina.tsv', sep='\t', index=False)
pd.DataFrame(media, index=p2.index).assign(y=y, HER2p=p2.HER2p).to_csv(OUT / 'D2_oof.tsv', sep='\t')

# secundario: proteína continua
log('  secundario, proteína continua (Spearman entre predicción fuera de pliegue y RPPA):')
yc = p2.HER2p.values
for k in ['M0', 'M1', 'M2', 'MI', 'MI+0', 'M3']:
    pred = np.zeros((3, len(yc)))
    for i, (tr, te) in enumerate(RepeatedStratifiedKFold(n_splits=5, n_repeats=3, random_state=SEM).split(p2, y)):
        if k == 'M3':
            pred[i // 5, te] = ajusta_m3(tr, te, yc[tr], continuo=True)[0]
        else:
            X = p2[MOD[k]].astype(float).values
            pred[i // 5, te] = ajusta_pequeno(X[tr], yc[tr], X[te], continuo=True)
    log(f'    {k}: rho = {spearmanr(pred.mean(0), yc).correlation:.3f}')

# externo: CPTAC 2020
log('  comprobación externa en CPTAC 2020 (proteína por espectrometría, HER2-negativos clínicos):')
cg = cbio_genes('cptac_mrna_d.json')
cp = pd.DataFrame(json.load(open(C / 'cptac_prot.json'))).groupby('patientId').value.first().rename('prot')
cs = pd.concat([pd.DataFrame(json.load(open(C / f))) for f in ('cptac_PATIENT.json', 'cptac_SAMPLE.json')])
cs = cs.pivot_table(index='patientId', columns='clinicalAttributeId', values='value', aggfunc='first')   # el estado HER2 está a nivel de paciente
cx = cg.join(cp, how='inner').join(cs[['ERBB2_UPDATED_CLINICAL_STATUS']])
cx = cx[cx.ERBB2_UPDATED_CLINICAL_STATUS.astype(str).str.lower().str.startswith('neg')]
log(f'    CPTAC HER2−: {len(cx)}; valores de ARNm de CPTAC transformados a log2(x+1) si no lo están: máx. ERBB2 {cx.ERBB2.max():.1f}')
if cx.ERBB2.max() > 30:
    cx[AMP + LUM] = np.log2(cx[AMP + LUM] + 1)
for k in ['M0', 'M1', 'M2']:
    cols = MOD[k]
    m = make_pipeline(StandardScaler(), LogisticRegression(penalty=None, max_iter=5000)).fit(p2[cols].astype(float), y)
    dd = cx.dropna(subset=cols + ['prot'])
    Zc = (dd[cols] - dd[cols].mean()) / dd[cols].std(ddof=0)
    Zc = Zc * p2[cols].std(ddof=0).values + p2[cols].mean().values   # misma escala que TCGA, posición y dispersión propias
    s = spearmanr(m.predict_proba(Zc.astype(float).values)[:, 1], dd.prot)
    log(f'    {k}: rho con la proteína = {s.correlation:.3f} (p = {s.pvalue:.2f}, n = {len(dd)})')

m0, mejor = td2.set_index('modelo'), None
crit2 = any((m0.loc[k, 'dAUC'] >= 0.05) and (m0.loc[k, 'dAUC_lo'] > 0) for k in ['M1', 'M2', 'M3'])
crit3 = m0.loc['MI+0', 'dAUC_lo'] > 0
log(f'\n  CRITERIO D2 («el transcriptoma añade información a ERBB2»): {"SE CUMPLE" if crit2 else "NO se cumple"}')
log(f'  CRITERIO D2b («el ARNm añade información a la IHC»): {"SE CUMPLE" if crit3 else "NO se cumple"}')

(R / 'resultados' / 'RESUMEN_D.md').write_text('# Adenda D: salida de analisis_varianza_prediccion.py\n\n```\n' + '\n'.join(lineas) + '\n```\n')
print('->', R / 'resultados' / 'RESUMEN_D.md')
