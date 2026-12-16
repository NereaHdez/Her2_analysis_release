"""Verificación independiente de las capas nuevas (adendas c y d): METABRIC, amplicón, mutaciones, metilación, proteína
(RPPA y espectrometría), descomposición de la varianza, predicción de la proteína, CPTAC externo, SCAN-B por tratamiento,
MBC, FUSCC y una comprobación de dirección de DESeq2/GSEA.

No importa ningún script del análisis. Parte de los ficheros descargados (conteos STAR de Xena, JSON de cBioPortal,
conteos de SCAN-B, matrices de metilación, datos fuente de FUSCC) y de las tablas de grupos (fig_tcga.csv, fig_scanb.csv),
y recalcula por otra vía:
  - Mann-Whitney (con corrección de empates y de continuidad), Fisher bilateral y Benjamini-Hochberg escritos a mano;
  - R², contribución única y LMG con mínimos cuadrados de numpy;
  - correlaciones parciales con la inversa de la matriz de correlaciones (el análisis usa residuos);
  - Cox con lifelines (el análisis usa statsmodels);
  - regresión logística por Newton escrita a mano y validación cruzada con pliegues propios;
  - en lugar de DESeq2 y GSEA, una t de Welch por gen y una puntuación media por conjunto Hallmark (comprueba la dirección y
    el orden de los conjuntos, no el valor exacto del NES).
Compara cada cifra con las salidas del análisis (resultados/capas/*.tsv y RESUMEN_*.md) y termina con un resumen.

Ejecutar con el entorno principal (requirements.txt, tiene lifelines):
  nice -n 10 python verificacion/verifica_independiente_capas.py
"""
import gzip
import itertools
import json
import os
import re
import sys
from pathlib import Path

os.environ.setdefault('OMP_NUM_THREADS', '4')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '4')
sys.path.append(str(Path(__file__).parent / '_compat'))   # lifelines necesita el sustituto de «future»

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from scipy.stats import hypergeom, norm, rankdata, spearmanr

RE = Path(__file__).resolve().parent.parent / 'reanalisis'
RES, CAP, D = RE / 'resultados', RE / 'resultados' / 'capas', RE / 'datos'
C = D / 'capas'
RC = (RES / 'RESUMEN_CAPAS.md').read_text()
RD = (RES / 'RESUMEN_D.md').read_text()
FILAS = []


def comprueba(nombre, propio, ref, tol=5e-4, rel=False):
    """Apunta OK o FALLA. tol es absoluta salvo rel=True (relativa) o tol='log' (orden de magnitud de un p)."""
    if tol == 'log':
        bien = abs(np.log10(max(propio, 1e-300)) - np.log10(max(ref, 1e-300))) < 0.05
    elif rel:
        bien = abs(propio - ref) <= tol * abs(ref)
    else:
        bien = abs(propio - ref) <= tol
    FILAS.append((bien, nombre, propio, ref))
    print(f"  {'OK   ' if bien else 'FALLA'} {nombre}: propio {propio:.6g} | análisis {ref:.6g}")


def de_resumen(patron, texto=RC, grupo=1):
    m = re.search(patron, texto)
    if m is None:
        raise ValueError(f'no encuentro en el resumen: {patron}')
    return float(m.group(grupo))


# ── estadística a mano ──────────────────────────────────────────────────────────────────────────────────
def mw(a, b):
    """Rango biserial (a frente a b) y p bilateral de Mann-Whitney, aproximación normal con empates y continuidad."""
    a, b = np.asarray(pd.Series(a).dropna(), float), np.asarray(pd.Series(b).dropna(), float)
    n1, n2 = len(a), len(b)
    r = rankdata(np.concatenate([a, b]))
    u = r[:n1].sum() - n1 * (n1 + 1) / 2
    n = n1 + n2
    _, t = np.unique(r, return_counts=True)
    sd = np.sqrt(n1 * n2 / 12 * ((n + 1) - (t ** 3 - t).sum() / (n * (n - 1))))
    z = (abs(u - n1 * n2 / 2) - 0.5) / sd
    return 2 * u / (n1 * n2) - 1, 2 * norm.sf(z)


def auc(y, s):
    y, s = np.asarray(y, bool), np.asarray(s, float)
    r = rankdata(s)
    return (r[y].sum() - y.sum() * (y.sum() + 1) / 2) / (y.sum() * (~y).sum())


def fisher(a, b, c, d):
    """Fisher bilateral por la hipergeométrica: suma de las tablas tan o menos probables que la observada."""
    n1, k, N = a + b, a + c, a + b + c + d
    lo, hi = max(0, k - (N - n1)), min(k, n1)
    pm = hypergeom.pmf(np.arange(lo, hi + 1), N, n1, k)
    return min(1.0, pm[pm <= hypergeom.pmf(a, N, n1, k) * (1 + 1e-7)].sum())


def chi2_yates(tab):
    tab = np.asarray(tab, float)
    N, r, c = tab.sum(), tab.sum(1), tab.sum(0)
    x = N * max(0, abs(tab[0, 0] * tab[1, 1] - tab[0, 1] * tab[1, 0]) - N / 2) ** 2 / (r[0] * r[1] * c[0] * c[1])
    return norm.sf(np.sqrt(x)) * 2


def prop_p(a, b):
    a, b = pd.Series(a).dropna().astype(bool), pd.Series(b).dropna().astype(bool)
    tab = np.array([[a.sum(), (~a).sum()], [b.sum(), (~b).sum()]], float)
    esperado = np.outer(tab.sum(1), tab.sum(0)) / tab.sum()
    return fisher(*tab.ravel().astype(int)) if esperado.min() < 5 else chi2_yates(tab)


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


def r2(y, X):
    if X.shape[1] == 0:
        return 0.0
    A_ = np.column_stack([np.ones(len(y)), X])
    res = y - A_ @ np.linalg.lstsq(A_, y, rcond=None)[0]
    return 1 - (res ** 2).sum() / ((y - y.mean()) ** 2).sum()


def bloques_r2(d, bloques):
    y = d.ERBB2.values.astype(float)
    sub = lambda bs: r2(y, d[sum((bloques[b] for b in bs), [])].values.astype(float)) if bs else 0.0  # noqa: E731
    nombres = list(bloques)
    tot = sub(nombres)
    out = {'total': tot}
    for b in nombres:
        out[b + '_unico'] = tot - sub([x for x in nombres if x != b])
        out[b + '_LMG'] = np.mean([sub(list(o[:o.index(b)]) + [b]) - sub(list(o[:o.index(b)])) for o in itertools.permutations(nombres)])
    return out


def parcial_precision(d, objetivo, gen, resto):
    """Correlación parcial por la inversa de la matriz de correlaciones."""
    cols = [objetivo, gen] + resto
    P = np.linalg.inv(np.corrcoef(d[cols].values.astype(float), rowvar=False))
    return -P[0, 1] / np.sqrt(P[0, 0] * P[1, 1])


def logit_newton(X, y, it=100):
    X = np.column_stack([np.ones(len(y)), X])
    b = np.zeros(X.shape[1])
    for _ in range(it):
        p = 1 / (1 + np.exp(-X @ b))
        g = X.T @ (y - p)
        H = X.T @ (X * (p * (1 - p))[:, None])
        paso = np.linalg.solve(H, g)
        b += paso
        if np.abs(paso).max() < 1e-10:
            break
    return b


def predice(b, X):
    return 1 / (1 + np.exp(-(b[0] + X @ b[1:])))


def cbio(f, entrez=None, ordena=True):
    d = pd.DataFrame(json.load(open(C / f)))
    if entrez is not None:
        d = d[d.entrezGeneId == entrez]
    if ordena:
        d = d.sort_values('sampleId')
    return d.groupby('patientId').value.first()


def cbio_clin(f):
    d = pd.DataFrame(json.load(open(C / f)))
    clave = 'patientId' if 'PATIENT' in f else 'sampleId'
    return d.pivot_table(index=clave, columns='clinicalAttributeId', values='value', aggfunc='first')


def cbio_genes(f, mapa):
    d = pd.DataFrame(json.load(open(C / f)))
    d['gen'] = d.entrezGeneId.map(mapa)
    return d.sort_values('sampleId').pivot_table(index='patientId', columns='gen', values='value', aggfunc='first')


ENTREZ = {2064: 'ERBB2', 2099: 'ESR1', 3169: 'FOXA1', 2625: 'GATA3', 2886: 'GRB7', 10948: 'STARD3', 84299: 'MIEN1', 93210: 'PGAP3'}
LUM = ['ESR1', 'FOXA1', 'GATA3']
AMP = ['ERBB2', 'GRB7', 'STARD3', 'MIEN1', 'PGAP3']

# ══ 1. TCGA: expresión recalculada desde los conteos STAR de Xena ════════════════════════════════════════
print('== 1. TCGA: log2(CPM+1) desde los conteos de Xena (muestra 01 elegida aquí, primera por código)')
t = pd.read_csv(RES / 'fig_tcga.csv', index_col=0)
f_cont = D / 'TCGA-BRCA.star_counts.tsv.gz'
cab = gzip.open(f_cont, 'rt').readline().rstrip('\n').split('\t')
mu = pd.Series([c for c in cab[1:] if c[13:15] == '01'])
mu = mu.groupby(mu.str[:12]).min()
mu = mu.reindex(t.index)
assert mu.notna().all()
mapa = pd.read_csv(D / 'mapa_ensembl_simbolo.csv').set_index('gene_id')['gene_name']
partes, lib = [], None
for tr in pd.read_csv(f_cont, sep='\t', index_col=0, chunksize=5000, usecols=lambda c: c == 'Ensembl_ID' or c in set(mu.values)):
    cnt = np.power(2.0, tr) - 1
    lib = cnt.sum() if lib is None else lib + cnt.sum()
    cnt['gen'] = mapa.reindex(cnt.index).values
    partes.append(cnt.dropna(subset=['gen']))
cnt = pd.concat(partes).groupby('gen').sum()[mu.values]
cnt.columns = mu.index
L = np.log2(cnt.div(lib[mu.values].values, axis=1) * 1e6 + 1).T          # pacientes × genes
comprueba('máx. |ERBB2 propio − ERBB2 de los grupos|', float((L.ERBB2 - t.ERBB2).abs().max()), 0.0, tol=1e-6)
for g in LUM + AMP[1:]:
    t[g] = L[g]
neg = t[t.grupo.isin(['GL-', 'GH-'])].copy()

# ══ 2. Amplicón 17q12 ════════════════════════════════════════════════════════════════════════════════════
print('\n== 2. Amplicón 17q12 (GISTIC)')
ta = pd.read_csv(CAP / 'C2_amplicon.tsv', sep='\t')
amp = pd.DataFrame(json.load(open(C / 'tcga_amplicon_gistic.json')))
for ez, gen in [(2064, 'ERBB2'), (2886, 'GRB7'), (10948, 'STARD3'), (84299, 'MIEN1'), (93210, 'PGAP3')]:
    v = amp[amp.entrezGeneId == ez].sort_values('sampleId').groupby('patientId').value.first().reindex(t.index)
    for g in ['GL-', 'GH-', 'GH+']:
        x = v[t.grupo == g].dropna()
        r_ = ta[(ta.gen == gen) & (ta.grupo == g)].iloc[0]
        comprueba(f'{gen} {g} % amplificación', 100 * (x == 2).mean(), r_['amp_%'], tol=1e-6)
        comprueba(f'{gen} {g} % ganancia', 100 * (x == 1).mean(), r_['ganancia_%'], tol=1e-6)

# ══ 3. Mutaciones ════════════════════════════════════════════════════════════════════════════════════════
print('\n== 3. Mutaciones (MC3), Fisher y BH a mano')
tm = pd.read_csv(CAP / 'C4_mutaciones.tsv', sep='\t').set_index('gen')
mut = pd.DataFrame(json.load(open(C / 'tcga_mutaciones.json')))
NOSIN = {'Missense_Mutation', 'Nonsense_Mutation', 'Frame_Shift_Del', 'Frame_Shift_Ins', 'In_Frame_Del', 'In_Frame_Ins',
         'Splice_Site', 'Nonstop_Mutation', 'Translation_Start_Site'}
mut = mut[mut.mutationType.isin(NOSIN)]
sec = {s[:12] for s in json.load(open(C / 'tcga_secuenciadas.json'))}
ns = neg[neg.index.isin(sec)]
comprueba('HER2− secuenciados', len(ns), 451, tol=0)
HOT = {'L755S', 'V777L', 'D769H', 'D769Y', 'L869R', 'R678Q', 'I767M', 'V842I'}
ps, filas = [], []
for gen, sel in [('ERBB2', mut.entrezGeneId == 2064), ('TP53', mut.entrezGeneId == 7157), ('PIK3CA', mut.entrezGeneId == 5290),
                 ('CDH1', mut.entrezGeneId == 999), ('GATA3', mut.entrezGeneId == 2625), ('MAP3K1', mut.entrezGeneId == 4214),
                 ('ERBB2 hotspot', (mut.entrezGeneId == 2064) & mut.proteinChange.isin(HOT))]:
    x = ns.index.isin(set(mut[sel].patientId))
    a, b = x[ns.grupo.values == 'GL-'], x[ns.grupo.values == 'GH-']
    p = fisher(a.sum(), (~a).sum(), b.sum(), (~b).sum())
    ps.append(p)
    filas.append(gen)
    comprueba(f'{gen} % GL−', 100 * a.mean(), tm.loc[gen, 'GL-_%'], tol=1e-6)
    comprueba(f'{gen} % GH−', 100 * b.mean(), tm.loc[gen, 'GH-_%'], tol=1e-6)
    comprueba(f'{gen} p de Fisher', p, tm.loc[gen, 'p'], tol=1e-6, rel=True)
for gen, q in zip(filas, bh(ps)):
    comprueba(f'{gen} q de BH', q, tm.loc[gen, 'q_BH'], tol=1e-6, rel=True)

# ══ 4. Metilación (TCGA 450K y METABRIC RRBS) ════════════════════════════════════════════════════════════
print('\n== 4. Metilación del promotor')
TSS = 39687914
son = pd.read_csv(C / 'tcga_metilacion_sondas.csv', index_col=0)
met = pd.read_csv(C / 'tcga_metilacion_erbb2.csv', index_col=0)
met = met[met.index.str[13:15] == '01']
met = met.groupby(met.index.str[:12]).apply(lambda d: d.sort_index().iloc[0])
prom = son[(son.chromstart >= TSS - 1500) & (son.chromstart <= TSS + 500)].index
comprueba('sondas en el promotor', len(prom), 16, tol=0)
comprueba('pacientes con 450K en la cohorte', int(met.index.isin(t.index).sum()), 384, tol=0)
t['beta_prom'] = met[prom].mean(axis=1).reindex(t.index)
neg['beta_prom'] = t.beta_prom
x = neg.dropna(subset=['beta_prom'])
comprueba('Spearman β del promotor–ARNm (HER2−)', spearmanr(x.beta_prom, x.ERBB2).correlation,
          de_resumen(r'β del promotor–ARNm en HER2−: rho = (-?[\d.]+)'), tol=5e-4)
ps = []
for sd in son.index:
    a = met.reindex(t.index[t.grupo == 'GH-'])[sd].dropna()
    b = met.reindex(t.index[t.grupo == 'GL-'])[sd].dropna()
    if len(a) > 5 and len(b) > 5:
        ps.append(mw(a, b)[1])
q = bh(ps)
comprueba('sondas comparadas', len(ps), 50, tol=0)
comprueba('sondas con q < 0,05', int((q < 0.05).sum()), int((pd.read_csv(CAP / 'C3_sondas_tcga.tsv', sep='\t').q_BH < 0.05).sum()), tol=0)

# ══ 5. Proteína por RPPA ═════════════════════════════════════════════════════════════════════════════════
print('\n== 5. Proteína HER2 por RPPA (Mann-Whitney a mano)')
t['HER2p'] = cbio('tcga_rppa.json', 2064).reindex(t.index)
neg['HER2p'] = t.HER2p
r = t.dropna(subset=['HER2p'])
comprueba('tumores con RPPA', len(r), 481, tol=0)
comprueba('Spearman ARNm–proteína, todos', spearmanr(r.ERBB2, r.HER2p).correlation, de_resumen(r'RPPA todos: rho = ([\d.]+)'))
hn = r[~r.her2pos].copy()
comprueba('Spearman ARNm–proteína, HER2−', spearmanr(hn.ERBB2, hn.HER2p).correlation, de_resumen(r'RPPA HER2−: rho = ([\d.]+)'))
e, p = mw(hn.loc[hn.grupo == 'GH-', 'HER2p'], hn.loc[hn.grupo == 'GL-', 'HER2p'])
comprueba('rb GH− frente a GL−', e, de_resumen(r'HER2p: mediana .*?rb = \+([\d.]+)'), tol=0.005)
t5 = pd.read_csv(CAP / 'C5_dentro_ihc.tsv', sep='\t').set_index('ihc')
for cat in ['0', '1+', '2+/ISH−']:
    d = hn[hn.ihc_cat == cat]
    alto = d.ERBB2 >= d.ERBB2.median()
    e, p = mw(d.loc[alto, 'HER2p'], d.loc[~alto, 'HER2p'])
    comprueba(f'IHC {cat}: n', len(d), t5.loc[cat, 'n'], tol=0)
    comprueba(f'IHC {cat}: rb', e, t5.loc[cat, 'rb'], tol=1e-9)
    comprueba(f'IHC {cat}: p', p, t5.loc[cat, 'p'], tol=1e-4, rel=True)
umbral = r.loc[r.her2pos, 'HER2p'].quantile(0.25)
hn['alta'] = hn.HER2p >= umbral
comprueba('umbral (Q1 de HER2+)', umbral, de_resumen(r'umbral = Q1 de HER2\+ = ([\d.]+)'))
comprueba('HER2− con proteína alta', int(hn.alta.sum()), 85, tol=0)
comprueba('% con proteína alta en GH−', 100 * hn.loc[hn.grupo == 'GH-', 'alta'].mean(), de_resumen(r'en GH−: ([\d.]+) % con proteína alta'), tol=0.05)
comprueba('% con proteína alta en GL−', 100 * hn.loc[hn.grupo == 'GL-', 'alta'].mean(), de_resumen(r'en GL−: ([\d.]+) %, p ='), tol=0.05)
d = hn[hn.alta].dropna(subset=['gistic'])
comprueba('% amplificados entre los de proteína alta', 100 * (d.gistic == 2).mean(), de_resumen(r'\+2: (\d+) %'), tol=0.5)
X = hn[['ERBB2', 'ILC', 'ER']].astype(float).dropna()
A_ = np.column_stack([np.ones(len(X)), X.values])
coef = np.linalg.lstsq(A_, hn.loc[X.index, 'HER2p'].values, rcond=None)[0]
comprueba('OLS proteína: coeficiente de ILC', coef[2], de_resumen(r'ILC (-[\d.]+) \(p='), tol=5e-4)
print('  reclasificación al azar de IHC 0 ↔ 1+ con otra semilla (la media debe coincidir a ±0,02)')
base = hn[hn.ihc.isin([0, 1, 2])].copy()
rng = np.random.default_rng(1)
for tasa in [0.2, 0.3, 0.4]:
    ef = []
    for _ in range(2000):
        ihc = base.ihc.values.copy()
        cambia = rng.random(len(ihc)) < tasa
        ihc = np.where(cambia & (ihc == 0), 1, np.where(cambia & (ihc == 1), 0, ihc))
        alto = np.zeros(len(ihc), bool)
        for k in (0, 1, 2):
            s_ = ihc == k
            alto[s_] = base.ERBB2.values[s_] >= np.median(base.ERBB2.values[s_])
        s_ = np.isin(ihc, [1, 2])
        ef.append(2 * auc(alto[s_], base.HER2p.values[s_]) - 1)
    comprueba(f'reclasificación {int(tasa * 100)} %: rb medio', float(np.mean(ef)),
              de_resumen(rf'{int(tasa * 100)} %: rb medio \+([\d.]+)'), tol=0.02)

# ══ 6. Espectrometría, MBC y FUSCC ════════════════════════════════════════════════════════════════════════
print('\n== 6. Espectrometría de masas, MBC Project y FUSCC')
pt = cbio('tcga_cptac_prot.json', 2064).reindex(t.index)
d = t.assign(prot=pt).dropna(subset=['prot'])
comprueba('TCGA con CPTAC: n', len(d), 79, tol=0)
comprueba('TCGA con CPTAC: Spearman', spearmanr(d.ERBB2, d.prot).correlation, de_resumen(r'TCGA con CPTAC: .*?Spearman ([\d.]+)'))
cm = cbio('cptac_mrna.json', ordena=False)
cp = cbio('cptac_prot.json', ordena=False)
dd = pd.DataFrame({'m': cm, 'p': cp}).dropna()
comprueba('CPTAC 2020: n', len(dd), 122, tol=0)
comprueba('CPTAC 2020: Spearman', spearmanr(dd.m, dd.p).correlation, de_resumen(r'CPTAC 2020: n = 122; Spearman ([\d.]+)'))
mm = pd.DataFrame(json.load(open(C / 'mbc_mrna.json')))
mm['gen'] = mm.entrezGeneId.map({2064: 'ERBB2', 2099: 'ESR1', 3169: 'FOXA1', 2625: 'GATA3'})
w = mm.pivot_table(index=['patientId', 'sampleId'], columns='gen', values='value', aggfunc='first').reset_index()
w = w.sort_values('sampleId').groupby('patientId').first().join(cbio_clin('mbc_PATIENT.json')[['HER2_POSITIVE']])
w = w[w.HER2_POSITIVE.astype(str).str.upper() == 'NO']
for g in LUM:
    x = w[['ERBB2', g]].dropna()
    comprueba(f'MBC: Spearman ERBB2–{g} (n={len(x)})', spearmanr(np.log2(x.ERBB2 + 1), np.log2(x[g] + 1)).correlation,
              de_resumen(rf'ERBB2 frente a {g}: rho = ([\d.]+)'))
X_ = pd.ExcelFile(C / 'fuscc_source_data.xlsx')
a8, b8 = X_.parse('Fig S8a', index_col=0), X_.parse('Fig S8b', index_col=0)
a8.index, b8.index = a8.index.str.replace('_RNA_T', ''), b8.index.str.replace('_PRO_T', '')
j = a8.join(b8, how='inner', lsuffix='_r')
comprueba(f'FUSCC HR−: Spearman ARNm–proteína (n={len(j)})', spearmanr(j.iloc[:, 0], j['Protein']).correlation,
          de_resumen(r'Fig S8a/b unidas por código\): rho = ([\d.]+)'))
e5 = X_.parse('Fig 5e-h&S10h-i', index_col=0)
ct = pd.crosstab(e5['HER2_low_status_RE'], e5['Amp_Peak.21_17q12'])
comprueba('FUSCC HR+: HER2-low con ganancia de 17q12', int(ct.loc['HER2_low', 'Ga']), 91, tol=0)
comprueba('FUSCC HR+: HER2-0 con ganancia de 17q12', int(ct.loc['HER2_0', 'Ga']), 3, tol=0)

# ══ 7. Descomposición de la varianza y correlaciones parciales: TCGA ════════════════════════════════════
print('\n== 7. Varianza de ERBB2 en HER2− (TCGA): mínimos cuadrados y LMG propios; parciales por la matriz de precisión')
v1 = pd.read_csv(CAP / 'D1_varianza.tsv', sep='\t')
pc = pd.read_csv(CAP / 'D1_parciales.tsv', sep='\t')


def compara_d1(d, bloques, cohorte):
    res = bloques_r2(d, bloques)
    ref = v1[v1.cohorte == cohorte]
    comprueba(f'{cohorte}: n', len(d), int(ref.n.iloc[0]), tol=0)
    comprueba(f'{cohorte}: R² total', res['total'], ref.R2_total.iloc[0], tol=1e-6)
    for b in bloques:
        rr = ref[ref.bloque == b].iloc[0]
        comprueba(f'{cohorte}: único {b}', res[b + '_unico'], rr.unico, tol=1e-6)
        comprueba(f'{cohorte}: LMG {b}', res[b + '_LMG'], rr.LMG, tol=1e-6)


d1 = neg.dropna(subset=['ERBB2', 'log2CNA', 'beta_prom'] + LUM)
compara_d1(d1, {'copias': ['log2CNA'], 'metilacion': ['beta_prom'], 'luminal': LUM}, 'TCGA')
compara_d1(neg.dropna(subset=['ERBB2', 'log2CNA'] + LUM), {'copias': ['log2CNA'], 'luminal': LUM}, 'TCGA sin metilación')
for g in LUM:
    rp = pc[(pc.cohorte == 'TCGA') & (pc.gen == g)].iloc[0]
    comprueba(f'TCGA: parcial {g}', parcial_precision(d1, 'ERBB2', g, [x for x in LUM if x != g] + ['log2CNA', 'beta_prom']), rp.r_parcial, tol=1e-6)
    comprueba(f'TCGA: simple {g}', np.corrcoef(d1[g], d1.ERBB2)[0, 1], rp.r_simple, tol=1e-6)

# ══ 8. METABRIC ═════════════════════════════════════════════════════════════════════════════════════════
print('\n== 8. METABRIC: grupos, perfil, varianza, parciales, KHB y Cox (lifelines)')
mp, ms = cbio_clin('metabric_PATIENT.json'), cbio_clin('metabric_SAMPLE.json')
mb = mp.join(ms[[c for c in ms.columns if c not in mp.columns]], how='left')
mb['ERBB2'] = cbio('metabric_mrna.json').reindex(mb.index)
mb['cna'] = pd.to_numeric(cbio('metabric_cna.json', ordena=False).reindex(mb.index), errors='coerce')
mb['rrbs'] = pd.to_numeric(cbio('metabric_rrbs.json', ordena=False).reindex(mb.index), errors='coerce')
mb = mb[mb.HER2_STATUS.isin(['Positive', 'Negative']) & mb.ERBB2.notna()].copy()
med = mb.ERBB2.median()
comprueba('METABRIC: n', len(mb), 1980, tol=0)
comprueba('METABRIC: mediana de ERBB2', med, de_resumen(r'mediana ERBB2 ([\d.]+)'))
alto = mb.ERBB2 >= med
mb['grupo'] = np.where(mb.HER2_STATUS == 'Positive', np.where(alto, 'GH+', 'GL+'), np.where(alto, 'GH-', 'GL-'))
for g, n in [('GL-', 990), ('GH-', 743), ('GH+', 247), ('GL+', 0)]:
    comprueba(f'METABRIC: tumores {g}', int((mb.grupo == g).sum()), n, tol=0)
pos = mb[mb.HER2_STATUS == 'Positive'].ERBB2
negm = mb[mb.HER2_STATUS == 'Negative'].ERBB2
comprueba('METABRIC: ARNm mínimo de HER2+', pos.min(), 12.12, tol=0.006)
comprueba('METABRIC: ARNm máximo de HER2−', negm.max(), 12.50, tol=0.006)
mb['ILC'] = (mb.CANCER_TYPE_DETAILED == 'Breast Invasive Lobular Carcinoma').where(mb.CANCER_TYPE_DETAILED.notna())
mb['ER'] = mb.ER_IHC.map({'Positve': True, 'Positive': True, 'Negative': False})
ok_sub = mb.CLAUDIN_SUBTYPE.notna() & (mb.CLAUDIN_SUBTYPE != 'NC')
mb['LumA'] = (mb.CLAUDIN_SUBTYPE == 'LumA').where(ok_sub)
mb['Basal'] = (mb.CLAUDIN_SUBTYPE == 'Basal').where(ok_sub)
mn = mb[mb.grupo.isin(['GL-', 'GH-'])].copy()
t7 = pd.read_csv(CAP / 'C7_metabric_perfil.tsv', sep='\t').set_index('variable')
for v in ['ILC', 'ER', 'LumA', 'Basal']:
    a, b = mn.loc[mn.grupo == 'GL-', v].dropna().astype(bool), mn.loc[mn.grupo == 'GH-', v].dropna().astype(bool)
    comprueba(f'METABRIC {v}: % GL−', 100 * a.mean(), t7.loc[v, 'GL-_%'], tol=1e-6)
    comprueba(f'METABRIC {v}: % GH−', 100 * b.mean(), t7.loc[v, 'GH-_%'], tol=1e-6)
    comprueba(f'METABRIC {v}: p', prop_p(a, b), t7.loc[v, 'p'], tol='log')
for k, nom in [(1, 'ganancia'), (2, 'amplificación')]:
    a = (mn.loc[mn.grupo == 'GL-', 'cna'].dropna() == k)
    b = (mn.loc[mn.grupo == 'GH-', 'cna'].dropna() == k)
    comprueba(f'METABRIC {nom}: % GL−', 100 * a.mean(), t7.loc[nom, 'GL-_%'], tol=1e-6)
    comprueba(f'METABRIC {nom}: % GH−', 100 * b.mean(), t7.loc[nom, 'GH-_%'], tol=1e-6)
x = mn.dropna(subset=['ILC']).copy()
x['dec'] = pd.qcut(x.ERBB2, 10, labels=False)
g_ = x.groupby('dec').agg(m=('ERBB2', 'median'), i=('ILC', 'mean'))
comprueba('METABRIC: deciles, Spearman % ILC', spearmanr(g_.m, g_.i).correlation, de_resumen(r'deciles ARNm frente a % ILC: rho = ([\d.]+)'))
# KHB (estimación puntual), logística propia
cc = mn.dropna(subset=['ILC', 'ER', 'LumA']).copy()
y = (cc.grupo == 'GH-').astype(float).values
Xc = cc[['ILC', 'ER']].astype(float).values
lum = cc.LumA.astype(float).values
A_ = np.column_stack([np.ones(len(y)), Xc])
resid = lum - A_ @ np.linalg.lstsq(A_, lum, rcond=None)[0]
red = logit_newton(np.column_stack([Xc, resid]), y)[1]
com = logit_newton(np.column_stack([Xc, lum]), y)[1]
comprueba('METABRIC: n de los modelos', len(cc), 1691, tol=0)
comprueba('METABRIC: OR de ILC (ILC + ER)', np.exp(logit_newton(Xc, y)[1]), 1.07, tol=0.006)
comprueba('METABRIC: KHB indirecto', red - com, de_resumen(r'KHB (-?[\d.]+) \['), tol=5e-4)
# varianza y parciales
mg = cbio_genes('metabric_mrna_d.json', ENTREZ)
md = mb[mb.HER2_STATUS == 'Negative'].drop(columns=['ERBB2']).join(mg[['ERBB2'] + LUM])
for k in [-1, 1, 2]:
    md[f'cna_{k:+d}'] = (md.cna == k).astype(float).where(md.cna.notna())
cn = ['cna_-1', 'cna_+1', 'cna_+2']
dm = md.dropna(subset=['ERBB2'] + cn + LUM)
compara_d1(dm, {'copias': cn, 'luminal': LUM}, 'METABRIC (copias + luminal)')
compara_d1(md.dropna(subset=['ERBB2', 'rrbs'] + cn + LUM), {'copias': cn, 'metilacion': ['rrbs'], 'luminal': LUM}, 'METABRIC con RRBS')
for g in LUM:
    rp = pc[(pc.cohorte == 'METABRIC') & (pc.gen == g)].iloc[0]
    comprueba(f'METABRIC: parcial {g}', parcial_precision(dm, 'ERBB2', g, [x for x in LUM if x != g] + cn), rp.r_parcial, tol=1e-6)
# Cox con lifelines (empates de Efron; el análisis usa Breslow, de ahí la tolerancia)
num = lambda c: pd.to_numeric(mn[c], errors='coerce')  # noqa: E731
mn['GH'] = (mn.grupo == 'GH-').astype(float)
mn['edad'], mn['tam'], mn['grado'] = num('AGE_AT_DIAGNOSIS'), num('TUMOR_SIZE'), num('GRADE')
mn['gang'] = (num('LYMPH_NODES_EXAMINED_POSITIVE') > 0).astype(float).where(num('LYMPH_NODES_EXAMINED_POSITIVE').notna())
for c_ in ['ER', 'ILC', 'LumA']:
    mn[c_ + 'i'] = mn[c_].astype(float)
for ev in ['OS', 'RFS']:
    mn[ev + '_t'] = num(ev + '_MONTHS')
    mn[ev] = mn[ev + '_STATUS'].astype(str).str.startswith('1').astype(float).where(mn[ev + '_STATUS'].notna())
cx7 = pd.read_csv(CAP / 'C7_metabric_cox.tsv', sep='\t')
clin = ['GH', 'edad', 'tam', 'gang', 'grado']
for ev in ['OS', 'RFS']:
    for nom, xs in [('sin ajustar', ['GH']), ('clínico', clin), ('clínico + ER, ILC, LumA', clin + ['ERi', 'ILCi', 'LumAi'])]:
        d = mn[[ev + '_t', ev] + xs].dropna()
        d = d[d[ev + '_t'] > 0]
        m = CoxPHFitter().fit(d, ev + '_t', ev)
        rr = cx7[(cx7.desenlace == ev) & (cx7.modelo == nom)].iloc[0]
        comprueba(f'METABRIC {ev} {nom}: n', len(d), rr.n, tol=0)
        comprueba(f'METABRIC {ev} {nom}: eventos', int(d[ev].sum()), rr.eventos, tol=0)
        comprueba(f'METABRIC {ev} {nom}: HR', m.hazard_ratios_['GH'], rr.HR_GH, tol=0.01)

# ══ 9. SCAN-B: varianza con los genes luminales y pronóstico por hormonoterapia ════════════════════════
print('\n== 9. SCAN-B: bloque luminal desde los conteos crudos e interacción con la hormonoterapia')
s = pd.read_csv(RES / 'fig_scanb.csv', index_col=0)
cs = pd.read_csv(D / 'scanb' / 'GSE202203_RawCounts_gene_3207.tsv.gz', sep='\t', index_col=0)
cs = cs.groupby(level=0).sum()
LS = np.log2(cs.div(cs.sum(axis=0), axis=1) * 1e6 + 1)
for g in LUM + ['ERBB2']:
    s[g + '_p'] = LS.loc[g].reindex(s.index)
comprueba('SCAN-B: máx. |ERBB2 propio − de los grupos|', float((s.ERBB2_p - s.ERBB2).abs().max()), 0.0, tol=1e-6)
sn = s[~s.her2pos].copy()
for g in LUM:
    sn[g] = sn[g + '_p']
compara_d1(sn.dropna(subset=LUM), {'luminal': LUM}, 'SCAN-B (solo luminal)')
for g in LUM:
    rp = pc[(pc.cohorte == 'SCAN-B') & (pc.gen == g)].iloc[0]
    comprueba(f'SCAN-B: parcial {g}', parcial_precision(sn.dropna(subset=LUM), 'ERBB2', g, [x for x in LUM if x != g]), rp.r_parcial, tol=1e-6)
meta = {}
for f in sorted((D / 'scanb').glob('*series_matrix.txt.gz')):
    tit, car = None, {}
    for linea in gzip.open(f, 'rt'):
        p_ = linea.rstrip('\n').split('\t')
        if p_[0] == '!Sample_title':
            tit = [v.strip('"') for v in p_[1:]]
        elif p_[0] == '!Sample_characteristics_ch1':
            vals = [v.strip('"') for v in p_[1:]]
            car[vals[0].split(':')[0]] = [v.split(': ', 1)[1] if ': ' in v else np.nan for v in vals]
    meta.update({tt: {k: v[i] for k, v in car.items()} for i, tt in enumerate(tit)})
meta = pd.DataFrame(meta).T
sn = sn.join(meta[['endocrine treated']])
sn['endo'] = pd.to_numeric(sn['endocrine treated'].replace('NA', np.nan), errors='coerce')
sn['GH'] = (sn.grupo == 'GH-').astype(float)
sn['GHxendo'] = sn.GH * sn.endo
for tc, ec, etiqueta in [('RFI_t', 'RFI', 'RFI'), ('OS_t', 'OS', 'OS')]:
    d = sn[[tc, ec, 'GH', 'endo', 'GHxendo']].dropna()
    d = d[d[tc] > 0]
    m = CoxPHFitter().fit(d, tc, ec)
    refs = re.findall(r'interacción GH × hormonoterapia: p = ([\d.]+)', RC)
    comprueba(f'SCAN-B {etiqueta}: p de la interacción', float(m.summary.loc['GHxendo', 'p']), float(refs[0 if ec == 'RFI' else 1]), tol=0.02)
    for k, nom in [(1, 'con hormonoterapia'), (0, 'sin hormonoterapia')]:
        dk = sn[sn.endo == k][[tc, ec, 'GH']].dropna()
        dk = dk[dk[tc] > 0]
        hr = CoxPHFitter().fit(dk, tc, ec).hazard_ratios_['GH']
        comprueba(f'SCAN-B {etiqueta} {nom}: HR', hr, de_resumen(rf'{etiqueta} {nom}: HR ([\d.]+)'), tol=0.01)

# ══ 10. Predicción de la proteína alta ══════════════════════════════════════════════════════════════════
print('\n== 10. Predicción de la proteína alta: AUC desde las predicciones guardadas y validación cruzada propia')
td = pd.read_csv(CAP / 'D2_prediccion_proteina.tsv', sep='\t').set_index('modelo')
oof = pd.read_csv(CAP / 'D2_oof.tsv', sep='\t', index_col=0)
p2 = hn[hn.ihc.isin([0, 1, 2])].copy()
p2['y'] = (p2.HER2p >= umbral).astype(int)
comprueba('D2: n', len(p2), 378, tol=0)
comprueba('D2: mismos pacientes y mismo desenlace que el análisis', float((oof.y.reindex(p2.index) == p2.y).mean()), 1.0, tol=0)
for k in ['M0', 'M1', 'M2', 'M3', 'MI', 'MI+0']:
    a_ = auc(oof.y, oof[k])
    comprueba(f'D2 {k}: AUC de la predicción media', a_, td.loc[k, 'auc_oof_media'], tol=1e-9)
    if k not in ('M0', 'MI'):
        rf = 'MI' if k == 'MI+0' else 'M0'
        comprueba(f'D2 {k}: ΔAUC frente a {rf}', a_ - auc(oof.y, oof[rf]), td.loc[k, 'dAUC'], tol=1e-9)
p2['ihc_1'], p2['ihc_2'] = (p2.ihc == 1).astype(float), (p2.ihc == 2).astype(float)
MOD = {'M0': ['ERBB2'], 'M1': AMP, 'M2': AMP + LUM, 'MI': ['ihc_1', 'ihc_2'], 'MI+0': ['ihc_1', 'ihc_2', 'ERBB2']}
y = p2.y.values
rng = np.random.default_rng(7)
aucs = {k: [] for k in MOD}
for rep in range(10):
    pliegue = np.zeros(len(y), int)
    for cl in (0, 1):
        i = np.flatnonzero(y == cl)
        pliegue[rng.permutation(i)] = np.arange(len(i)) % 5
    pred = {k: np.zeros(len(y)) for k in MOD}
    for f in range(5):
        tr, te = pliegue != f, pliegue == f
        for k, cols in MOD.items():
            Xa = p2[cols].values.astype(float)
            mu_, sd_ = Xa[tr].mean(0), Xa[tr].std(0)
            b = logit_newton((Xa[tr] - mu_) / sd_, y[tr])
            pred[k][te] = predice(b, (Xa[te] - mu_) / sd_)
    for k in MOD:
        aucs[k].append(auc(y, pred[k]))
for k in MOD:
    comprueba(f'D2 {k}: AUC media por repetición, pliegues propios', float(np.mean(aucs[k])), td.loc[k, 'auc_rep_media'], tol=0.02)
print('  CPTAC 2020: modelos ajustados en todo TCGA con la logística propia')
cg = cbio_genes('cptac_mrna_d.json', ENTREZ)
cl = pd.concat([pd.DataFrame(json.load(open(C / f))) for f in ('cptac_PATIENT.json', 'cptac_SAMPLE.json')])
cl = cl.pivot_table(index='patientId', columns='clinicalAttributeId', values='value', aggfunc='first')
cx = cg.join(cbio('cptac_prot.json', ordena=False).rename('prot'), how='inner').join(cl[['ERBB2_UPDATED_CLINICAL_STATUS']])
cx = cx[cx.ERBB2_UPDATED_CLINICAL_STATUS.astype(str).str.lower().str.startswith('neg')]
dc = pd.read_csv(CAP / 'D2_cptac.tsv', sep='\t').set_index('modelo')
for k in ['M0', 'M1', 'M2']:
    cols = MOD[k]
    Xa = p2[cols].values.astype(float)
    mu_, sd_ = Xa.mean(0), Xa.std(0)
    b = logit_newton((Xa - mu_) / sd_, y)
    d = cx.dropna(subset=cols + ['prot'])
    Z = ((d[cols] - d[cols].mean()) / d[cols].std(ddof=0)).values      # posición y dispersión propias de CPTAC
    comprueba(f'CPTAC {k}: n', len(d), dc.loc[k, 'n'], tol=0)
    comprueba(f'CPTAC {k}: Spearman con la proteína', spearmanr(predice(b, Z), d.prot).correlation, dc.loc[k, 'rho'], tol=1e-4)
    comprueba(f'CPTAC {k}: ERBB2 solo en los mismos tumores', spearmanr(d.ERBB2, d.prot).correlation, dc.loc[k, 'rho_M0_mismos'], tol=1e-9)

# ══ 11. Dirección de DESeq2 y GSEA ══════════════════════════════════════════════════════════════════════
print('\n== 11. DESeq2 y GSEA: t de Welch por gen y puntuación media por conjunto Hallmark')
hall = {}
for linea in open(C / 'hallmark_2020.gmt'):
    p_ = [v for v in linea.rstrip('\n').split('\t') if v]
    hall[p_[0]] = set(p_[1:])


def welch(M, a, b):
    xa, xb = M.loc[a], M.loc[b]
    return (xa.mean() - xb.mean()) / np.sqrt(xa.var() / len(a) + xb.var() / len(b))


def direccion(nombre, M, a, b, f_deseq, f_gsea, col_gen):
    tw = welch(M, a, b).replace([np.inf, -np.inf], np.nan).dropna()
    dq = pd.read_csv(CAP / f_deseq, sep='\t').rename(columns={col_gen: 'gen'}).set_index('gen').dropna(subset=['stat'])
    ds = dq.stat
    comun = tw.index.intersection(ds.index)
    print(f'    informativo, todos los genes ({len(comun)}): Spearman Welch–Wald {spearmanr(tw[comun], ds[comun]).correlation:.3f}')
    # con pocos conteos, una t sobre log2(CPM+1) y el Wald de DESeq2 divergen; se compara en los genes expresados
    comun = tw.index.intersection(dq.index[dq.baseMean >= 10])
    comprueba(f'{nombre}: Spearman Welch–Wald, genes con baseMean ≥ 10 (n = {len(comun)}; > 0,85)',
              min(1.0, spearmanr(tw[comun], ds[comun]).correlation), 1.0, tol=0.15)
    tz = (tw.drop('ERBB2', errors='ignore') - tw.mean()) / tw.std()
    pun = pd.Series({k: tz[tz.index.isin(v)].mean() * np.sqrt(tz.index.isin(v).sum()) for k, v in hall.items()})
    gs = pd.read_csv(CAP / f_gsea, sep='\t').set_index('Term').NES
    comun = pun.index.intersection(gs.index)
    comprueba(f'{nombre}: Spearman puntuación–NES por conjunto (> 0,85)', min(1.0, spearmanr(pun[comun], gs[comun]).correlation), 1.0, tol=0.15)
    comprueba(f'{nombre}: el conjunto más alto coincide', float(pun.idxmax() == gs.idxmax()), 1.0, tol=0)
    print(f'    más alto: {pun.idxmax()} (GSEA: {gs.idxmax()}); más bajo: {pun.idxmin()} (GSEA: {gs.idxmin()})')


direccion('TCGA GH− frente a GL−', L, t.index[t.grupo == 'GH-'], t.index[t.grupo == 'GL-'],
          'C1_deseq_tcga_GHneg_vs_GLneg.tsv', 'C1_gsea_tcga_GHneg_vs_GLneg.tsv', 'gen')
direccion('TCGA GH− frente a GH+', L, t.index[t.grupo == 'GH-'], t.index[t.grupo == 'GH+'],
          'C1_deseq_tcga_GHneg_vs_GHpos.tsv', 'C1_gsea_tcga_GHneg_vs_GHpos.tsv', 'gen')
direccion('SCAN-B GH− frente a GL−', LS.T, s.index[s.grupo == 'GH-'], s.index[s.grupo == 'GL-'],
          'C1_deseq_scanb_GHneg_vs_GLneg.tsv', 'C1_gsea_scanb_GHneg_vs_GLneg.tsv', 'X')

# ── resumen ─────────────────────────────────────────────────────────────────────────────────────────────
mal = [f for f in FILAS if not f[0]]
print(f'\n{len(FILAS)} comprobaciones: {len(FILAS) - len(mal)} OK, {len(mal)} FALLA')
for _, nom, a, b in mal:
    print(f'  FALLA {nom}: propio {a:.6g} | análisis {b:.6g}')
sys.exit(1 if mal else 0)
