"""Capas de la adenda C (ADENDA_20261216c_capas.md): C2 amplicón 17q12, C4 mutaciones, C5 proteína RPPA,
C6 proteína por espectrometría (CPTAC), C7 METABRIC, C8 metastásico (MBC Project), C9 FUSCC, C10 SCAN-B por
tratamiento, C11 solo IHC 0/1+, C12 variabilidad de la IHC. C1 (DESeq2/GSEA) y C3 (metilación) van en scripts aparte.
Usa los grupos ya definidos (resultados/fig_tcga.csv, fig_scanb.csv) y escribe resultados/capas/ y RESUMEN_CAPAS.md.
"""
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import chi2_contingency, fisher_exact, mannwhitneyu, spearmanr
from sklearn.metrics import roc_auc_score
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.stats.multitest import multipletests

import analisis as A

warnings.simplefilter('ignore')
R = A.R
C = A.D / 'capas'
OUT = A.OUT / 'capas'
OUT.mkdir(exist_ok=True)
rng = np.random.default_rng(A.SEMILLA)
lineas = []


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    lineas.append(s)


def J(f):
    return json.load(open(C / f))


def valores(f, entrez=None):
    """molecular-data de cBioPortal -> Serie por paciente (primera muestra 01 si es TCGA)."""
    d = pd.DataFrame(J(f))
    if entrez is not None:
        d = d[d.entrezGeneId == entrez]
    d = d.sort_values('sampleId')
    return d.groupby('patientId')['value'].first()


def clinico(f):
    d = pd.DataFrame(J(f))
    clave = 'patientId' if 'PATIENT' in f else 'sampleId'
    return d.pivot_table(index=clave, columns='clinicalAttributeId', values='value', aggfunc='first')


def rb(alto, bajo):
    """Rango biserial (alto frente a bajo) y p de Mann-Whitney bilateral."""
    alto, bajo = pd.Series(alto).dropna(), pd.Series(bajo).dropna()
    u = mannwhitneyu(alto, bajo)
    return 2 * u.statistic / (len(alto) * len(bajo)) - 1, u.pvalue


def prop_test(a, b):
    """χ² con Yates, o Fisher si alguna casilla esperada es < 5."""
    a, b = pd.Series(a).dropna().astype(bool), pd.Series(b).dropna().astype(bool)
    tab = np.array([[a.sum(), (~a).sum()], [b.sum(), (~b).sum()]])
    if tab.sum(0).min() == 0:
        return np.nan
    exp = chi2_contingency(tab)[3]
    return fisher_exact(tab)[1] if exp.min() < 5 else chi2_contingency(tab)[1]


def pct(s):
    s = pd.Series(s).dropna().astype(bool)
    return 100 * s.mean() if len(s) else np.nan


t = pd.read_csv(A.OUT / 'fig_tcga.csv', index_col=0)
neg = t[t.grupo.isin(['GL-', 'GH-'])]

# ── C5. Proteína por RPPA (TCGA) ───────────────────────────────────────────────────────────────────────
log('## C5. Proteína HER2 por RPPA (TCGA PanCancer)')
t['HER2p'] = valores('tcga_rppa.json', 2064).reindex(t.index)
t['HER2pY'] = valores('tcga_rppa.json', -26).reindex(t.index)
neg = t[t.grupo.isin(['GL-', 'GH-'])]
r = t.dropna(subset=['HER2p'])
log(f'  con RPPA: {len(r)} de {len(t)} (HER2−: {(~r.her2pos).sum()}, HER2+: {r.her2pos.sum()})')
for nom, d in [('todos', r), ('HER2−', r[~r.her2pos])]:
    s = spearmanr(d.ERBB2, d.HER2p)
    log(f'  Spearman ARNm–HER2 RPPA {nom}: rho = {s.correlation:.3f}, p = {s.pvalue:.1e}, n = {len(d)}')
for prot in ['HER2p', 'HER2pY']:
    a, b = neg.loc[neg.grupo == 'GH-', prot], neg.loc[neg.grupo == 'GL-', prot]
    e, p = rb(a, b)
    log(f'  {prot}: mediana GH− {a.median():.3f} (n={a.notna().sum()}) frente a GL− {b.median():.3f} (n={b.notna().sum()}); rb = {e:+.2f}, p = {p:.1e}')
filas = []
for cat in ['0', '1+', '2+/ISH−']:
    d = neg[(neg.ihc_cat == cat)].dropna(subset=['HER2p'])
    alto = d.ERBB2 >= d.ERBB2.median()
    e, p = rb(d.loc[alto, 'HER2p'], d.loc[~alto, 'HER2p'])
    filas.append({'ihc': cat, 'n': len(d), 'n_alto': int(alto.sum()), 'mediana_alto': d.loc[alto, 'HER2p'].median(),
                  'mediana_bajo': d.loc[~alto, 'HER2p'].median(), 'rb': e, 'p': p})
    log(f'  dentro de IHC {cat}: n = {len(d)}; proteína ARNm alto {d.loc[alto, "HER2p"].median():.3f} frente a bajo {d.loc[~alto, "HER2p"].median():.3f}; rb = {e:+.2f}, p = {p:.1e}')
pd.DataFrame(filas).to_csv(OUT / 'C5_dentro_ihc.tsv', sep='\t', index=False)
umbral = r.loc[r.her2pos, 'HER2p'].quantile(0.25)
hn = r[~r.her2pos].copy()
hn['prot_alta'] = hn.HER2p >= umbral
log(f'  umbral = Q1 de HER2+ = {umbral:.3f}; HER2− con proteína ≥ umbral: {hn.prot_alta.sum()} de {len(hn)} ({pct(hn.prot_alta):.1f} %); '
    f'HER2+ por debajo: {(r[r.her2pos].HER2p < umbral).sum()} de {r.her2pos.sum()}')
log(f'  AUC del ARNm para la proteína alta en HER2−: {roc_auc_score(hn.prot_alta, hn.ERBB2):.3f}')
for q in [0.10, 0.25, 0.50]:
    u = r.loc[r.her2pos, 'HER2p'].quantile(q)
    y = hn.HER2p >= u
    log(f'    sensibilidad Q{int(q * 100)} de HER2+ ({u:.3f}): {pct(y):.1f} % de HER2− por encima; AUC {roc_auc_score(y, hn.ERBB2):.3f}')
d = hn[hn.prot_alta].dropna(subset=['gistic'])
log(f'  número de copias de los HER2− con proteína alta (n={len(d)}): ' + ', '.join(f'{k:+.0f}: {100 * (d.gistic == k).mean():.0f} %' for k in [-1, 0, 1, 2]))
log(f'  en GH−: {pct(hn.loc[hn.grupo == "GH-", "prot_alta"]):.1f} % con proteína alta; en GL−: {pct(hn.loc[hn.grupo == "GL-", "prot_alta"]):.1f} %, p = {prop_test(hn.loc[hn.grupo == "GH-", "prot_alta"], hn.loc[hn.grupo == "GL-", "prot_alta"]):.1e}')
a0 = hn[hn.ihc == 0].HER2p
a1 = hn[hn.ihc == 1].HER2p
e, p = rb(a1, a0)
log(f'  proteína IHC 1+ frente a IHC 0: mediana {a1.median():.3f} frente a {a0.median():.3f}; rb = {e:+.2f}, p = {p:.2f}; AUC = {(e + 1) / 2:.2f}')
e, p = rb(hn.loc[hn.ILC == True, 'HER2p'], hn.loc[hn.ILC == False, 'HER2p'])  # noqa: E712
log(f'  lobulillares HER2−: proteína ILC {hn.loc[hn.ILC == True, "HER2p"].median():.3f} frente a no ILC {hn.loc[hn.ILC == False, "HER2p"].median():.3f}; rb = {e:+.2f}, p = {p:.2f}')  # noqa: E712
m = sm.OLS(hn.HER2p, sm.add_constant(hn[['ERBB2', 'ILC', 'ER']].astype(float)), missing='drop').fit()
log('  OLS proteína ~ ARNm + ILC + ER (HER2−): ' + ', '.join(f'{k} {m.params[k]:+.3f} (p={m.pvalues[k]:.1e})' for k in ['ERBB2', 'ILC', 'ER']) + f'; n = {int(m.nobs)}')
crit = all(f['p'] < 0.05 and f['rb'] > 0 for f in filas if f['ihc'] in ('1+', '2+/ISH−'))
log(f'  CRITERIO C5 («el ARNm añade información a la IHC»): {"SE CUMPLE" if crit else "NO se cumple"}')

# ── C12. Variabilidad de la IHC entre observadores ─────────────────────────────────────────────────────
log('\n## C12. Reclasificación al azar de IHC 0 ↔ 1+ (2.000 remuestreos)')
base = hn[hn.ihc.isin([0, 1, 2])].dropna(subset=['HER2p']).copy()
for tasa in [0.2, 0.3, 0.4]:
    efectos = []
    for _ in range(A.NBOOT):
        ihc = base.ihc.values.copy()
        cambia = rng.random(len(ihc)) < tasa
        ihc = np.where(cambia & (ihc == 0), 1, np.where(cambia & (ihc == 1), 0, ihc))
        alto = np.zeros(len(ihc), bool)
        for k in (0, 1, 2):
            sel = ihc == k
            if sel.sum():
                alto[sel] = base.ERBB2.values[sel] >= np.median(base.ERBB2.values[sel])
        sel = np.isin(ihc, [1, 2])
        efectos.append(rb(base.HER2p.values[sel & alto], base.HER2p.values[sel & ~alto])[0])
    efectos = np.array(efectos)
    log(f'  {int(tasa * 100)} %: rb medio {efectos.mean():+.2f} (IC95 {np.percentile(efectos, 2.5):+.2f} a {np.percentile(efectos, 97.5):+.2f}); P(rb > 0) = {(efectos > 0).mean():.3f}')

# ── C2. Amplicón 17q12 ─────────────────────────────────────────────────────────────────────────────────
log('\n## C2. Amplicón 17q12 (GISTIC, TCGA)')
amp = pd.DataFrame(J('tcga_amplicon_gistic.json'))
nombres = {2064: 'ERBB2', 2886: 'GRB7', 10948: 'STARD3', 84299: 'MIEN1', 93210: 'PGAP3'}
filas = []
for ez, gen in nombres.items():
    v = amp[amp.entrezGeneId == ez].sort_values('sampleId').groupby('patientId').value.first().reindex(t.index)
    for g in ['GL-', 'GH-', 'GH+']:
        x = v[t.grupo == g].dropna()
        filas.append({'gen': gen, 'grupo': g, 'n': len(x), 'amp_%': 100 * (x == 2).mean(), 'ganancia_%': 100 * (x == 1).mean()})
ta = pd.DataFrame(filas)
ta.to_csv(OUT / 'C2_amplicon.tsv', sep='\t', index=False)
log(ta.pivot(index='gen', columns='grupo', values='amp_%').round(1).to_string())
log('  ganancia +1 (%):\n' + ta.pivot(index='gen', columns='grupo', values='ganancia_%').round(1).to_string())

# ── C4. Mutaciones ─────────────────────────────────────────────────────────────────────────────────────
log('\n## C4. Mutaciones (MC3, TCGA)')
mu = pd.DataFrame(J('tcga_mutaciones.json'))
sec = set(s[:12] for s in J('tcga_secuenciadas.json'))
NOSIN = {'Missense_Mutation', 'Nonsense_Mutation', 'Frame_Shift_Del', 'Frame_Shift_Ins', 'In_Frame_Del', 'In_Frame_Ins',
         'Splice_Site', 'Nonstop_Mutation', 'Translation_Start_Site'}
mu = mu[mu.mutationType.isin(NOSIN)]
HOT = {'L755S', 'V777L', 'D769H', 'D769Y', 'L869R', 'R678Q', 'I767M', 'V842I'}
ns = neg[neg.index.isin(sec)]
log(f'  HER2− secuenciados: {len(ns)} (GL− {(ns.grupo == "GL-").sum()}, GH− {(ns.grupo == "GH-").sum()})')
genes = {2064: 'ERBB2', 7157: 'TP53', 5290: 'PIK3CA', 999: 'CDH1', 2625: 'GATA3', 4214: 'MAP3K1'}
filas = []
for ez, gen in genes.items():
    pac = set(mu[mu.entrezGeneId == ez].patientId)
    x = ns.index.isin(pac)
    a, b = x[ns.grupo.values == 'GL-'], x[ns.grupo.values == 'GH-']
    filas.append({'gen': gen, 'GL-_%': 100 * a.mean(), 'GH-_%': 100 * b.mean(), 'p': fisher_exact([[a.sum(), (~a).sum()], [b.sum(), (~b).sum()]])[1]})
pac_hot = set(mu[(mu.entrezGeneId == 2064) & mu.proteinChange.isin(HOT)].patientId)
x = ns.index.isin(pac_hot)
a, b = x[ns.grupo.values == 'GL-'], x[ns.grupo.values == 'GH-']
filas.append({'gen': 'ERBB2 hotspot', 'GL-_%': 100 * a.mean(), 'GH-_%': 100 * b.mean(), 'p': fisher_exact([[a.sum(), (~a).sum()], [b.sum(), (~b).sum()]])[1]})
tm = pd.DataFrame(filas)
tm['q_BH'] = multipletests(tm.p, method='fdr_bh')[1]
tm.to_csv(OUT / 'C4_mutaciones.tsv', sep='\t', index=False)
log(tm.to_string(index=False, float_format=lambda v: f'{v:.3g}'))
log('  hotspots de ERBB2 en GH−: ' + ', '.join(sorted(mu[(mu.entrezGeneId == 2064) & mu.proteinChange.isin(HOT) & mu.patientId.isin(ns[ns.grupo == 'GH-'].index)].proteinChange)))

# ── C11. Solo IHC 0 y 1+ ───────────────────────────────────────────────────────────────────────────────
log('\n## C11. Sensibilidad: HER2− con IHC 0 o 1+ (sin 2+/ISH−)')
d = neg[neg.ihc.isin([0, 1])].copy()
d['LumA_of'] = (d.pam50_oficial == 'LumA').where(d.pam50_oficial.notna())
d['LumA_48'] = d.pam50_48 == 'LumA'
log(f'  GL− {(d.grupo == "GL-").sum()}, GH− {(d.grupo == "GH-").sum()}')
for v in ['ILC', 'ER', 'LumA_of', 'LumA_48', 'TNBC']:
    a, b = d.loc[d.grupo == 'GL-', v], d.loc[d.grupo == 'GH-', v]
    log(f'  {v}: GL− {pct(a):.1f} % frente a GH− {pct(b):.1f} %, p = {prop_test(a, b):.1e}')

# ── C6. Proteína por espectrometría (CPTAC) ────────────────────────────────────────────────────────────
log('\n## C6. Proteína HER2 por espectrometría de masas')
pt = valores('tcga_cptac_prot.json', 2064).reindex(t.index)
d = t.assign(prot=pt).dropna(subset=['prot'])
s = spearmanr(d.ERBB2, d.prot)
alto = d.ERBB2 >= d.ERBB2.median()
e, p = rb(d.loc[alto, 'prot'], d.loc[~alto, 'prot'])
log(f'  TCGA con CPTAC: n = {len(d)} (HER2− {(~d.her2pos).sum()}); Spearman {s.correlation:.3f} (p = {s.pvalue:.1e}); ARNm alto frente a bajo rb = {e:+.2f}, p = {p:.1e}')
dn = d[~d.her2pos]
if len(dn) > 10:
    s = spearmanr(dn.ERBB2, dn.prot)
    log(f'    solo HER2−: Spearman {s.correlation:.3f} (p = {s.pvalue:.1e}, n = {len(dn)})')
cm = pd.DataFrame(J('cptac_mrna.json')).groupby('patientId').value.first()
cp = pd.DataFrame(J('cptac_prot.json')).groupby('patientId').value.first()
cs = pd.concat([clinico('cptac_PATIENT.json'), clinico('cptac_SAMPLE.json').rename(index=lambda i: i)], axis=1)
cs = clinico('cptac_PATIENT.json')
if 'ERBB2_UPDATED_CLINICAL_STATUS' not in cs:
    _s = pd.DataFrame(J('cptac_SAMPLE.json'))
    cs = _s.pivot_table(index='patientId', columns='clinicalAttributeId', values='value', aggfunc='first')
dd = pd.DataFrame({'mrna': cm, 'prot': cp}).dropna().join(cs[['ERBB2_UPDATED_CLINICAL_STATUS']])
s = spearmanr(dd.mrna, dd.prot)
alto = dd.mrna >= dd.mrna.median()
e, p = rb(dd.loc[alto, 'prot'], dd.loc[~alto, 'prot'])
log(f'  CPTAC 2020: n = {len(dd)}; Spearman {s.correlation:.3f} (p = {s.pvalue:.1e}); ARNm alto frente a bajo rb = {e:+.2f}, p = {p:.1e}')
if 'ERBB2_UPDATED_CLINICAL_STATUS' in dd:
    log('    estado ERBB2 clínico: ' + str(dd.ERBB2_UPDATED_CLINICAL_STATUS.value_counts(dropna=False).to_dict()))
    dn = dd[dd.ERBB2_UPDATED_CLINICAL_STATUS.astype(str).str.lower().str.startswith('neg')]
    if len(dn) > 10:
        s = spearmanr(dn.mrna, dn.prot)
        log(f'    solo HER2−: Spearman {s.correlation:.3f} (p = {s.pvalue:.1e}, n = {len(dn)})')

# ── C7. METABRIC ───────────────────────────────────────────────────────────────────────────────────────
log('\n## C7. METABRIC (microarray)')
mp, ms = clinico('metabric_PATIENT.json'), clinico('metabric_SAMPLE.json')
ms.index = ms.index.str.replace(r'-\d\d$', '', regex=True) if ms.index.str.contains(r'-\d\d$').any() else ms.index
mb = mp.join(ms[[c for c in ms.columns if c not in mp.columns]], how='left')
mb['ERBB2'] = valores('metabric_mrna.json').reindex(mb.index)
mb['cna'] = pd.to_numeric(valores('metabric_cna.json').reindex(mb.index), errors='coerce')
mb['rrbs'] = pd.to_numeric(valores('metabric_rrbs.json').reindex(mb.index), errors='coerce')
mb = mb[mb.HER2_STATUS.isin(['Positive', 'Negative']) & mb.ERBB2.notna()].copy()
mb['her2pos'] = mb.HER2_STATUS == 'Positive'
mb['grupo'] = A.grupos(mb, mb.ERBB2.median())
mb['ILC'] = (mb.CANCER_TYPE_DETAILED == 'Breast Invasive Lobular Carcinoma').where(mb.CANCER_TYPE_DETAILED.notna())
mb['ER'] = mb.ER_IHC.map({'Positve': True, 'Positive': True, 'Negative': False})
mb['LumA'] = (mb.CLAUDIN_SUBTYPE == 'LumA').where(mb.CLAUDIN_SUBTYPE.notna() & (mb.CLAUDIN_SUBTYPE != 'NC'))
mb['Basal'] = (mb.CLAUDIN_SUBTYPE == 'Basal').where(mb.LumA.notna())
log(f'  n con HER2 y ARNm: {len(mb)}; mediana ERBB2 {mb.ERBB2.median():.3f}; grupos ' + str(mb.grupo.value_counts().to_dict()))
log('  ER_IHC: ' + str(mp.ER_IHC.value_counts(dropna=False).to_dict()) + '; CLAUDIN: ' + str(mp.CLAUDIN_SUBTYPE.value_counts(dropna=False).to_dict()))
mn = mb[mb.grupo.isin(['GL-', 'GH-'])].copy()
filas = []
for v in ['ILC', 'ER', 'LumA', 'Basal']:
    a, b = mn.loc[mn.grupo == 'GL-', v], mn.loc[mn.grupo == 'GH-', v]
    filas.append({'variable': v, 'GL-_n': a.notna().sum(), 'GL-_%': pct(a), 'GH-_n': b.notna().sum(), 'GH-_%': pct(b), 'p': prop_test(a, b)})
for k, nom in [(1, 'ganancia'), (2, 'amplificación')]:
    a, b = (mn.loc[mn.grupo == 'GL-', 'cna'] == k).where(mn.cna.notna()), (mn.loc[mn.grupo == 'GH-', 'cna'] == k).where(mn.cna.notna())
    filas.append({'variable': nom, 'GL-_n': a.notna().sum(), 'GL-_%': pct(a), 'GH-_n': b.notna().sum(), 'GH-_%': pct(b), 'p': prop_test(a, b)})
tb = pd.DataFrame(filas)
tb.to_csv(OUT / 'C7_metabric_perfil.tsv', sep='\t', index=False)
log(tb.to_string(index=False, float_format=lambda v: f'{v:.3g}'))
log('  amplificación en GH+: ' + f'{pct((mb.loc[mb.grupo == "GH+", "cna"] == 2).where(mb.cna.notna())):.1f} %')
x = mn.dropna(subset=['ILC']).copy()
x['dec'] = pd.qcut(x.ERBB2, 10, labels=False)
g = x.groupby('dec').agg(m=('ERBB2', 'median'), i=('ILC', 'mean'))
s = spearmanr(g.m, g.i)
log(f'  deciles ARNm frente a % ILC: rho = {s.correlation:.3f}, p = {s.pvalue:.1e}; % ILC por decil: ' + ', '.join(f'{100 * v:.0f}' for v in g.i))
mn['y'] = (mn.grupo == 'GH-').astype(int)
cc = mn.dropna(subset=['ILC', 'ER', 'LumA']).copy()
for c in ['ILC', 'ER', 'LumA']:
    cc[c] = cc[c].astype(int)
m1, m2 = A.logit(cc, 'y', ['ILC', 'ER']), A.logit(cc, 'y', ['ILC', 'ER', 'LumA'])
log(f'  modelos (n = {len(cc)}): ILC OR {np.exp(m1.params.ILC):.2f} [{np.exp(m1.conf_int().loc["ILC"]).round(2).tolist()}] p = {m1.pvalues.ILC:.3f} → '
    f'con LumA {np.exp(m2.params.ILC):.2f} [{np.exp(m2.conf_int().loc["ILC"]).round(2).tolist()}] p = {m2.pvalues.ILC:.3f}; LumA OR {np.exp(m2.params.LumA):.2f}')
md = A.khb(cc, 'y', 'ILC', ['ER'], 'LumA', np.random.default_rng(A.SEMILLA))
log(f'  KHB {md["indirecto_khb"]:.3f} [{md["ic_khb"][0]:.3f}, {md["ic_khb"][1]:.3f}]; proporción {md["proporcion_mediada"]:.2f} [{md["ic_prop"][0]:.2f}, {md["ic_prop"][1]:.2f}] ({md["n_boot"]} remuestreos)')
crit = all(r_.p < 0.05 and r_['GH-_%'] > r_['GL-_%'] for _, r_ in tb[tb.variable.isin(['LumA', 'ER'])].iterrows())
log(f'  CRITERIO C7 («perfil replicado»: más LumA y ER en GH−): {"SE CUMPLE" if crit else "NO se cumple"}')
# pronóstico
num = lambda c: pd.to_numeric(mn[c], errors='coerce')  # noqa: E731
mn['edad'], mn['tam'] = num('AGE_AT_DIAGNOSIS'), pd.to_numeric(mn.get('TUMOR_SIZE'), errors='coerce')
mn['gang'] = (num('LYMPH_NODES_EXAMINED_POSITIVE') > 0).astype(float).where(num('LYMPH_NODES_EXAMINED_POSITIVE').notna())
mn['grado'] = num('GRADE')
mn['GH'] = mn.y.astype(float)
for c in ['ER', 'ILC', 'LumA']:
    mn[c + 'i'] = mn[c].astype(float)
mn['OS_t'], mn['OS'] = num('OS_MONTHS'), mn.OS_STATUS.astype(str).str.startswith('1').astype(float).where(mn.OS_STATUS.notna())
mn['RFS_t'], mn['RFS'] = num('RFS_MONTHS'), mn.RFS_STATUS.astype(str).str.startswith('1').astype(float).where(mn.RFS_STATUS.notna())


def cox(d, tc, ec, xs):
    d = d.dropna(subset=[tc, ec] + xs)
    d = d[d[tc] > 0]
    m = PHReg(d[tc].astype(float), d[xs].astype(float), status=d[ec].astype(int)).fit()
    ci = np.exp(m.conf_int())[0]
    return f'HR {np.exp(m.params[0]):.2f} [{ci[0]:.2f}, {ci[1]:.2f}] p = {m.pvalues[0]:.3f} (n = {len(d)}, eventos {int(d[ec].sum())})'


clin = ['GH', 'edad', 'tam', 'gang', 'grado']
for tc, ec in [('OS_t', 'OS'), ('RFS_t', 'RFS')]:
    log(f'  {ec} sin ajustar: ' + cox(mn, tc, ec, ['GH']))
    log(f'  {ec} clínico: ' + cox(mn, tc, ec, clin))
    log(f'  {ec} clínico + ER, ILC, LumA: ' + cox(mn, tc, ec, clin + ['ERi', 'ILCi', 'LumAi']))
    e5 = mn.copy()
    e5[ec] = np.where(e5[tc] > 60, 0, e5[ec])
    e5[tc] = e5[tc].clip(upper=60)
    l5 = mn[mn[tc] > 60].copy()
    l5[tc] = l5[tc] - 60
    log(f'    primeros 5 años: ' + cox(e5, tc, ec, ['GH']) + ' | después de 5 años: ' + cox(l5, tc, ec, ['GH']))


# tabla de HR de METABRIC para las figuras (mismos modelos que arriba; no cambia ningún resultado)
def cox_fila(d, tc, ec, xs, modelo):
    d = d.dropna(subset=[tc, ec] + xs)
    d = d[d[tc] > 0]
    m = PHReg(d[tc].astype(float), d[xs].astype(float), status=d[ec].astype(int)).fit()
    ci = np.exp(m.conf_int())[0]
    return {'modelo': modelo, 'desenlace': ec, 'n': len(d), 'eventos': int(d[ec].sum()), 'HR_GH': np.exp(m.params[0]),
            'ic_inf': ci[0], 'ic_sup': ci[1], 'p': m.pvalues[0]}


pd.DataFrame([cox_fila(mn, tc, ec, xs, nom) for tc, ec in [('OS_t', 'OS'), ('RFS_t', 'RFS')]
              for nom, xs in [('sin ajustar', ['GH']), ('clínico', clin), ('clínico + ER, ILC, LumA', clin + ['ERi', 'ILCi', 'LumAi'])]]
             ).to_csv(OUT / 'C7_metabric_cox.tsv', sep='\t', index=False)
# metilación RRBS del promotor (C3, parte METABRIC)
d = mb.dropna(subset=['rrbs'])
log(f'\n## C3 (METABRIC). Metilación RRBS del promotor de ERBB2: n = {len(d)}; mediana β por grupo: ' + ', '.join(f'{g} {d.loc[d.grupo == g, "rrbs"].median():.3f}' for g in ['GL-', 'GH-', 'GH+']))
dn = d[~d.her2pos]
s = spearmanr(dn.ERBB2, dn.rrbs)
log(f'  Spearman β–ARNm en HER2−: rho = {s.correlation:.3f}, p = {s.pvalue:.1e}, n = {len(dn)}')

# ── C8. Metastásico (MBC Project 2022) ─────────────────────────────────────────────────────────────────
log('\n## C8. Enfermedad metastásica (MBC Project 2022)')
mm = pd.DataFrame(J('mbc_mrna.json'))
sym = {2064: 'ERBB2', 2099: 'ESR1', 3169: 'FOXA1', 2625: 'GATA3'}
mm['gen'] = mm.entrezGeneId.map(sym)
w = mm.pivot_table(index=['patientId', 'sampleId'], columns='gen', values='value', aggfunc='first').reset_index()
w = w.sort_values('sampleId').groupby('patientId').first()
pp = clinico('mbc_PATIENT.json')
col = 'HER2_POSITIVE' if 'HER2_POSITIVE' in pp else None
if col:
    w = w.join(pp[[col]])
    log('  HER2_POSITIVE: ' + str(w[col].value_counts(dropna=False).to_dict()))
    wn = w[w[col].astype(str).str.lower().isin(['no', 'false', 'negative', '0'])]
else:
    wn = w
for g in ['ESR1', 'FOXA1', 'GATA3']:
    x = wn[['ERBB2', g]].dropna()
    s = spearmanr(np.log2(x.ERBB2 + 1), np.log2(x[g] + 1))
    log(f'  HER2− metastásico: ERBB2 frente a {g}: rho = {s.correlation:.3f}, p = {s.pvalue:.3f}, n = {len(x)}')

# ── C10. SCAN-B por tratamiento ────────────────────────────────────────────────────────────────────────
log('\n## C10. SCAN-B: pronóstico por tratamiento endocrino')
sb = A.carga_scanb()
sb['grupo'] = A.grupos(sb, sb.ERBB2.median())
sn = sb[sb.grupo.isin(['GL-', 'GH-'])].copy()
nn = lambda c: pd.to_numeric(sn[c].replace('NA', np.nan), errors='coerce')  # noqa: E731
sn['GH'] = (sn.grupo == 'GH-').astype(float)
sn['endo'] = nn('endocrine treated')
sn['RFI_t'], sn['RFI'] = nn('relapse free interval days'), nn('relapse free interval event')
sn['OS_t'], sn['OS'] = nn('overall survival days'), nn('overall survival event')
sn['GHxendo'] = sn.GH * sn.endo
log('  tratamiento endocrino: ' + str(sn.endo.value_counts(dropna=False).to_dict()))
for tc, ec in [('RFI_t', 'RFI'), ('OS_t', 'OS')]:
    for k, nom in [(1, 'con hormonoterapia'), (0, 'sin hormonoterapia')]:
        log(f'  {ec} {nom}: ' + cox(sn[sn.endo == k], tc, ec, ['GH']))
    d = sn.dropna(subset=[tc, ec, 'endo'])
    d = d[d[tc] > 0]
    m = PHReg(d[tc], d[['GH', 'endo', 'GHxendo']], status=d[ec].astype(int)).fit()
    log(f'    interacción GH × hormonoterapia: p = {m.pvalues[2]:.3f}')

# ── C9. FUSCC ──────────────────────────────────────────────────────────────────────────────────────────
log('\n## C9. FUSCC (Dai et al. 2023, datos fuente)')
X = pd.ExcelFile(C / 'fuscc_source_data.xlsx')
t1 = X.parse('Table 1-2&S1-2', index_col=0)
log('  tabla clínica: n = ' + str(len(t1)) + '; columnas: ' + ', '.join(map(str, t1.columns[:32])))
for nom, hoja, col in [('número de copias', 'Fig 1b', 'ERBB2 copy number'), ('ARNm', 'Fig 1c', 'ERBB2 mRNA'), ('proteína', 'Fig 1d', 'ERBB2 Protein')]:
    d = X.parse(hoja)
    log(f'  {nom}: estados ' + str(d['HER2 status'].value_counts().to_dict()))
    pos = d['HER2 status'].astype(str).str.contains('pos', case=False)
    if pos.any():
        log(f'    AUC de {nom} para HER2+ frente al resto: {roc_auc_score(pos, d[col]):.3f} (n = {len(d)})')
    s = spearmanr(d['HER2 status'].map({'HER2_0': 0, 'HER2_1': 1, 'HER2_2': 2, 'HER2_low': 1, 'HER2_positive': 3}), d[col], nan_policy='omit')
    log(f'    Spearman con el estado ordenado: {s.correlation:.3f}')
c = X.parse('Fig 1b')
a1 = X.parse('Fig 1c')
log('  (las hojas 1b-1d no traen código de paciente: no se pueden unir entre sí)')
s8a, s8b = X.parse('Fig S8a', index_col=0), X.parse('Fig S8b', index_col=0)
s8a.index = s8a.index.str.replace('_RNA_T', '')
s8b.index = s8b.index.str.replace('_PRO_T', '')
j = s8a.join(s8b, how='inner', lsuffix='_r')
if len(j):
    s = spearmanr(j.iloc[:, 0], j['Protein'])
    log(f'  HR−, ARNm frente a proteína de ERBB2 (Fig S8a/b unidas por código): rho = {s.correlation:.3f}, p = {s.pvalue:.1e}, n = {len(j)}')
e5 = X.parse('Fig 5e-h&S10h-i', index_col=0)
log('  HR+, 17q12 por estado HER2: ' + str(pd.crosstab(e5['HER2_low_status_RE'], e5['Amp_Peak.21_17q12']).to_dict()))
if 'PAM50' in t1.columns or any('PAM50' in str(c_) for c_ in t1.columns):
    pc = [c_ for c_ in t1.columns if 'PAM50' in str(c_)][0]
    hr = [c_ for c_ in t1.columns if 'HR' in str(c_)]
    log(f'  PAM50 por estado HER2 (columna {pc}):\n' + pd.crosstab(t1[pc], t1['HER2_low_status_RE']).to_string())

# ── C3 (TCGA). Metilación 450K de ERBB2 ────────────────────────────────────────────────────────────────
log('\n## C3 (TCGA). Metilación 450K de ERBB2 (Xena)')
TSS = 39687914   # inicio de ERBB2 en Ensembl (hg38); promotor = TSS -1.500 a +500 pb (definición fijada aquí)
son = pd.read_csv(C / 'tcga_metilacion_sondas.csv', index_col=0)
met = pd.read_csv(C / 'tcga_metilacion_erbb2.csv', index_col=0)
met = met[met.index.str[13:15] == '01'].sort_index()
met.index = met.index.str[:12]
met = met[~met.index.duplicated()]
prom = son[(son.chromstart >= TSS - 1500) & (son.chromstart <= TSS + 500)].index
log(f'  sondas: {len(son)}; en el promotor: {len(prom)}; pacientes con 450K y grupo: {met.index.isin(t.index).sum()}')
tm_ = t.join(met[prom].mean(axis=1).rename('beta_prom'), how='inner')
log('  β medio del promotor por grupo: ' + ', '.join(f'{g} {tm_.loc[tm_.grupo == g, "beta_prom"].median():.3f} (n={(tm_.grupo == g).sum()})' for g in ['GL-', 'GH-', 'GH+']))
dn = tm_[~tm_.her2pos]
s = spearmanr(dn.ERBB2, dn.beta_prom)
log(f'  Spearman β del promotor–ARNm en HER2−: rho = {s.correlation:.3f}, p = {s.pvalue:.1e}, n = {len(dn)}')
filas = []
mm_ = t.join(met, how='inner')
for sd in son.index:
    a, b = mm_.loc[mm_.grupo == 'GH-', sd].dropna(), mm_.loc[mm_.grupo == 'GL-', sd].dropna()
    if len(a) > 5 and len(b) > 5:
        e, p = rb(a, b)
        filas.append({'sonda': sd, 'pos': son.loc[sd, 'chromstart'], 'promotor': sd in prom, 'beta_GH-': a.median(), 'beta_GL-': b.median(), 'rb': e, 'p': p})
fp = pd.DataFrame(filas)
fp['q_BH'] = multipletests(fp.p, method='fdr_bh')[1]
fp.to_csv(OUT / 'C3_sondas_tcga.tsv', sep='\t', index=False)
sig = fp[fp.q_BH < 0.05]
log(f'  sondas con q < 0,05 (GH− frente a GL−): {len(sig)} de {len(fp)}; menos metiladas en GH−: {(sig.rb < 0).sum()}; en el promotor: {sig.promotor.sum()}')

# tablas por paciente para las figuras (no cambian ningún resultado)
t[['grupo', 'her2pos', 'ihc', 'ihc_cat', 'ERBB2', 'ILC', 'ER', 'gistic', 'HER2p', 'HER2pY']].to_csv(OUT / 'fig_tcga_rppa.csv')
mb[['grupo', 'her2pos', 'ERBB2', 'ILC', 'ER', 'LumA', 'Basal', 'CLAUDIN_SUBTYPE', 'cna', 'rrbs', 'OS_MONTHS', 'RFS_MONTHS']].to_csv(OUT / 'fig_metabric.csv')
sb[['grupo', 'relapse free interval event', 'overall survival event']].to_csv(OUT / 'fig_scanb_superv_todos.csv')

(R / 'resultados' / 'RESUMEN_CAPAS.md').write_text('# Capas de la adenda C: salida de analisis_capas.py\n\n```\n' + '\n'.join(lineas) + '\n```\n')
print('->', R / 'resultados' / 'RESUMEN_CAPAS.md')
