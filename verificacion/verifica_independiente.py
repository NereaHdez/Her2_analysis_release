"""Recalcula las cifras clave por otra vía (scikit-learn, lifelines, fórmulas a mano), sin importar analisis.py.
Ejecutar con el entorno clam_latest (tiene lifelines). Compara con lo que dice el manuscrito."""
import json
import re
import sys
from pathlib import Path

# lifelines usa autograd, que importa el paquete «future»; si no está instalado, se usa el sustituto mínimo de _compat/
sys.path.append(str(Path(__file__).parent / '_compat'))

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from scipy.stats import chi2_contingency, mannwhitneyu, spearmanr
from sklearn.linear_model import LinearRegression, LogisticRegression

RES = Path(__file__).parent.parent / 'reanalisis' / 'resultados'
D = Path(__file__).parent.parent / 'reanalisis' / 'datos'
t = pd.read_csv(RES / 'fig_tcga.csv', index_col=0)
s = pd.read_csv(RES / 'fig_scanb.csv', index_col=0)


def OR(df, y, xs):
    m = LogisticRegression(penalty=None, max_iter=10000).fit(df[xs].astype(float), df[y].astype(float))
    return dict(zip(xs, np.round(np.exp(m.coef_[0]), 2)))


def pct(x):
    return round(100 * x.mean(), 1)


print('== Tamaños')
for nom, d in [('TCGA', t), ('SCAN-B', s)]:
    print(nom, len(d), d.grupo.value_counts().to_dict(), 'mediana', round(d.ERBB2.median(), 3))

print('\n== Perfil GL− frente a GH− (χ² con Yates hecho a mano en 2×2)')
for nom, d in [('TCGA', t), ('SCAN-B', s)]:
    n = d[d.grupo.isin(['GL-', 'GH-'])].copy()
    n['LumA48'] = (n.pam50_48 == 'LumA').astype(float)
    n['LumAof'] = (n.pam50_oficial == 'LumA').where(n.pam50_oficial.notna()).astype(float)
    for v in ['ILC', 'ER', 'PR', 'TNBC', 'LumAof', 'LumA48']:
        x = n[[v, 'grupo']].dropna()
        a = x[x.grupo == 'GL-'][v].astype(bool); b = x[x.grupo == 'GH-'][v].astype(bool)
        tab = np.array([[a.sum(), (~a).sum()], [b.sum(), (~b).sum()]], float)
        N = tab.sum(); r = tab.sum(1); c = tab.sum(0)
        chi = N * (abs(tab[0, 0] * tab[1, 1] - tab[0, 1] * tab[1, 0]) - N / 2) ** 2 / (r[0] * r[1] * c[0] * c[1])
        from scipy.stats import chi2
        print(f'  {nom:6} {v:7} GL− {pct(a):5} GH− {pct(b):5}  p={chi2.sf(chi, 1):.2g}')

print('\n== Modelos logísticos (scikit-learn, sin penalización)')
tn = t[t.grupo.isin(['GL-', 'GH-'])].copy(); tn['y'] = (tn.grupo == 'GH-').astype(int)
tn['LumA48'] = (tn.pam50_48 == 'LumA').astype(int)
b48 = tn.dropna(subset=['ILC', 'ER', 'ihc'])
print('  TCGA M1', len(b48), OR(b48, 'y', ['ILC', 'ER', 'ihc']), '| M2-48', OR(b48, 'y', ['ILC', 'ER', 'ihc', 'LumA48']))
bof = b48.dropna(subset=['pam50_oficial']).copy(); bof['LumAof'] = (bof.pam50_oficial == 'LumA').astype(int)
print('  TCGA M1 (oficial)', len(bof), OR(bof, 'y', ['ILC', 'ER', 'ihc']), '| M2-of', OR(bof, 'y', ['ILC', 'ER', 'ihc', 'LumAof']))
print('  TCGA camino a (LumA48 ~ ILC+ER+ihc)', OR(b48, 'LumA48', ['ILC', 'ER', 'ihc']))
sn = s[s.grupo.isin(['GL-', 'GH-'])].copy(); sn['y'] = (sn.grupo == 'GH-').astype(int)
sn['LumA48'] = (sn.pam50_48 == 'LumA').astype(int)
sb = sn.dropna(subset=['ILC', 'ER', 'pam50_oficial']).copy(); sb['LumAof'] = (sb.pam50_oficial == 'LumA').astype(int)
print('  SCAN-B M1', len(sb), OR(sb, 'y', ['ILC', 'ER']), '| M2-48', OR(sb, 'y', ['ILC', 'ER', 'LumA48']), '| M2-of', OR(sb, 'y', ['ILC', 'ER', 'LumAof']))

print('\n== Número de copias (TCGA)')
c = tn.dropna(subset=['gistic'])
for g in ['GL-', 'GH-']:
    x = c[c.grupo == g].gistic
    print(f'  {g} n={len(x)} pérdida {pct(x == -1)} ganancia {pct(x == 1)} amplificación {pct(x == 2)} ({int((x == 2).sum())})')
cc = tn.dropna(subset=['log2CNA', 'ER', 'ILC'])
print('  F2', len(cc), OR(cc, 'y', ['log2CNA', 'ER', 'LumA48', 'ILC']))
r2 = {}
for k, xs in [('cn', ['log2CNA']), ('lum', ['ER', 'LumA48']), ('todo', ['log2CNA', 'ER', 'LumA48'])]:
    m = LinearRegression().fit(cc[xs].astype(float), cc.ERBB2)
    r2[k] = m.score(cc[xs].astype(float), cc.ERBB2)
print('  R²', {k: round(v, 3) for k, v in r2.items()}, 'solape', round(r2['cn'] + r2['lum'] - r2['todo'], 3), '| n', len(cc))

print('\n== AUC IHC 0 frente a 1+/2+ (U de Mann-Whitney / n1·n2)')
h = tn.dropna(subset=['ihc'])
u = mannwhitneyu(h[h.ihc > 0].ERBB2, h[h.ihc == 0].ERBB2).statistic
print('  AUC', round(u / ((h.ihc > 0).sum() * (h.ihc == 0).sum()), 3), 'n', len(h), 'IHC0', int((h.ihc == 0).sum()))

print('\n== Deciles (Spearman de la mediana de cada decil con su % de ILC)')
for nom, d in [('TCGA', tn), ('SCAN-B', sn)]:
    x = d.dropna(subset=['ILC']).copy(); x['dec'] = pd.qcut(x.ERBB2, 10, labels=False)
    g = x.groupby('dec').agg(m=('ERBB2', 'median'), i=('ILC', 'mean'))
    r = spearmanr(g.m, g.i); print(f'  {nom} rho={r.correlation:.3f} p={r.pvalue:.1e} n={len(x)}')

print('\n== CDH1 (TCGA HER2-negativos)')
r = spearmanr(tn.CDH1, tn.ERBB2); print('  todos', round(r.correlation, 3), round(r.pvalue, 3), len(tn))
il = tn[tn.ILC == True]  # noqa: E712
r = spearmanr(il.CDH1, il.ERBB2); print('  ILC', round(r.correlation, 3), round(r.pvalue, 3), len(il))

print('\n== Cox (lifelines) en SCAN-B HER2-negativos')
meta = {}
import gzip
for f in sorted((D / 'scanb').glob('*series_matrix.txt.gz')):
    tit, car = None, {}
    for linea in gzip.open(f, 'rt'):
        p = linea.rstrip('\n').split('\t')
        if p[0] == '!Sample_title':
            tit = [x.strip('"') for x in p[1:]]
        elif p[0] == '!Sample_characteristics_ch1':
            vals = [x.strip('"') for x in p[1:]]
            car[vals[0].split(':')[0]] = [v.split(': ', 1)[1] if ': ' in v else np.nan for v in vals]
    meta.update({tt: {k: v[i] for k, v in car.items()} for i, tt in enumerate(tit)})
meta = pd.DataFrame(meta).T
x = sn.join(meta[['age at diagnosis', 'tumor size', 'lymph node status', 'nhg']])
num = lambda col: pd.to_numeric(x[col].replace('NA', np.nan), errors='coerce')  # noqa: E731
x['GH'] = x.y; x['edad'] = num('age at diagnosis'); x['tam'] = num('tumor size')
x['gang'] = x['lymph node status'].map({'NodeNegative': 0, 'SubMicroMet': 0, '1to3': 1, '4toX': 1})
x['grado'] = x.nhg.map({'G1': 1, 'G2': 2, 'G3': 3})
x['ERi'] = x.ER.astype(float); x['ILCi'] = x.ILC.astype(float)
x['LumAi'] = (x.pam50_oficial == 'LumA').where(x.pam50_oficial.notna()).astype(float)
for tcol, ecol in [('RFI_t', 'RFI'), ('OS_t', 'OS')]:
    for nombre, cov, sub in [('sin ajustar', ['GH'], x), ('clínico', ['GH', 'edad', 'tam', 'gang', 'grado'], x),
                             ('clín+bio', ['GH', 'edad', 'tam', 'gang', 'grado', 'ERi', 'ILCi', 'LumAi'], x),
                             ('ER+', ['GH', 'edad', 'tam', 'gang', 'grado', 'ILCi', 'LumAi'], x[x.ER == True])]:  # noqa: E712
        dd = sub[[tcol, ecol] + cov].dropna()
        m = CoxPHFitter().fit(dd, tcol, ecol)
        print(f'  {ecol} {nombre:11} n={len(dd)} ev={int(dd[ecol].sum())} HR={m.hazard_ratios_["GH"]:.2f} '
              f'[{np.exp(m.confidence_intervals_.loc["GH"]).values.round(2)}]')
km = KaplanMeierFitter()
for g in ['GL-', 'GH-']:
    dd = x[x.grupo == g].dropna(subset=['RFI_t', 'RFI'])
    km.fit(dd.RFI_t / 365.25, dd.RFI)
    print(f'  KM RFI {g} n={len(dd)} recaídas={int(dd.RFI.sum())} a 5 años {km.predict(5):.3f}')
