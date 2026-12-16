"""Comprueba que cada número del manuscrito sale de los resultados del análisis.

1. Reúne todos los valores numéricos de reanalisis/resultados (RESUMEN*.md, *.tsv y las tablas por paciente, más
   algunas cifras derivadas que se calculan aquí) y genera sus formas redondeadas (0-3 decimales, %, notación
   científica a×10^e).
2. Extrae cada número de los .tex que se pasen y marca los que no aparecen. Incluye resultados/capas/ (adendas c y d),
   salvo las tablas por gen y por paciente, y la Tabla 1 que genera tabla1.py. Los números que solo encuentran pareja en
   las capas se listan aparte, salvo con --capas (textos cuyas cifras salen de las capas).
Uso: python verifica_cifras.py [--capas] fichero.tex [otro.tex ...]
Los marcados se revisan a mano: pueden ser números estructurales (percentiles, años, 48 genes) o un error.
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd

AQUI = Path(__file__).parent
RES = AQUI.parent / 'reanalisis' / 'resultados'

valores = set()


def anade(v):
    try:
        v = float(v)
    except (TypeError, ValueError):
        return
    if not np.isfinite(v):
        return
    for x in (v, 100 * v):
        for d in range(0, 4):
            valores.add(round(x, d))
        if x != 0 and abs(x) < 0.001:
            e = int(np.floor(np.log10(abs(x))))
            m = x / 10 ** e
            valores.add(('sci', int(round(m)) if round(m) != 10 else 1, e if round(m) != 10 else e + 1))


# 1. valores de los ficheros de resultados
MD_CAPAS = ('RESUMEN_CAPAS.md', 'RESUMEN_D.md', 'RESUMEN_D1.md', 'RESUMEN_C1.md')   # salidas de las adendas c y d
for f in [g for g in RES.glob('*.md') if g.name not in MD_CAPAS] + [RES / 'tabla1.tex']:  # Tabla 1: la genera tabla1.py
    for t in re.findall(r'-?\d+\.?\d*(?:e[-+]?\d+)?', f.read_text()):
        anade(t)
CAPAS = RES / 'capas'
GRANDES = ('C1_deseq_', 'D2_oof')          # miles de genes o de pacientes: cualquier número encontraría pareja
for f in RES.glob('*.tsv'):
    df = pd.read_csv(f, sep='\t')
    for c in df.columns:
        for v in pd.to_numeric(df[c], errors='coerce').dropna().values:
            anade(v)
# cifras derivadas que se calculan en las figuras o en el texto
t = pd.read_csv(RES / 'fig_tcga.csv', index_col=0)
s = pd.read_csv(RES / 'fig_scanb.csv', index_col=0)
for d in (t, s):
    for g, n in d.grupo.value_counts().items():
        anade(n)
    anade(len(d))
    anade(d.ERBB2.median())
    neg = d[d.grupo.isin(['GL-', 'GH-'])]
    anade(len(neg))
    for g in ['GL-', 'GH-', 'GL+', 'GH+']:
        x = d[d.grupo == g]
        anade(x.ERBB2.median())
        for v in ['ILC', 'ER', 'PR', 'TNBC']:
            anade(x[v].dropna().astype(bool).mean())
        for col in ['pam50_oficial', 'pam50_48']:
            for k, p in x[col].value_counts(normalize=True).items():
                anade(p)
            for k, p in (x[col].value_counts() / len(x)).items():
                anade(p)
    x = neg.dropna(subset=['ILC']).copy()
    x['dec'] = pd.qcut(x.ERBB2, 10, labels=False)
    for p in x.groupby('dec').ILC.mean():
        anade(p)
for c in t.ihc_cat.value_counts().values:
    anade(c)
su = pd.read_csv(RES / 'adenda_scanb_superv.csv', index_col=0)
for g in ['GL-', 'GH-']:
    x = su[su.grupo == g].dropna(subset=['RFI_t', 'RFI'])
    anade(len(x)); anade(x.RFI.sum())
r2 = re.findall(r'R² = ([\d.]+)', (RES / 'RESUMEN_ADENDA.md').read_text())
r2 = [float(v) for v in r2]
anade(r2[0] + r2[1] - r2[2])          # solapamiento
anade(1 - r2[2])                      # no explicado
anade(100 - 95.6); anade(100 - 92.8)  # % de cambios 50→48 (de RESUMEN.md)

# valores de las capas (adendas c y d). Se guardan aparte: un número del texto que solo encuentra pareja aquí se
# lista para revisarlo a mano, porque con tantos valores una coincidencia casual podría esconder un error.
base = set(valores)
for f in [g for g in RES.glob('*.md') if g.name in MD_CAPAS]:
    for t in re.findall(r'-?\d+\.?\d*(?:e[-+]?\d+)?', f.read_text()):
        anade(t)
for f in [g for g in CAPAS.glob('*.tsv') if not g.name.startswith(GRANDES)]:
    df = pd.read_csv(f, sep='\t')
    for c in df.columns:
        for v in pd.to_numeric(df[c], errors='coerce').dropna().values:
            anade(v)
mb = pd.read_csv(CAPAS / 'fig_metabric.csv', index_col=0)
anade(len(mb)); anade(mb.ERBB2.median())
for g, n in mb.grupo.value_counts().items():
    anade(n)
anade(mb.loc[mb.her2pos, 'ERBB2'].min()); anade(mb.loc[~mb.her2pos, 'ERBB2'].max()); anade((~mb.her2pos).sum())
for g in ['GL-', 'GH-', 'GH+']:
    x = mb[mb.grupo == g]
    for v in ['ILC', 'ER', 'LumA', 'Basal']:
        anade(x[v].dropna().astype(bool).mean())
    for k in (1, 2):
        anade((x.cna.dropna() == k).mean())
anade(int(mb.rrbs.notna().sum()))
rp = pd.read_csv(CAPAS / 'fig_tcga_rppa.csv', index_col=0)
r_ = rp.dropna(subset=['HER2p'])
anade(len(r_)); anade((~r_.her2pos).sum()); anade(r_.her2pos.sum())
oof = pd.read_csv(CAPAS / 'D2_oof.tsv', sep='\t', index_col=0).join(rp[['ihc', 'ERBB2']])
from sklearn.metrics import roc_auc_score
anade(roc_auc_score(oof.y, oof.ihc)); anade(roc_auc_score(oof.y, oof.ERBB2)); anade(oof.y.sum()); anade(len(oof))
anade(len(pd.read_csv(CAPAS / 'C3_sondas_tcga.tsv', sep='\t')))
_x = pd.ExcelFile(RES.parent / 'datos' / 'capas' / 'fuscc_source_data.xlsx').parse('Fig 5e-h&S10h-i', index_col=0)
_ct = pd.crosstab(_x['HER2_low_status_RE'], _x['Amp_Peak.21_17q12'])   # FUSCC HR+: ganancia de 17q12 por estado HER2
for _g in _ct.index:
    anade(_ct.loc[_g].sum()); anade(_ct.loc[_g, 'Ga'] / _ct.loc[_g].sum())

# Table S1 del suplementario: tumores con cada capa (copias, mutaciones, seguimiento)
import json
_t1 = pd.read_csv(RES / 'fig_tcga.csv', index_col=0)
_s1 = pd.read_csv(RES / 'fig_scanb.csv', index_col=0)
anade(int(_t1.gistic.notna().sum())); anade(int(_t1.PFS_MONTHS.notna().sum()))
anade(int(_t1.index.isin({s_[:12] for s_ in json.load(open(RES.parent / 'datos' / 'capas' / 'tcga_secuenciadas.json'))}).sum()))
_sv = pd.read_csv(CAPAS / 'fig_scanb_superv_todos.csv', index_col=0).replace('NA', float('nan'))
anade(int(_sv.loc[_sv.index.isin(_s1.index), 'overall survival event'].notna().sum()))

# 2. números del manuscrito
import sys
CON_CAPAS = '--capas' in sys.argv          # las capas son fuente legítima de las cifras del texto
ficheros = [Path(x) for x in sys.argv[1:] if x != '--capas']
if not ficheros:
    sys.exit('Uso: python verifica_cifras.py [--capas] fichero.tex [otro.tex ...]')
if CON_CAPAS:
    base = set(valores)
partes = []
for fi in ficheros:
    tex = fi.read_text()
    if '\\abstract{' in tex:            # manuscrito completo: del resumen al backmatter, más su suplementario
        _supl = tex[tex.index('\\section*{Supplementary'):] if '\\section*{Supplementary' in tex else ''
        _esm = fi.parent / 'esm_1.tex'
        if _esm.exists() and len(ficheros) == 1:
            _t = _esm.read_text(); _supl += _t[_t.index('\\includegraphics'):]
        partes.append(tex[tex.index('\\abstract{'):tex.index('\\backmatter')] + _supl)
    else:                                # secciones sueltas (Resultados, Métodos, suplementario): el fichero entero, sin preámbulo
        partes.append(tex[tex.index('\\begin{document}'):] if '\\begin{document}' in tex else tex)
tex = '\n'.join(partes)
tex = re.sub(r'(?m)%.*$', '', tex)
tex = re.sub(r'\\(cite|ref|label|includegraphics|bibliography)\{[^}]*\}', '', tex)
tex = re.sub(r'\\(begin|end)\{[^}]*\}(\[[^]]*\])?', '', tex)
tex = tex.replace('{,}', '')
frases = re.split(r'(?<=[.!?])\s+', tex)

ESTRUCTURALES = {2, 3, 4, 5, 10, 15, 16, 17, 18, 25, 33, 48, 50, 60, 67, 75, 90, 95, 100, 1095, 3207, 2000, 20261215,
                 60660, 0.05, 1.5, 1.0, 3.10, 0.14, 1.3, 1.10, 1.5, 1.0, 2.0, 7.0, 6.0,
                 1500, 39687914, 2026,   # v5: promotor (−1.500 pb, TSS de ERBB2 en GRCh38) y año de las fechas del plan
                 0.28, 1.15, 0.5, 2022}  # versiones (lifelines 0.28, SciPy 1.15, PyDESeq2 0.5.2) y versión 2022 del MBC Project
marcados, solo_capas = [], []
for fr in frases:
    # notación científica a \times 10^{-e}
    for m, e in re.findall(r'(\d+)\s*\$?\s*\\times\s*\$?\s*10\$?\^\{?(-?\d+)\}?\$?', fr):
        if ('sci', int(m), int(e)) not in valores:
            marcados.append((f'{m}e{e}', fr))
        elif ('sci', int(m), int(e)) not in base:
            solo_capas.append((f'{m}e{e}', fr))
    limpio = re.sub(r'(\d+)\s*\$?\s*\\times\s*\$?\s*10\$?\^\{?(-?\d+)\}?\$?', ' ', fr)
    limpio = re.sub(r'(GSE|PID|PCI|C-ING|SICEIA|brca\_tcga|log\$\_2\$|log\_2|Fig\.~?|S)\S*', ' ', limpio)
    for n in re.findall(r'(?<![\w.])(\d{1,3}(?:,\d{3})+|\d+(?:\.\d+)?)(?![\w])', limpio):
        v = float(n.replace(',', ''))
        if v in ESTRUCTURALES or v in base:
            continue
        if v in valores:
            solo_capas.append((n, fr))
            continue
        marcados.append((n, fr))

print(f'{len(valores)} valores de referencia; {len(marcados)} números del texto sin correspondencia:\n')
for n, fr in marcados:
    print(f'[{n}]  ' + ' '.join(fr.split())[:230])
print(f'\n{len(solo_capas)} números que solo encuentran pareja en las capas nuevas (revisar que es la cifra que toca):\n')
for n, fr in solo_capas:
    print(f'[{n}]  ' + ' '.join(fr.split())[:230])
