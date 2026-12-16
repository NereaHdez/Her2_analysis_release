"""Fig. 3 (rehecha). ¿Por qué los lobulillares tienen más ARNm de ERBB2?
(a) Diagrama de mediación lobular → Luminal A → GH−, en TCGA-BRCA y SCAN-B (PAM50 de 48 genes); grosor = OR.
(b) Número de copias de ERBB2 (GISTIC) por grupo en TCGA-BRCA.
(c) Varianza del ARNm de ERBB2 explicada por el número de copias y por ER + Luminal A (HER2-negativos, TCGA)."""
import re
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from matplotlib.patches import FancyArrowPatch, Rectangle

import estilo as E
from lienzo import Lienzo, tinte

warnings.filterwarnings('ignore')
E.aplicar()

# ── datos ───────────────────────────────────────────────────────────────────────────────────────────────
reg = pd.read_csv(f"{E.RES}/regresiones.tsv", sep='\t', index_col=0)
res = open(f"{E.RES}/RESUMEN.md").read()
med = re.findall(r'Mediación ILC→LumA_(\w+)→GH-: KHB ([\d.]+) IC95 \[([-\d.]+), ([-\d.]+)\]; proporción mediada ([-\d.]+)', res)
# orden en RESUMEN.md: TCGA oficial, TCGA 48, SCAN-B oficial, SCAN-B 48
PROP = {('TCGA-BRCA', 'oficial'): float(med[0][4]), ('TCGA-BRCA', '48'): float(med[1][4]),
        ('SCAN-B', 'oficial'): float(med[2][4]), ('SCAN-B', '48'): float(med[3][4])}
assert med[0][0] == 'oficial' and med[1][0] == '48' and med[2][0] == 'oficial' and med[3][0] == '48'


def or_(coh, var, modelo):
    d = reg[(reg.cohorte == coh) & reg.modelo.str.startswith(modelo)]
    return float(d.loc[var, 'OR'])


CAM = {}
for coh, f, ctrl in [('TCGA', 'fig_tcga', ['ER', 'ihc']), ('SCAN-B', 'fig_scanb', ['ER'])]:
    d = pd.read_csv(f"{E.RES}/{f}.csv", index_col=0)
    n = d[d.grupo.isin(['GL-', 'GH-'])].dropna(subset=['ILC', 'ER', 'pam50_48'] + ctrl).copy()
    n['LumA'] = (n.pam50_48 == 'LumA').astype(int)
    a = np.exp(sm.Logit(n.LumA, sm.add_constant(n[['ILC'] + ctrl].astype(float))).fit(disp=0).params['ILC'])
    m1 = reg[(reg.cohorte == coh) & reg.modelo.str.contains('mismos que M2 48')]     # M1 con los mismos tumores que M2
    CAM[coh] = dict(n=len(n), a=a, b=or_(coh, 'LumA_48', 'M2 + LumA 48'),
                    c0=float(m1.loc['ILC', 'OR']), c1=or_(coh, 'ILC', 'M2 + LumA 48'))

t = pd.read_csv(f"{E.RES}/fig_tcga.csv", index_col=0)
cn = t[t.gistic.notna()]
cc = t[t.grupo.isin(['GL-', 'GH-'])].dropna(subset=['log2CNA']).copy()
cc['LumA_48'] = (cc.pam50_48 == 'LumA').astype(float)
R2 = {k: sm.OLS(cc.ERBB2, sm.add_constant(cc[xs].astype(float))).fit().rsquared
      for k, xs in [('cn', ['log2CNA']), ('lum', ['ER', 'LumA_48']), ('todo', ['log2CNA', 'ER', 'LumA_48'])]}
f2 = pd.read_csv(f"{E.RES}/adenda_F2_logit.tsv", sep='\t', index_col=0)

W, H = 174.0, 104.0
L = Lienzo(W, H)
A = L.A


# ── a: mediación ────────────────────────────────────────────────────────────────────────────────────────
def flecha(p0, p1, orv, col, rad=0.0):
    lw = 0.6 + 1.5 * np.log(orv)
    A.add_patch(FancyArrowPatch(p0, p1, arrowstyle=f"-|>,head_length={2.0 + lw * 0.6:.2f},head_width={1.2 + lw * 0.35:.2f}",
                                color=col, lw=lw, shrinkA=0, shrinkB=0, mutation_scale=1.6,
                                connectionstyle=f"arc3,rad={rad}", zorder=1, capstyle='butt'))


def ancho(s, fs=6.4):
    return 2.2 + 0.98 * len(s.replace('$^{-}$', '-')) * fs / 5.8 + (1.6 if '$' in s else 0)


def nodo(c, s, col):
    """Pastilla centrada en c; devuelve la semicaja (ancho/2, alto/2) con 1 mm de aire."""
    w = ancho(s)
    L.pastilla(c[0] + w / 2, c[1], s, col, fs=6.4)
    return (w / 2 + 1.0, 1.8 + 1.0)


def borde(c, caja, hacia):
    """Punto donde la recta de c hacia `hacia` sale de la caja."""
    dx, dy = hacia[0] - c[0], hacia[1] - c[1]
    t = min(caja[0] / abs(dx) if dx else np.inf, caja[1] / abs(dy) if dy else np.inf)
    return (c[0] + t * dx, c[1] + t * dy)


def une(c0, k0, c1, k1, orv, col):
    flecha(borde(c0, k0, c1), borde(c1, k1, c0), orv, col)


YA, HA = 50.0, 51.0
L.letra(0.0, H - 0.5, 'a')
L.tarjeta(3.0, YA, W - 3.0, HA, 'Lobular tumors reach GH$^{-}$ partly through Luminal A', E.LUMA,
          'Odds ratios from logistic models of HER2-negative tumors (PAM50 with 48 genes).'
          ' Arrow width follows the odds ratio.')
for j, (coh, nombre, x0) in enumerate([('TCGA', 'TCGA-BRCA', 8.0), ('SCAN-B', 'SCAN-B', 93.0)]):
    c = CAM[coh]
    pI, pL, pG = (x0 + 7.0, YA + 10.0), (x0 + 36.0, YA + 29.0), (x0 + 63.0, YA + 10.0)
    L.t(x0 - 2.5, YA + HA - 13.0, nombre, fontsize=6.6, weight='bold')
    L.t(x0 - 2.5, YA + HA - 16.4, f"{c['n']:,} tumors", fontsize=5.8, color=E.TINTA2)
    kI, kL, kG = nodo(pI, 'lobular', E.ILC), nodo(pL, 'Luminal A', E.LUMA), nodo(pG, 'GH$^{-}$ mRNA-high', E.GH)
    une(pI, kI, pL, kL, c['a'], tinte(E.ILC, 0.15))
    une(pL, kL, pG, kG, c['b'], tinte(E.LUMA, 0.15))
    une(pI, kI, pG, kG, c['c1'], E.GRIS)
    # números
    L.t((pI[0] + pL[0]) / 2 - 2.0, (pI[1] + pL[1]) / 2 + 1.2, f"OR {c['a']:.1f}", fontsize=6.0, color=E.ILC, ha='right', va='center')
    L.t((pL[0] + pG[0]) / 2 + 2.0, (pL[1] + pG[1]) / 2 + 1.2, f"OR {c['b']:.1f}", fontsize=6.0, color=E.LUMA, ha='left', va='center')
    L.t((pI[0] + pG[0]) / 2, pI[1] - 3.0, f"direct OR {c['c0']:.2f} → {c['c1']:.2f}", fontsize=6.0, color=E.TINTA2, ha='center')
    L.t((pI[0] + pG[0]) / 2, pI[1] - 5.8, 'before → after adding Luminal A', fontsize=5.6, color=E.TINTA2, ha='center')
    # proporción mediada
    p48, pof = PROP[(nombre, '48')], PROP[(nombre, 'oficial')]
    L.pastilla(x0 + 85.0 - 8.0, YA + HA - 13.0, f"{100 * p48:.0f}% through Luminal A", E.LUMA, fs=6.2)
    L.t(x0 + 77.0, YA + HA - 16.6, f"official PAM50: {100 * pof:.0f}%", fontsize=5.6, color=E.TINTA2, ha='right')

# ── b: número de copias ─────────────────────────────────────────────────────────────────────────────────
YB, HB = 3.0, 43.0
XB, WB = 3.0, 80.0
L.letra(0.0, YB + HB + 1.6, 'b')
L.tarjeta(XB, YB, WB, HB, 'GH$^{-}$ tumors carry more low-level gains', E.CN[2],
          'ERBB2 copy number (GISTIC) in TCGA-BRCA.')
CATS = [(-1, 'loss'), (0, 'no change'), (1, 'gain'), (2, 'amplification')]
xb0, anch = XB + 22.0, WB - 25.0
for i, (g, sub) in enumerate([('GL-', 'IHC-neg.'), ('GH-', 'IHC-neg.'), ('GH+', 'IHC-pos.')]):
    d = cn[cn.grupo == g].gistic
    y = YB + 22.0 - i * 7.2
    L.t(xb0 - 2.0, y + 1.9, E.ETIQ[g], fontsize=6.4, weight='bold', color=E.GRUPO[g], ha='right', va='center')
    L.t(xb0 - 2.0, y - 0.6, f"n = {len(d)}", fontsize=5.6, color=E.TINTA2, ha='right', va='center')
    x = xb0
    for k, nom in CATS:
        p = 100 * (d == k).mean()
        w = anch * p / 100
        A.add_patch(Rectangle((x, y - 1.6), w, 4.6, fc=E.CN[k], ec='white', lw=0.4, zorder=2))
        if w > 5.5:
            col = 'white' if k == 2 else E.TINTA
            L.t(x + w / 2, y + 0.7, f"{p:.0f}%", fontsize=5.8, color=col, ha='center', va='center', zorder=3)
        x += w
# leyenda en línea
x = xb0
for k, nom in CATS:
    A.add_patch(Rectangle((x, YB + 31.0), 2.4, 2.4, fc=E.CN[k], ec='none'))
    L.t(x + 3.2, YB + 32.2, nom, fontsize=5.8, va='center')
    x += 4.2 + 1.05 * len(nom)

# ── c: varianza explicada ───────────────────────────────────────────────────────────────────────────────
XC = XB + WB + 6.0
WC = W - XC
L.letra(XC - 4.5, YB + HB + 1.6, 'c')
L.tarjeta(XC, YB, WC, HB, 'Copy number and luminal biology explain different parts', E.TINTA,
          'Share of the variation in ERBB2 mRNA explained by each set of\nvariables in HER2-negative tumors '
          f'(TCGA-BRCA, n = {len(cc)}).')
solo_cn = R2['todo'] - R2['lum']
solo_lum = R2['todo'] - R2['cn']
comun = R2['cn'] + R2['lum'] - R2['todo']
resto = 1 - R2['todo']
xc0, anc = XC + 2.5, WC - 5.0
yc = YB + 13.0
x = xc0
for v, col in [(solo_cn, E.CN[2]), (comun, '#7A5A8C'), (solo_lum, E.LUMA), (resto, E.GRIS_CLARO)]:
    w = anc * v
    A.add_patch(Rectangle((x, yc), w, 6.0, fc=col, ec='white', lw=0.4, zorder=2))
    x += w
# rótulos sobre la barra
L.t(xc0, yc + 10.6, 'copy number', fontsize=6.0, color=E.CN[2], weight='bold', va='center')
L.t(xc0, yc + 7.9, f"{100 * R2['cn']:.0f}%", fontsize=5.8, color=E.CN[2], va='center')
xl = xc0 + anc * (solo_cn + comun)
L.t(xl, yc + 10.6, 'ER + Luminal A', fontsize=6.0, color=E.LUMA, weight='bold', va='center')
L.t(xl, yc + 7.9, f"{100 * R2['lum']:.0f}%", fontsize=5.8, color=E.LUMA, va='center')
L.t(xc0 + anc, yc + 10.6, 'not explained', fontsize=6.0, color=E.TINTA2, ha='right', va='center')
L.t(xc0 + anc, yc + 7.9, f"{100 * resto:.0f}%", fontsize=5.8, color=E.TINTA2, ha='right', va='center')
L.t(xc0, yc - 1.6, f"Together {100 * R2['todo']:.0f}%. Overlap between the two: {100 * comun:.1f}%.", fontsize=5.8, color=E.TINTA2)
L.pastilla(XC + WC - 1.8, YB + 4.6, f"Luminal A OR {f2.loc['LumA_48', 'OR']:.1f} with copy number in the model", E.LUMA)

print({k: {kk: round(vv, 3) for kk, vv in v.items()} for k, v in CAM.items()}, {k: round(v, 3) for k, v in R2.items()}, PROP)
L.guardar('fig3_diseno')
