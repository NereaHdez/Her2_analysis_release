"""Fig. 1 (rehecha). (a) Lo que ve la IHC frente a lo que ve el ARNm: células teñidas como rótulos de fila y cada tumor de
TCGA como un punto; la mediana parte el mapa en los cuatro grupos. (b) Las dos cohortes."""
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

import estilo as E
from lienzo import Lienzo, celulas, tinte

E.aplicar()
t = pd.read_csv(f"{E.RES}/fig_tcga.csv", index_col=0)
MED = t.ERBB2.median()
rng = np.random.default_rng(3)

W, H = 174.0, 92.0
L = Lienzo(W, H)
A = L.A

# ── a: mapa ─────────────────────────────────────────────────────────────────────────────────────────────
MX, MY, MW, MH = 47.0, 12.0, 74.0, 68.0          # caja del mapa en mm
ax = L.ax(MX, MY, MW, MH)
filas = ['0', '1+', '2+/ISH−', '2+/ISH+', '3+']   # de abajo arriba
ys = {c: i for i, c in enumerate(filas)}
YL = (-0.55, 4.55)
XL = (3.8, 14.4)
# fondo de los cuadrantes
for (x0, x1, y0, y1, g) in [(XL[0], MED, YL[0], 2.5, 'GL-'), (MED, XL[1], YL[0], 2.5, 'GH-'),
                            (XL[0], MED, 2.5, YL[1], 'GL+'), (MED, XL[1], 2.5, YL[1], 'GH+')]:
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fc=tinte(E.GRUPO[g], 0.90 if g in ('GL-', 'GH-') else 0.94), ec='none', zorder=0))
for c in filas:
    d = t[t.ihc_cat == c]
    y = ys[c] + rng.uniform(-0.32, 0.32, len(d))
    ax.scatter(d.ERBB2, y, s=2.6, c=[E.GRUPO[g] for g in d.grupo], lw=0, alpha=0.85, zorder=2)
ax.axvline(MED, color=E.TINTA2, lw=0.7, ls=(0, (2.5, 1.5)), zorder=1)
ax.axhline(2.5, color=E.TINTA2, lw=0.7, zorder=1)
ax.set_xlim(*XL)
ax.set_ylim(*YL)
ax.set_yticks([])
ax.spines['left'].set_visible(False)
ax.set_xlabel('ERBB2 mRNA, log$_2$(CPM + 1)')
ax.text(MED - 0.12, 3.5, 'median\nmRNA', ha='right', va='center', fontsize=5.6, color=E.TINTA2, linespacing=1.0,
        bbox=dict(fc='white', ec='none', alpha=0.85, pad=0.5), zorder=5)
# nombre de cada cuadrante
n = t.grupo.value_counts()
for g, x, y, ha in [('GL-', XL[0] + 0.25, -0.42, 'left'), ('GH-', XL[1] - 0.2, -0.42, 'right'),
                    ('GL+', XL[0] + 0.25, 4.42, 'left'), ('GH+', XL[1] - 0.2, 4.42, 'right')]:
    va = 'bottom' if y < 0 else 'top'
    sub = {'GL-': 'IHC-negative, mRNA-low', 'GH-': 'IHC-negative, mRNA-high',
           'GL+': 'IHC-positive, mRNA-low', 'GH+': 'IHC-positive, mRNA-high'}[g]
    col = E.GRUPO[g] if g in ('GL-', 'GH-') else E.TINTA2
    caja = dict(fc='white', ec='none', alpha=0.85, pad=0.6) if g in ('GL+', 'GH+') else None
    ax.text(x, y + (0.22 if va == 'bottom' else -0.22), f"{E.ETIQ[g]}  n = {n[g]}", ha=ha, va=va, fontsize=6.6, color=col, weight='bold', bbox=caja, zorder=5)
    ax.text(x, y, sub, ha=ha, va=va, fontsize=5.8, color=col, bbox=caja, zorder=5)

# rótulos de fila: células teñidas + nombre
def ymm(yd):
    return MY + (yd - YL[0]) / (YL[1] - YL[0]) * MH


niveles = {'0': (0, None), '1+': (1, None), '2+/ISH−': (2, 2), '2+/ISH+': (2, 7), '3+': (3, None)}
etiq = {'0': '0', '1+': '1+', '2+/ISH−': '2+\nISH−', '2+/ISH+': '2+\nISH+', '3+': '3+'}
for c in filas:
    yy = ymm(ys[c])
    nv, ish = niveles[c]
    celulas(L, 36.0, yy, nv, ish=ish, s=0.95)
    L.t(28.0, yy + 0.2, etiq[c], fontsize=6.6, ha='right', va='center', linespacing=1.0)
    L.t(28.0, yy - 3.3 if '\n' not in etiq[c] else yy - 4.6, f"n = {(t.ihc_cat == c).sum()}", fontsize=5.4, color=E.TINTA2, ha='right', va='center')
# corchetes HER2-negativo / positivo
for (y0, y1, lab) in [(ymm(-0.45), ymm(2.42), 'HER2-negative'), (ymm(2.58), ymm(4.45), 'HER2-positive')]:
    A.plot([6.5, 6.5], [y0, y1], color=E.TINTA2, lw=0.6)
    L.t(5.0, (y0 + y1) / 2, lab, fontsize=6.0, color=E.TINTA2, rotation=90, ha='center', va='center')
L.t(36.0, MY + MH + 6.0, 'What IHC sees', fontsize=6.8, weight='bold', ha='center')
L.t(36.0, MY + MH + 2.6, 'membrane staining', fontsize=5.8, color=E.TINTA2, ha='center')
L.t(MX + MW / 2, MY + MH + 6.0, 'What mRNA sees', fontsize=6.8, weight='bold', ha='center')
L.t(MX + MW / 2, MY + MH + 2.6, 'each dot is one tumor (TCGA-BRCA)', fontsize=5.8, color=E.TINTA2, ha='center')
L.letra(0.5, H - 0.5, 'a')

# ── b: cohortes ─────────────────────────────────────────────────────────────────────────────────────────
XC, WC = 128.0, 45.5
L.letra(XC - 1.5, H - 0.5, 'b')
L.tarjeta(XC, 49.0, WC, 37.0, 'TCGA-BRCA', E.TINTA, 'discovery cohort')
L.t(XC + 1.8, 49.0 + 37.0 - 11.5, '1,095 primary tumors', fontsize=6.0)
L.t(XC + 1.8, 49.0 + 37.0 - 15.0, f'{len(t):,} with conclusive HER2 status', fontsize=6.0, color=E.TINTA2)
def fila_pastillas(x0, y, textos, col):
    x = x0
    for s in textos:
        w = 2.2 + 0.98 * len(s)
        L.pastilla(x + w, y, s, col)
        x += w + 1.2


def barra_grupos(y, cuentas, total):
    """Barra que reparte la cohorte analítica en sus grupos, con los colores del mapa."""
    x, ancho = XC + 1.8, WC - 3.6
    for g, k in cuentas:
        w = ancho * k / total
        A.add_patch(Rectangle((x, y), w, 3.2, fc=E.GRUPO[g], ec='white', lw=0.4, zorder=2))
        if w > 4.4:
            L.t(x + w / 2, y + 1.6, f"{k:,}", fontsize=5.6, color='white', ha='center', va='center', zorder=3)
        x += w
    L.t(XC + 1.8, y - 0.8, 'GL$^{-}$', fontsize=5.6, color=E.GL)
    L.t(XC + 1.8 + ancho * cuentas[0][1] / total, y - 0.8, 'GH$^{-}$', fontsize=5.6, color=E.GH)
    L.t(XC + WC - 1.8, y - 0.8, 'HER2-positive', fontsize=5.6, color=E.TINTA2, ha='right')


nt = t.grupo.value_counts()
barra_grupos(49.0 + 15.5, [(g, nt[g]) for g in ('GL-', 'GH-', 'GL+', 'GH+')], len(t))
fila_pastillas(XC + 1.8, 49.0 + 7.0, ['RNA-seq', 'HER2 IHC + ISH'], E.TINTA)
fila_pastillas(XC + 1.8, 49.0 + 2.6, ['copy number', 'PAM50'], E.TINTA)

L.tarjeta(XC, 6.0, WC, 37.0, 'SCAN-B', E.TINTA2, 'external validation cohort')
L.t(XC + 1.8, 6.0 + 37.0 - 11.5, '3,207 primary tumors', fontsize=6.0)
sb = pd.read_csv(f"{E.RES}/fig_scanb.csv", index_col=0).grupo.value_counts()
L.t(XC + 1.8, 6.0 + 37.0 - 15.0, f'{int(sb.sum()):,} with clinical HER2 status', fontsize=6.0, color=E.TINTA2)
barra_grupos(6.0 + 15.5, [(g, sb[g]) for g in ('GL-', 'GH-', 'GL+', 'GH+')], int(sb.sum()))
fila_pastillas(XC + 1.8, 6.0 + 7.0, ['RNA-seq', 'HER2 status', 'PAM50'], E.TINTA2)
fila_pastillas(XC + 1.8, 6.0 + 2.6, ['relapse and survival'], E.TINTA2)

L.guardar('fig1_diseno')
