"""Fig. 1. (a) Lo que ve la IHC frente a lo que ve el ARNm (TCGA). (b) Las tres cohortes y sus grupos.
Las capas de datos de cada cohorte están en la Table S1 del suplementario."""
import json
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Rectangle

import estilo as E
from lienzo import Lienzo, celulas, tinte
import lienzo
lienzo.SOBRIO = True

E.aplicar()
t = pd.read_csv(f"{E.RES}/fig_tcga.csv", index_col=0)
MED = t.ERBB2.median()
rng = np.random.default_rng(3)

W, H = 174.0, 90.0
OY = -2.0                                        # margen inferior del panel a
L = Lienzo(W, H)
A = L.A

# ── a: mapa ─────────────────────────────────────────────────────────────────────────────────────────────
MX, MY, MW, MH = 47.0, OY + 12.0, 74.0, 68.0          # caja del mapa en mm
ax = L.ax(MX, MY, MW, MH)
filas = ['0', '1+', '2+/ISH−', '2+/ISH+', '3+']   # de abajo arriba
ys = {c: i for i, c in enumerate(filas)}
YL = (-1.2, 5.2)                 # franjas libres arriba y abajo para los nombres de los cuadrantes
XL = (3.8, 14.4)
# fondo de los cuadrantes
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
L.rejilla(ax, 'x')
ax.text(MED - 0.12, 3.5, 'median\nmRNA', ha='right', va='center', fontsize=5.6, color=E.TINTA2, linespacing=1.0,
        bbox=dict(fc='white', ec='none', alpha=0.85, pad=0.5), zorder=5)
# nombre de cada cuadrante
n = t.grupo.value_counts()
for g, x, y, ha in [('GL-', XL[0] + 0.25, -1.1, 'left'), ('GH-', XL[1] - 0.2, -1.1, 'right'),
                    ('GL+', XL[0] + 0.25, 5.1, 'left'), ('GH+', XL[1] - 0.2, 5.1, 'right')]:
    va = 'bottom' if y < 0 else 'top'
    sub = {'GL-': 'IHC-negative, mRNA-low', 'GH-': 'IHC-negative, mRNA-high',
           'GL+': 'IHC-positive, mRNA-low', 'GH+': 'IHC-positive, mRNA-high'}[g]
    col = E.GRUPO[g] if g in ('GL-', 'GH-') else E.TINTA2
    caja = dict(fc='white', ec='none', alpha=0.85, pad=0.6)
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
L.t(36.0, MY + MH + 4.0, 'HER2 IHC score', fontsize=6.5, weight='bold', ha='center')
L.t(MX + MW / 2, MY + MH + 4.0, 'ERBB2 mRNA, TCGA-BRCA (one dot per tumor)', fontsize=6.5, weight='bold', ha='center')
L.letra(0.5, H - 0.5, 'a')

# ── b: las tres cohortes ────────────────────────────────────────────────────────────────────────────────
CAP = f"{E.RES}/capas"
DAT = f"{E.RES}/../datos/capas"
sb = pd.read_csv(f"{E.RES}/fig_scanb.csv", index_col=0)
mb = pd.read_csv(f"{CAP}/fig_metabric.csv", index_col=0)
rp = pd.read_csv(f"{CAP}/fig_tcga_rppa.csv", index_col=0)
XC, WC, HCARD = 128.0, 45.5, 27.0
L.letra(XC - 1.5, H - 0.5, 'b')


def barra_grupos(y, cuentas, total):
    """Barra que reparte la cohorte analítica en sus grupos, con los colores del mapa."""
    x, ancho = XC + 1.8, WC - 3.6
    for g, k in cuentas:
        if k == 0:
            continue
        w = ancho * k / total
        A.add_patch(Rectangle((x, y), w, 3.2, fc=E.GRUPO[g], ec='white', lw=0.4, zorder=2))
        if w > 4.4:
            L.t(x + w / 2, y + 1.6, f"{k:,}", fontsize=5.6, color='white', ha='center', va='center', zorder=3)
        x += w
    L.t(XC + 1.8, y - 0.8, 'GL$^{-}$', fontsize=5.6, color=E.GL)
    L.t(XC + 1.8 + ancho * cuentas[0][1] / total, y - 0.8, 'GH$^{-}$', fontsize=5.6, color=E.GH)
    L.t(XC + WC - 1.8, y - 0.8, 'HER2-positive', fontsize=5.6, color=E.TINTA2, ha='right')


COHORTES = [('TCGA-BRCA', 'discovery; RNA-seq; 593 of 1,095 tumors with conclusive HER2', t),
            ('SCAN-B', 'validation; RNA-seq; 3,172 of 3,207 tumors with HER2 status', sb),
            ('METABRIC', f'validation; microarray; {len(mb):,} tumors with HER2 status', mb)]
L.t(XC + 1.8, MY + MH + 4.0, 'Groups in each cohort', fontsize=6.5, weight='bold')
for k, (nom, sub, d) in enumerate(COHORTES):
    y0 = MY + MH - 12.0 - k * 23.0
    L.t(XC + 1.8, y0 + 10.5, nom, fontsize=6.3, weight='bold')
    L.t(XC + 1.8, y0 + 7.4, sub.replace('; ', ', ', 1).replace('; ', '\n'), fontsize=5.4, color=E.TINTA2, linespacing=1.15)
    n = d.grupo.value_counts()
    barra_grupos(y0 - 1.0, [(g, int(n.get(g, 0))) for g in ('GL-', 'GH-', 'GL+', 'GH+')], int(n.sum()))

L.guardar('fig1')
