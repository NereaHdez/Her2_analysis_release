"""Fig. 1. (a) Lo que ve la IHC frente a lo que ve el ARNm (TCGA). (b) Las tres cohortes y sus grupos.
(c) Qué capa de datos aporta cada cohorte y en qué figura se usa."""
import json
import os
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Rectangle

import estilo as E
from lienzo import Lienzo, celulas, tinte

E.aplicar()
t = pd.read_csv(f"{E.RES}/fig_tcga.csv", index_col=0)
MED = t.ERBB2.median()
rng = np.random.default_rng(3)

W, H = 174.0, 150.0
OY = 58.0                                        # el panel a sube 58 mm; abajo va el panel c
L = Lienzo(W, H)
A = L.A

# ── a: mapa ─────────────────────────────────────────────────────────────────────────────────────────────
MX, MY, MW, MH = 47.0, OY + 12.0, 74.0, 68.0          # caja del mapa en mm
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

# ── b: las tres cohortes ────────────────────────────────────────────────────────────────────────────────
CAP = f"{E.RES}/capas"
DAT = os.path.join(os.path.dirname(E.RES), "datos", "capas")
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


COHORTES = [('TCGA-BRCA', 'discovery, RNA-seq', t, '1,095 tumors, 593 with conclusive HER2'),
            ('SCAN-B', 'validation, RNA-seq', sb, '3,207 tumors, 3,172 with HER2 status'),
            ('METABRIC', 'validation, microarray', mb, f'{len(mb):,} tumors with HER2 status')]
for k, (nom, sub, d, frase) in enumerate(COHORTES):
    y0 = H - 4.0 - (k + 1) * HCARD - k * 3.0
    L.tarjeta(XC, y0, WC, HCARD, nom, E.TINTA if k == 0 else E.TINTA2, sub)
    L.t(XC + 1.8, y0 + HCARD - 11.0, frase, fontsize=5.8, color=E.TINTA2)
    n = d.grupo.value_counts()
    barra_grupos(y0 + 6.0, [(g, int(n.get(g, 0))) for g in ('GL-', 'GH-', 'GL+', 'GH+')], int(n.sum()))

# ── c: capas de datos por cohorte ───────────────────────────────────────────────────────────────────────
YC, HC = 2.0, 50.0
L.letra(0.5, YC + HC + 1.5, 'c')
L.tarjeta(3.0, YC, W - 3.0, HC, 'Data layers in each cohort', E.TINTA,
          'Number of tumors with each layer. Dark dots are the three main cohorts; gray dots, cohorts used only as checks.')
met = pd.read_csv(f"{DAT}/tcga_metilacion_erbb2.csv", index_col=0)
met = met[met.index.str[13:15] == '01'].index.str[:12].unique()
ms_tcga = len(set(x['patientId'] for x in json.load(open(f"{DAT}/tcga_cptac_prot.json"))) & set(t.index))
sec = set(s_[:12] for s_ in json.load(open(f"{DAT}/tcga_secuenciadas.json")))
sv_s = pd.read_csv(f"{CAP}/fig_scanb_superv_todos.csv", index_col=0).replace('NA', np.nan)
sv_s = sv_s[sv_s.index.isin(sb.index)]
COLS = ['ERBB2 mRNA', 'HER2 status', 'copy\nnumber', 'promoter\nmethylation', 'HER2 protein\n(RPPA)',
        'HER2 protein\n(mass spec.)', 'mutations', 'relapse and\nsurvival']
FIG = ['Figs. 1–3', 'Figs. 1–2', 'Fig. 3', 'Fig. 3', 'Fig. 4', 'ESM', 'ESM', 'Fig. 2']
cptac = len({x['patientId'] for x in json.load(open(f"{DAT}/cptac_prot.json"))})
mbc = 78
FILAS = [('TCGA-BRCA', E.TINTA, [len(t), len(t), int(t.gistic.notna().sum()), int(met.isin(t.index).sum()),
                                 int(rp.HER2p.notna().sum()), ms_tcga, int(t.index.isin(sec).sum()), int(t.PFS_MONTHS.notna().sum())]),
         ('SCAN-B', E.TINTA, [len(sb), len(sb), 0, 0, 0, 0, 0, int(sv_s['overall survival event'].notna().sum())]),
         ('METABRIC', E.TINTA, [len(mb), len(mb), int(mb.cna.notna().sum()), int(mb.rrbs.notna().sum()), 0, 0, 0, int(mb.OS_MONTHS.notna().sum())]),
         ('CPTAC 2020', E.GRIS, [cptac, cptac, 0, 0, 0, cptac, 0, 0]),
         ('MBC Project', E.GRIS, [mbc, mbc, 0, 0, 0, 0, 0, 0])]
X0, DX = 34.0, 17.6
YH = YC + HC - 13.5
for j, (c, f) in enumerate(zip(COLS, FIG)):
    x = X0 + j * DX
    L.t(x, YH, c, fontsize=5.9, ha='center', va='top', linespacing=1.0, weight='bold')
    L.t(x, YH - 7.0, f, fontsize=5.4, ha='center', va='top', color=E.TINTA2)
for i, (nom, col, ns) in enumerate(FILAS):
    y = YH - 12.8 - i * 5.3
    L.t(7.0, y, nom, fontsize=6.2, va='center', color=col, weight='bold' if col == E.TINTA else 'normal')
    for j, k in enumerate(ns):
        x = X0 + j * DX
        if k:
            A.add_patch(Circle((x - 4.2, y), 1.25, fc=col, ec='none'))
            L.t(x - 2.2, y, f"{k:,}", fontsize=5.8, va='center', color=col)
        else:
            A.plot([x - 4.8, x - 3.6], [y, y], color=E.GRIS_CLARO, lw=0.8)
L.guardar('fig1_v5')
