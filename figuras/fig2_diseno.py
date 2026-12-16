"""Fig. 2 (rehecha). Cómo son los tumores HER2-negativos con ARNm alto.
(a) Mosaicos de 100 casillas (1 % cada una) por subtipo PAM50 de 48 genes, con punto blanco en los lobulillares (TCGA).
(b) % de lobulillares por decil de ERBB2 en los HER2-negativos, en las dos cohortes.
(c) Réplica: líneas de GL− a GH− en TCGA-BRCA y SCAN-B."""
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Rectangle
from scipy.stats import spearmanr

import estilo as E
from lienzo import Lienzo, tinte

E.aplicar()
COH = {'TCGA-BRCA': pd.read_csv(f"{E.RES}/fig_tcga.csv", index_col=0),
       'SCAN-B': pd.read_csv(f"{E.RES}/fig_scanb.csv", index_col=0)}
NEG = {k: d[d.grupo.isin(['GL-', 'GH-'])] for k, d in COH.items()}
ORDEN = ['LumA', 'LumB', 'Normal', 'Her2', 'Basal']
NOMBRE = {'LumA': 'Luminal A', 'LumB': 'Luminal B', 'Normal': 'Normal-like', 'Her2': 'HER2-enriched', 'Basal': 'Basal-like'}
PAL = dict(E.PAM50)

W, H = 174.0, 118.0
L = Lienzo(W, H)
A = L.A


def mayor_resto(cuentas, total=100):
    """Reparte 100 casillas proporcionalmente (método del mayor resto)."""
    k = list(cuentas)
    v = np.array([cuentas[i] for i in k], float)
    q = v / v.sum() * total
    n = np.floor(q).astype(int)
    for i in np.argsort(-(q - n))[: total - n.sum()]:
        n[i] += 1
    return dict(zip(k, n))


def mosaico(x0, y0, d, lado=3.3, hueco=0.42):
    """10 × 10 casillas, de abajo arriba y de izquierda a derecha; dentro de cada subtipo, primero los lobulillares."""
    cu = {}
    for s in ORDEN:
        for ilc in (True, False):
            cu[(s, ilc)] = int(((d.pam50_48 == s) & (d.ILC == ilc)).sum())
    n = mayor_resto(cu)
    celdas = [k for k in cu for _ in range(n[k])]
    for i, (s, ilc) in enumerate(celdas):
        c, f = i // 10, i % 10                     # columnas de 10: el subtipo se lee de izquierda a derecha
        x, y = x0 + c * (lado + hueco), y0 + f * (lado + hueco)
        A.add_patch(Rectangle((x, y), lado, lado, fc=PAL[s], ec='none', zorder=2))
        if ilc:
            A.add_patch(Circle((x + lado / 2, y + lado / 2), 0.62, fc='white', ec='none', zorder=3))
    return 10 * lado + 9 * hueco


# ── a: mosaicos ─────────────────────────────────────────────────────────────────────────────────────────
XA, YA, WA, HA = 0.0, 52.0, 108.0, 62.0
L.letra(XA - 0.0, H - 0.5, 'a')
L.tarjeta(XA + 3.0, YA, WA - 3.0, HA, 'Same IHC score, different tumors', E.GH,
          'Each square is 1% of the HER2-negative tumors in TCGA-BRCA, colored by\n'
          'PAM50 subtype. White dots mark lobular carcinomas.')
t = NEG['TCGA-BRCA']
lado = 3.3
for j, g in enumerate(['GL-', 'GH-']):
    d = t[t.grupo == g]
    x0 = XA + 6.5 + j * 42.0
    y0 = YA + 9.0
    ancho = mosaico(x0, y0, d, lado=lado)
    sub = 'mRNA-low' if g == 'GL-' else 'mRNA-high'
    L.t(x0, y0 + ancho + 4.4, f"{E.ETIQ[g]}  {sub}", fontsize=6.8, weight='bold', color=E.GRUPO[g])
    L.t(x0 + ancho, y0 + ancho + 4.2, f"n = {len(d)}", fontsize=5.8, color=E.TINTA2, ha='right')
    pa = 100 * (d.pam50_48 == 'LumA').mean()
    pi = 100 * d.ILC.mean()
    xr = L.pastilla(x0 + 17.0, y0 - 4.2, f"Luminal A {pa:.0f}%", E.LUMA)
    L.pastilla(x0 + ancho, y0 - 4.2, f"lobular {pi:.0f}%", E.ILC)
# leyenda vertical
xl, yl = XA + 89.5, YA + 44.0
for i, s in enumerate(ORDEN):
    y = yl - i * 4.6
    A.add_patch(Rectangle((xl, y - 1.4), 2.8, 2.8, fc=PAL[s], ec='none'))
    L.t(xl + 4.0, y, NOMBRE[s], fontsize=5.8, va='center')
y = yl - 5 * 4.6
A.add_patch(Rectangle((xl, y - 1.4), 2.8, 2.8, fc=E.GRIS_CLARO, ec='none'))
A.add_patch(Circle((xl + 1.4, y), 0.62, fc='white', ec='none'))
L.t(xl + 4.0, y, 'lobular', fontsize=5.8, va='center')

# ── b: deciles ──────────────────────────────────────────────────────────────────────────────────────────
XB, WB = 111.0, 63.0
L.letra(XB - 1.5, H - 0.5, 'b')
L.tarjeta(XB, YA, WB, HA, 'More ERBB2 mRNA, more lobular', E.ILC,
          'HER2-negative tumors in ten equal groups,\nfrom lowest to highest ERBB2 mRNA.')
ax = L.ax(XB + 9.5, YA + 13.0, WB - 14.0, HA - 29.0)
ax.set_facecolor('none')
rhos = {}
for k, est in [('TCGA-BRCA', dict(ls=(0, (2.2, 1.4)), mfc='white', alpha=1.0)), ('SCAN-B', dict(ls='-', mfc=E.ILC, alpha=1.0))]:
    d = NEG[k].dropna(subset=['ILC']).copy()
    d['dec'] = pd.qcut(d.ERBB2, 10, labels=False)
    g = d.groupby('dec').agg(erbb2=('ERBB2', 'median'), ilc=('ILC', 'mean'))
    rhos[k] = spearmanr(g.erbb2, g.ilc).correlation
    ax.plot(np.arange(1, 11), 100 * g.ilc, color=E.ILC, lw=0.9, ls=est['ls'], marker='o', ms=2.6, mfc=est['mfc'], mec=E.ILC, mew=0.7)
    yfin = 100 * g.ilc.iloc[-1]
    ax.text(10.4, yfin, k.replace('-BRCA', ''), fontsize=5.8, color=E.ILC, va='center', ha='left')
ax.set_xlim(0.5, 11.9)
ax.set_xticks([1, 10])
ax.set_xticklabels(['lowest', 'highest'])
ax.spines['bottom'].set_bounds(1, 10)
ax.set_ylim(0, 35)
ax.set_yticks([0, 10, 20, 30])
ax.set_ylabel('Lobular (%)')
ax.set_xlabel('ERBB2 mRNA decile', labelpad=1)
xr = L.pastilla(XB + WB - 1.8, YA + 4.0, f"SCAN-B ρ = {rhos['SCAN-B']:.2f}", E.ILC)
L.pastilla(xr - 1.2, YA + 4.0, f"TCGA ρ = {rhos['TCGA-BRCA']:.2f}", E.ILC)

# ── c: réplica (líneas de GL− a GH−) ────────────────────────────────────────────────────────────────────
YC, HC = 3.0, 45.0
L.letra(XA, YC + HC + 1.6, 'c')
L.tarjeta(XA + 3.0, YC, W - 3.0, HC, 'The same profile in an independent cohort', E.TINTA,
          'Percentage of tumors with each feature, from GL$^{-}$ to GH$^{-}$.')
VARS = [('LumA', 'Luminal A', E.LUMA), ('ILC', 'lobular', E.ILC), ('Her2', 'HER2-enriched', PAL['Her2']),
        ('TNBC', 'triple-negative', PAL['Basal'])]


def separa(ys, gap=5.6):
    """Separa etiquetas (ordenadas de menor a mayor) para que no se pisen: cada grupo que choca se reparte
    alrededor de la media de sus posiciones reales."""
    ys = list(ys)
    grupos = [[i] for i in range(len(ys))]
    pos = list(ys)
    cambio = True
    while cambio:
        cambio = False
        for k in range(len(grupos) - 1):
            a, b = grupos[k], grupos[k + 1]
            if pos[b[0]] - pos[a[-1]] < gap - 1e-9:
                g = a + b
                c = np.mean([ys[i] for i in g]) - gap * (len(g) - 1) / 2
                for j, i in enumerate(g):
                    pos[i] = c + j * gap
                grupos[k:k + 2] = [g]
                cambio = True
                break
    return pos


def pct(d, v):
    if v in ('LumA', 'Her2'):
        return 100 * (d.pam50_48 == v).mean()
    return 100 * d[v].dropna().astype(bool).mean()


for j, (k, x0) in enumerate([('TCGA-BRCA', XA + 30.0), ('SCAN-B', XA + 116.0)]):
    d = NEG[k]
    ax = L.ax(x0, YC + 6.5, 26.0, HC - 20.0)
    ax.set_facecolor('none')
    ini, fin = [], []
    for v, nom, col in VARS:
        a, b = pct(d[d.grupo == 'GL-'], v), pct(d[d.grupo == 'GH-'], v)
        ax.plot([0, 1], [a, b], color=col, lw=1.3, marker='o', ms=3.0, mec='white', mew=0.4, solid_capstyle='round')
        ini.append([a, f"{a:.0f}", col])
        fin.append([b, f"{b:.0f}  {nom}", col])
    for lista, x, ha in [(ini, -0.10, 'right'), (fin, 1.10, 'left')]:
        for (y0, txt, col), yl in zip(sorted(lista), separa([f[0] for f in sorted(lista)])):
            ax.text(x, yl, txt, ha=ha, va='center', fontsize=5.8, color=col)
    ax.set_xlim(-0.05, 1.05)
    ax.set_ylim(-2, 68)
    ax.axis('off')
    ax.text(0, -6.5, 'GL$^{-}$', ha='center', va='top', fontsize=6.3, color=E.GL, weight='bold')
    ax.text(1, -6.5, 'GH$^{-}$', ha='center', va='top', fontsize=6.3, color=E.GH, weight='bold')
    n = d.grupo.value_counts()
    L.t(x0 - 9.0, YC + HC - 12.0, k, fontsize=6.6, weight='bold')
    L.t(x0 - 9.0, YC + HC - 15.4, f"{n['GL-']:,} + {n['GH-']:,} tumors", fontsize=5.8, color=E.TINTA2)
L.guardar('fig2_diseno')
