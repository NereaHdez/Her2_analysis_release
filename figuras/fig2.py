"""Fig. 2. Cómo son los tumores HER2-negativos con ARNm alto, en tres cohortes.
(a) Mosaicos de 100 casillas (1 % cada una) por subtipo PAM50 de 48 genes, con punto blanco en los lobulillares (TCGA).
(b) % de lobulillares por decil de ERBB2 en los HER2-negativos, en las tres cohortes.
(c) Réplica: líneas de GL− a GH− en TCGA-BRCA, SCAN-B y METABRIC (subtipo PAM50 publicado con METABRIC).
(d) Pronóstico: HR de GH− frente a GL− en SCAN-B y METABRIC."""
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Rectangle
from scipy.stats import spearmanr

import estilo as E
from lienzo import Lienzo, tinte
import lienzo
lienzo.SOBRIO = True

E.aplicar()
CAP = f"{E.RES}/capas"
_mb = pd.read_csv(f"{CAP}/fig_metabric.csv", index_col=0)
_mb['pam50_48'] = _mb.CLAUDIN_SUBTYPE.replace({'claudin-low': 'Claudin', 'NC': np.nan})   # subtipo publicado con METABRIC
COH = {'TCGA-BRCA': pd.read_csv(f"{E.RES}/fig_tcga.csv", index_col=0),
       'SCAN-B': pd.read_csv(f"{E.RES}/fig_scanb.csv", index_col=0),
       'METABRIC': _mb}
NEG = {k: d[d.grupo.isin(['GL-', 'GH-'])] for k, d in COH.items()}
ORDEN = ['LumA', 'LumB', 'Normal', 'Her2', 'Basal']
NOMBRE = {'LumA': 'Luminal A', 'LumB': 'Luminal B', 'Normal': 'Normal-like', 'Her2': 'HER2-enriched', 'Basal': 'Basal-like'}
PAL = dict(E.PAM50)

W, H = 174.0, 124.0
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
XA, YA, WA, HA = 0.0, 58.0, 108.0, 62.0
L.letra(XA - 0.0, H - 0.5, 'a')
L.tarjeta(XA + 3.0, YA, WA - 3.0, HA, 'PAM50 subtype and lobular histology, TCGA-BRCA', E.GH,
          'Each square is 1% of the HER2-negative tumors in TCGA-BRCA, colored by\n'
          'PAM50 subtype. White dots mark lobular carcinomas.')
t = NEG['TCGA-BRCA']
lado = 3.3
for j, g in enumerate(['GL-', 'GH-']):
    d = t[t.grupo == g]
    x0 = XA + 6.5 + j * 42.0
    y0 = YA + 12.0
    ancho = mosaico(x0, y0, d, lado=lado)
    sub = 'mRNA-low' if g == 'GL-' else 'mRNA-high'
    L.t(x0, y0 + ancho + 4.4, f"{E.ETIQ[g]}  {sub}", fontsize=6.8, weight='bold', color=E.GRUPO[g])
    L.t(x0 + ancho, y0 + ancho + 4.2, f"n = {len(d)}", fontsize=5.8, color=E.TINTA2, ha='right')
    pa = 100 * (d.pam50_48 == 'LumA').mean()
    pi = 100 * d.ILC.mean()
    xr = L.pastilla(x0 + 17.0, y0 - 4.2, f"Luminal A {pa:.0f}%", E.LUMA)
    L.pastilla(x0 + ancho, y0 - 4.2, f"lobular {pi:.0f}%", E.ILC)
# leyenda vertical
xl, yl = XA + 89.5, YA + 47.0
for i, s in enumerate(ORDEN):
    y = yl - i * 4.6
    A.add_patch(Rectangle((xl, y - 1.4), 2.8, 2.8, fc=PAL[s], ec='none'))
    L.t(xl + 4.0, y, NOMBRE[s], fontsize=5.8, va='center')
y = yl - 5 * 4.6
A.add_patch(Rectangle((xl, y - 1.4), 2.8, 2.8, fc=E.GRIS_CLARO, ec='none'))
A.add_patch(Circle((xl + 1.4, y), 0.62, fc='white', ec='none'))
L.t(xl + 4.0, y, 'lobular', fontsize=5.8, va='center')
L.t(xl, y - 5.2, '1 square = 1%\nof tumors', fontsize=5.4, color=E.TINTA2, va='top', linespacing=1.1)

# ── b: deciles ──────────────────────────────────────────────────────────────────────────────────────────
XB, WB = 111.0, 63.0
L.letra(XB - 1.5, H - 0.5, 'b')
L.tarjeta(XB, YA, WB, HA, 'Lobular carcinoma by ERBB2 mRNA decile', E.ILC,
          'HER2-negative tumors in ten equal groups,\nfrom lowest to highest ERBB2 mRNA.')
ax = L.ax(XB + 9.5, YA + 13.0, WB - 14.0, HA - 22.0)
ax.set_facecolor('none')
rhos = {}
for k, est in [('TCGA-BRCA', dict(ls=(0, (2.2, 1.4)), mfc='white', alpha=1.0)), ('SCAN-B', dict(ls='-', mfc=E.ILC, alpha=1.0)),
               ('METABRIC', dict(ls=(0, (0.6, 1.0)), mfc=E.ILC, alpha=1.0))]:
    d = NEG[k].dropna(subset=['ILC']).copy()
    d['ILC'] = d.ILC.astype(float)
    d['dec'] = pd.qcut(d.ERBB2, 10, labels=False)
    g = d.groupby('dec').agg(erbb2=('ERBB2', 'median'), ilc=('ILC', 'mean'))
    rhos[k] = spearmanr(g.erbb2, g.ilc).correlation
    ax.plot(np.arange(1, 11), 100 * g.ilc, color=E.ILC, lw=0.9, ls=est['ls'], marker='s' if k == 'METABRIC' else 'o',
            ms=2.6, mfc=est['mfc'], mec=E.ILC, mew=0.7)
    yfin = 100 * g.ilc.iloc[-1]
    ax.text(10.4, yfin, k.replace('-BRCA', ''), fontsize=5.8, color=E.ILC, va='center', ha='left')
ax.set_xlim(0.5, 11.9)
ax.set_xticks([1, 10])
ax.set_xticklabels(['lowest', 'highest'])
ax.spines['bottom'].set_bounds(1, 10)
ax.set_ylim(0, 35)
ax.set_yticks([0, 10, 20, 30])
ax.set_ylabel('Lobular (%)')
L.rejilla(ax, 'y')
ax.set_xlabel('ERBB2 mRNA decile', labelpad=1)
L.t(XB + 2.0, YA + 5.6, f"ρ: TCGA {rhos['TCGA-BRCA']:.2f}, SCAN-B {rhos['SCAN-B']:.2f}, METABRIC {rhos['METABRIC']:.2f}",
    fontsize=5.6, color=E.ILC)

# ── c: réplica en tres cohortes ─────────────────────────────────────────────────────────────────────────
YC, HC = 3.0, 50.0
WCc = 118.0
L.letra(XA, YC + HC + 1.6, 'c')
L.tarjeta(XA + 3.0, YC, WCc - 3.0, HC, 'Tumors with each feature (%)', E.TINTA,
          'Percentage of tumors with each feature, from GL$^{-}$ to GH$^{-}$.')
VARS = [('LumA', 'Luminal A', E.LUMA), ('ILC', 'lobular', E.ILC), ('Basal', 'Basal-like', PAL['Basal'])]


def separa(ys, gap=5.6):
    """Separa etiquetas (ordenadas de menor a mayor) para que no se pisen."""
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
    if v in ('LumA', 'Basal'):
        s_ = d.pam50_48.dropna()
        return 100 * (s_ == v).mean()
    return 100 * d[v].dropna().astype(bool).mean()


for j, k in enumerate(['TCGA-BRCA', 'SCAN-B', 'METABRIC']):
    x0 = XA + 17.0 + j * 37.0
    d = NEG[k]
    ax = L.ax(x0, YC + 6.5, 13.0, HC - 16.0)
    ax.set_facecolor('none')
    ini, fin = [], []
    for v, nom, col in VARS:
        a, b = pct(d[d.grupo == 'GL-'], v), pct(d[d.grupo == 'GH-'], v)
        ax.plot([0, 1], [a, b], color=col, lw=1.3, marker='o', ms=3.0, mec='white', mew=0.4, solid_capstyle='round')
        ini.append([a, f"{a:.0f}", col])
        fin.append([b, f"{b:.0f}" + (f"  {nom}" if j == 2 else ''), col])
    for lista, x, ha in [(ini, -0.14, 'right'), (fin, 1.14, 'left')]:
        for (y0, txt, col), yl in zip(sorted(lista), separa([f[0] for f in sorted(lista)])):
            ax.text(x, yl, txt, ha=ha, va='center', fontsize=5.8, color=col)
    ax.set_xlim(-0.05, 1.05)
    ax.set_ylim(-2, 68)
    for yv in (0, 20, 40, 60):     # guías de 20 en 20 % (las cifras van en los extremos)
        ax.axhline(yv, color=lienzo.REJILLA, lw=0.35, zorder=0)
    ax.axis('off')
    if j == 0:
        ax.text(-0.05, 60, '60%', fontsize=5.0, color=E.TINTA2, ha='right', va='center')
    ax.text(0, -6.5, 'GL$^{-}$', ha='center', va='top', fontsize=6.3, color=E.GL, weight='bold')
    ax.text(1, -6.5, 'GH$^{-}$', ha='center', va='top', fontsize=6.3, color=E.GH, weight='bold')
    n = d.grupo.value_counts()
    L.t(x0 - 9.0, YC + HC - 5.0, k, fontsize=6.6, weight='bold')
    L.t(x0 - 9.0, YC + HC - 8.4, f"{n['GL-']:,} + {n['GH-']:,} tumors", fontsize=5.8, color=E.TINTA2)

# ── d: pronóstico ───────────────────────────────────────────────────────────────────────────────────────
XD = XA + WCc + 4.0
WD = W - XD
L.letra(XD - 3.5, YC + HC + 1.6, 'd')
L.tarjeta(XD, YC, WD, HC, 'Hazard ratio, GH$^{-}$ vs GL$^{-}$', E.TINTA,
          'Hazard ratio of GH$^{-}$ against GL$^{-}$.')
cs = pd.read_csv(f"{E.RES}/adenda_G_cox_scanb.tsv", sep='\t')
cm = pd.read_csv(f"{CAP}/C7_metabric_cox.tsv", sep='\t')
FIL = [('SCAN-B', 'relapse', cs, 'RFI', 'G1 sin ajustar', 'G2 clínico+biológico'),
       ('SCAN-B', 'death', cs, 'OS', 'G1 sin ajustar', 'G2 clínico+biológico'),
       ('METABRIC', 'relapse', cm, 'RFS', 'sin ajustar', 'clínico + ER, ILC, LumA'),
       ('METABRIC', 'death', cm, 'OS', 'sin ajustar', 'clínico + ER, ILC, LumA')]
ax = L.ax(XD + 18.0, YC + 12.5, WD - 21.0, HC - 19.0)
ax.set_facecolor('none')
for i, (coh, nom, tb, ev, m0, m1) in enumerate(FIL):
    y = len(FIL) - 1 - i
    for dy, mod, fc in [(0.17, m0, 'white'), (-0.17, m1, E.TINTA)]:
        rr = tb[(tb.modelo == mod) & (tb.desenlace == ev)].iloc[0]
        ax.plot([rr.ic_inf, rr.ic_sup], [y + dy, y + dy], color=E.TINTA, lw=0.7)
        ax.scatter(rr.HR_GH, y + dy, s=9, facecolors=fc, edgecolors=E.TINTA, linewidths=0.6, zorder=3)
    ax.text(0.37, y + 0.12, coh, ha='right', va='center', fontsize=5.8, weight='bold')
    ax.text(0.37, y - 0.24, nom, ha='right', va='center', fontsize=5.6, color=E.TINTA2)
ax.axvline(1, color=E.TINTA2, lw=0.6, ls=(0, (2.5, 1.5)))
ax.set_xscale('log')
ax.set_xlim(0.4, 1.6)
ax.set_xticks([0.5, 1, 1.5])
ax.set_xticklabels(['0.5', '1', '1.5'])
ax.minorticks_off()
ax.set_yticks([])
ax.spines['left'].set_visible(False)
ax.set_ylim(-0.6, len(FIL) - 0.4)
ax.set_xlabel("Hazard ratio", labelpad=1)
L.rejilla(ax, 'x')
for yv in (0.5, 1.5, 2.5):
    ax.axhline(yv, color=lienzo.REJILLA, lw=0.5, zorder=0)
L.t(XD + 2.0, YC + 3.2, '○ unadjusted   ● clinical + ER, lobular, Luminal A', fontsize=5.4, color=E.TINTA2)
L.guardar('fig2')
