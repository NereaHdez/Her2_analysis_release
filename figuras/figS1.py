"""Fig. S1. Detalle de los modelos y sensibilidad al umbral.
(a) OR de ser GH− (frente a GL−) en los HER2-negativos, sin y con Luminal A, con el PAM50 de 48 genes y el oficial.
(b) Diferencia GH− − GL− (puntos porcentuales) al mover el umbral entre los percentiles 25 y 75."""
import numpy as np
import pandas as pd

import estilo as E
from lienzo import Lienzo
import lienzo
lienzo.SOBRIO = True

E.aplicar()
reg = pd.read_csv(f"{E.RES}/regresiones.tsv", sep='\t', index_col=0)
sen = pd.read_csv(f"{E.RES}/sensibilidad_umbral.tsv", sep='\t')

W, H = 174.0, 136.0
L = Lienzo(W, H)
A = L.A

# ── a: forest ───────────────────────────────────────────────────────────────────────────────────────────
VARS = [('ILC', 'lobular', E.ILC), ('ER', 'ER-positive', E.POS), ('ihc', 'IHC score (0, 1+, 2+)', E.IHC[3]),
        ('LumA', 'Luminal A', E.LUMA)]
VERS = [('48', '48-gene PAM50'), ('oficial', 'official PAM50')]
filas = []                      # (y, var, versión)
y = 0.0
for v, _, _ in VARS:
    for k, _ in VERS:
        filas.append((y, v, k))
        y += 1.0
    y += 0.55
YMAX = y - 0.55

YA, HA = 64.0, 69.0
L.letra(0.0, H - 0.5, 'a')
L.tarjeta(3.0, YA, W - 3.0, HA, 'Odds ratio for GH$^{-}$, without and with Luminal A', E.TINTA,
          'Logistic models of HER2-negative tumors (GH$^{-}$ against GL$^{-}$). Open circles: model without Luminal A.'
          ' Filled circles: model with Luminal A.\nEach row uses the same tumors in both models.')
AX_Y, AX_H = YA + 9.0, HA - 22.0


def fila_mm(yy):
    return AX_Y + AX_H * (1 - (yy + 0.6) / (YMAX + 1.2))


for j, (coh, nombre, x0) in enumerate([('TCGA', 'TCGA-BRCA', 50.0), ('SCAN-B', 'SCAN-B', 113.0)]):
    ax = L.ax(x0, AX_Y, 43.0, AX_H)
    ax.set_facecolor('none')
    ax.set_xscale('log')
    ax.axvline(1, color=E.TINTA2, lw=0.6, ls=(0, (2.5, 1.5)))
    d = reg[reg.cohorte == coh]
    for yy, v, k in filas:
        col = dict((a, c) for a, _, c in VARS)[v]
        m1 = d[d.modelo.str.contains(f'mismos que M2 {k}')]
        m2 = d[d.modelo.str.startswith(f'M2 + LumA {k}')]
        var2 = f'LumA_{k}' if v == 'LumA' else v
        if v != 'LumA' and v not in m1.index:
            ax.text(2.0, yy, 'not available', fontsize=5.6, color=E.TINTA2, ha='center', va='center',
                    )
            continue
        vals = []
        for mm, dy, fc in ([(m1, -0.17, 'white')] if v != 'LumA' else []) + [(m2, 0.17, col)]:
            r = mm.loc[var2]
            ax.plot([r.ic_inf, r.ic_sup], [yy + dy, yy + dy], color=col, lw=0.8, solid_capstyle='butt')
            ax.plot(r.OR, yy + dy, 'o', ms=3.3, mfc=fc, mec=col, mew=0.8, zorder=3)
            vals.append(f"{r.OR:.2f}")
        ax.text(9.6, yy, ' → '.join(vals), fontsize=5.6, color=col, ha='left', va='center', clip_on=False)
    ax.set_ylim(YMAX + 0.6, -0.6)
    ax.set_xlim(0.5, 8.6)
    ax.set_xticks([0.5, 1, 2, 4, 8])
    ax.set_xticklabels(['0.5', '1', '2', '4', '8'])
    ax.minorticks_off()
    ax.set_yticks([])
    ax.spines['left'].set_visible(False)
    ax.set_xlabel('Odds ratio for GH$^{-}$ (log scale)')
    L.rejilla(ax, 'x')
    L.t(x0, AX_Y + AX_H + 4.2, nombre, fontsize=6.6, weight='bold')
for (yy, v, k) in filas:
    nom, col = [(n, c) for a, n, c in VARS if a == v][0]
    vers = dict(VERS)[k]
    if k == '48':
        L.t(8.0, fila_mm(yy) + 0.2, nom, fontsize=6.2, weight='bold', color=col, va='center')
    L.t(46.0, fila_mm(yy), vers, fontsize=5.8, color=E.TINTA2, ha='right', va='center')

# ── b: sensibilidad al umbral ───────────────────────────────────────────────────────────────────────────
YB, HB = 3.0, 56.0
L.letra(0.0, YB + HB + 1.6, 'b')
L.tarjeta(3.0, YB, W - 3.0, HB, 'GH$^{-}$ minus GL$^{-}$ (percentage points) by threshold', E.TINTA,
          'Difference between GH$^{-}$ and GL$^{-}$ (percentage points) with the threshold at different percentiles of ERBB2 mRNA.\n'
          'Solid lines: percentiles of HER2-negative tumors. Dashed lines: percentiles of the whole cohort. Open markers: p ≥ 0.05.')
SV = [('LumA_48', 'Luminal A', E.LUMA), ('ILC', 'lobular', E.ILC), ('TNBC', 'triple-negative', E.PAM50['Basal'])]
Q = [25, 33, 50, 67, 75]
for j, (coh, nombre, x0) in enumerate([('TCGA-BRCA', 'TCGA-BRCA', 16.0), ('SCAN-B (GSE202203)', 'SCAN-B', 96.0)]):
    ax = L.ax(x0, YB + 9.0, 52.0, HB - 23.0)
    ax.set_facecolor('none')
    ax.axhline(0, color=E.TINTA2, lw=0.5)
    for v, nom, col in SV:
        for ref, ls in [('HER2-neg', '-'), ('toda', (0, (2.2, 1.4)))]:
            dif, ps = [], []
            for q in Q:
                r = sen[(sen.cohorte == f'{coh} {ref} P{q}') & (sen.variable == v)].iloc[0]
                dif.append(r['GH-_%'] - r['GL-_%'])
                ps.append(r.p_chi2)
            ax.plot(Q, dif, color=col, lw=0.9, ls=ls, zorder=2)
            for q, dd, p in zip(Q, dif, ps):
                ax.plot(q, dd, 'o', ms=2.6, mfc=col if p < 0.05 else 'white', mec=col, mew=0.7, zorder=3)
        if j == 1:
            ax.text(77.5, dif[-1], nom, fontsize=5.8, color=col, va='center', ha='left')
    ax.set_xlim(22, 78)
    ax.set_xticks(Q)
    ax.set_xticklabels([f"P{q}" for q in Q])
    ax.set_ylim(-45, 45)
    ax.set_yticks([-40, -20, 0, 20, 40])
    ax.set_yticklabels(['−40', '−20', '0', '+20', '+40'])
    ax.set_xlabel('Threshold (percentile of ERBB2 mRNA)')
    L.rejilla(ax, 'y')
    if j == 0:
        ax.set_ylabel('GH$^{-}$ minus GL$^{-}$ (points)')
    ax.axvline(50, color=E.GRIS_CLARO, lw=0.5, zorder=0)
    L.t(x0, YB + HB - 10.0, nombre, fontsize=6.6, weight='bold')
L.t(8.0, YA + HA - 1.0, '○ without Luminal A   ● with Luminal A (same tumors in both models)', fontsize=5.4, color=E.TINTA2)
L.t(8.0, YB + HB - 4.6, 'Solid: percentiles of HER2-negative tumors. Dashed: percentiles of the whole cohort. Open: p ≥ 0.05.',
    fontsize=5.4, color=E.TINTA2)
L.guardar('figS1')
