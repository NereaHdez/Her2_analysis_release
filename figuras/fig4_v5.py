"""Fig. 4. Proteína HER2 por RPPA en TCGA-BRCA.
(a) Dentro de cada categoría de IHC de los HER2-negativos, proteína en la mitad con ARNm bajo y en la mitad alta.
(b) ARNm frente a proteína: HER2-negativos con proteína en el rango de los HER2-positivos (≥ Q1) y su número de copias.
(c) A igual ARNm, los lobulillares tienen menos proteína (modelo lineal con ARNm, ILC y ER).
(d) Predicción de la proteína alta (adenda D2): curvas ROC fuera de pliegue."""
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import mannwhitneyu
from sklearn.metrics import roc_curve

import estilo as E
from lienzo import Lienzo, tinte

E.aplicar()
CAP = f"{E.RES}/capas"
r = pd.read_csv(f"{CAP}/fig_tcga_rppa.csv", index_col=0).dropna(subset=['HER2p'])
pos, neg = r[r.her2pos], r[~r.her2pos].copy()
U = pos.HER2p.quantile(0.25)
neg['alta'] = neg.HER2p >= U
rng = np.random.default_rng(7)
W, H = 174.0, 128.0
L = Lienzo(W, H)
A = L.A
BAJO, ALTO = tinte(E.GL, 0.0), E.GH


def p_txt(p):
    if p < 1e-3:
        m, e = f"{p:.0e}".split('e')
        return f"p = {m} × 10$^{{{int(e)}}}$"
    return f"p = {p:.2f}" if p >= 0.01 else f"p = {p:.3f}"


# ── a: proteína por IHC × ARNm ──────────────────────────────────────────────────────────────────────────
XA, YA, WA, HA = 3.0, 66.0, 84.0, 59.0
L.letra(0.0, H - 0.5, 'a')
L.tarjeta(XA, YA, WA, HA, 'More mRNA, more protein, within each IHC score', E.GH,
          'HER2 protein (RPPA) in the lower and upper half of ERBB2 mRNA\nwithin each IHC score of HER2-negative tumors.')
ax = L.ax(XA + 11.0, YA + 9.0, WA - 30.0, HA - 31.0)
ax.set_facecolor('none')
CATS = ['0', '1+', '2+/ISH−']
for i, c in enumerate(CATS):
    d = neg[neg.ihc_cat == c]
    alto = d.ERBB2 >= d.ERBB2.median()
    for k, (sel, col) in enumerate([(~alto, BAJO), (alto, ALTO)]):
        x = i * 2.6 + k
        y = d.loc[sel, 'HER2p']
        ax.scatter(x + rng.uniform(-0.28, 0.28, len(y)), y, s=2.4, c=col, lw=0, alpha=0.75, zorder=2)
        q1, md, q3 = y.quantile([0.25, 0.5, 0.75])
        ax.plot([x - 0.36, x + 0.36], [md, md], color=E.TINTA, lw=1.1, zorder=3)
        ax.plot([x, x], [q1, q3], color=E.TINTA, lw=0.6, zorder=3)
        ax.text(x, -1.12, ('low', 'high')[k], ha='center', va='center', fontsize=5.2, color=col, weight='bold')
    u = mannwhitneyu(d.loc[alto, 'HER2p'], d.loc[~alto, 'HER2p'])
    rb = 2 * u.statistic / (alto.sum() * (~alto).sum()) - 1
    ax.text(i * 2.6 + 0.5, 2.8, f"r$_b$ = {E.sg(rb)}\n{p_txt(u.pvalue)}", ha='center', va='bottom', fontsize=5.4, linespacing=1.1, clip_on=False)
    ax.text(i * 2.6 + 0.5, -1.55, f"IHC {c}", ha='center', va='top', fontsize=6.0, weight='bold')
    ax.text(i * 2.6 + 0.5, -1.95, f"n = {len(d)}", ha='center', va='top', fontsize=5.4, color=E.TINTA2)
ax.axhline(U, color=E.TINTA2, lw=0.6, ls=(0, (2.5, 1.5)), zorder=1)
ax.text(7.2, U, 'lower quartile\nof HER2-positive', fontsize=5.4, color=E.TINTA2, va='center', ha='left', linespacing=1.0,
        clip_on=False)
ax.set_xlim(-0.6, 7.1)
ax.set_xticks([])
ax.spines['bottom'].set_visible(False)
ax.set_ylim(-1.4, 2.7)
ax.set_ylabel('HER2 protein (RPPA)')

# ── b: ARNm frente a proteína ───────────────────────────────────────────────────────────────────────────
XB = XA + WA + 4.0
WB = W - XB
L.letra(XB - 3.5, H - 0.5, 'b')
n_alta, pct_alta = int(neg.alta.sum()), 100 * neg.alta.mean()
amp = neg.loc[neg.alta, 'gistic'].dropna()
L.tarjeta(XB, YA, WB, HA, 'HER2-negative tumors with HER2-positive protein levels', E.GH,
          f'{n_alta} of {len(neg)} HER2-negative tumors ({pct_alta:.1f}%) reach the lower quartile\nof HER2-positive '
          f'tumors; {100 * (amp < 2).mean():.0f}% of them are not amplified.')
ax = L.ax(XB + 11.0, YA + 14.0, WB - 15.0, HA - 32.0)
ax.set_facecolor('none')
ax.scatter(pos.ERBB2, pos.HER2p, s=2.4, c=E.POS_CLARO, lw=0, alpha=0.7, zorder=1)
for g in ('GL-', 'GH-'):
    d = neg[neg.grupo == g]
    ax.scatter(d.ERBB2, d.HER2p, s=3.0, c=E.GRUPO[g], lw=0, alpha=0.8, zorder=2)
d = neg[neg.alta & (neg.gistic == 2)]
ax.scatter(d.ERBB2, d.HER2p, s=11, facecolors='none', edgecolors=E.CN[2], linewidths=0.6, zorder=3)
ax.axhline(U, color=E.TINTA2, lw=0.6, ls=(0, (2.5, 1.5)), zorder=0)
ax.set_xlabel('ERBB2 mRNA, log$_2$(CPM + 1)')
ax.set_ylabel('HER2 protein (RPPA)')
ax.set_ylim(-1.4, 5.5)
ax.text(0.02, 0.98, 'GL$^{-}$', transform=ax.transAxes, color=E.GL, fontsize=6.0, weight='bold', va='top')
ax.text(0.02, 0.90, 'GH$^{-}$', transform=ax.transAxes, color=E.GH, fontsize=6.0, weight='bold', va='top')
ax.text(0.02, 0.82, 'HER2-positive', transform=ax.transAxes, color=E.TINTA2, fontsize=5.8, va='top')
ax.text(0.02, 0.74, '○ amplified', transform=ax.transAxes, color=E.CN[2], fontsize=5.8, va='top')
for g, xr in [('GL-', XB + WB - 26.0), ('GH-', XB + WB - 2.0)]:
    L.pastilla(xr, YA + 3.4, f"{E.ETIQ[g]} {100 * neg.loc[neg.grupo == g, 'alta'].mean():.0f}% high", E.GRUPO[g])

# ── c: lobulillares ─────────────────────────────────────────────────────────────────────────────────────
YC, HC = 3.0, 59.0
L.letra(0.0, YC + HC + 1.5, 'c')
L.tarjeta(XA, YC, WA, HC, 'Lobular tumors make less protein from the same mRNA', E.ILC,
          'HER2-negative tumors; lines from a linear model of protein on mRNA,\nlobular histology and ER status.')
d = neg.dropna(subset=['ILC', 'ER']).copy()
d['ILC'], d['ER'] = d.ILC.astype(float), d.ER.astype(float)
m = sm.OLS(d.HER2p, sm.add_constant(d[['ERBB2', 'ILC', 'ER']])).fit()
ax = L.ax(XA + 11.0, YC + 14.0, WA - 15.0, HC - 32.0)
ax.set_facecolor('none')
for ilc, col, nom in [(0.0, E.GRIS, 'other'), (1.0, E.ILC, 'lobular')]:
    s = d[d.ILC == ilc]
    ax.scatter(s.ERBB2, s.HER2p, s=3.0, c=col, lw=0, alpha=0.75 if ilc else 0.45, zorder=2 if ilc else 1)
    xx = np.linspace(d.ERBB2.quantile(0.02), d.ERBB2.quantile(0.98), 20)
    yy = m.params.const + m.params.ERBB2 * xx + m.params.ILC * ilc + m.params.ER * d.ER.mean()
    ax.plot(xx, yy, color=col if ilc else E.TINTA2, lw=1.2, zorder=3)
    ax.text(xx[-1] + 0.1, yy[-1] + (-0.15 if ilc else 0.15), nom, color=col if ilc else E.TINTA2, fontsize=5.8, va='center')
ax.set_xlabel('ERBB2 mRNA, log$_2$(CPM + 1)')
ax.set_ylabel('HER2 protein (RPPA)')
ax.set_xlim(d.ERBB2.min() - 0.2, d.ERBB2.max() + 1.2)
ci = m.conf_int().loc['ILC']
L.pastilla(XA + WA - 2.0, YC + 3.4, f"lobular {E.sg(m.params.ILC)} ({E.sg(ci[0])} to {E.sg(ci[1])}), {p_txt(m.pvalues.ILC)}", E.ILC)

# ── d: IHC, ARNm y los dos (adenda D2, criterio secundario) ───────────────────────────────────────────
L.letra(XB - 3.5, YC + HC + 1.5, 'd')
oof = pd.read_csv(f"{CAP}/D2_oof.tsv", sep='\t', index_col=0)
td = pd.read_csv(f"{CAP}/D2_prediccion_proteina.tsv", sep='\t').set_index('modelo')
oof = oof.join(neg[['ihc', 'ERBB2']])
L.tarjeta(XB, YC, WB, HC, 'mRNA finds high protein that IHC misses', E.GH,
          'ROC curves for HER2-negative tumors with HER2-positive protein levels.\nIHC score and ERBB2 mRNA as they are; '
          'both together, out-of-fold\npredictions of a logistic model (10 × 5 cross-validation).')
ax = L.ax(XB + 11.0, YC + 9.0, WB - 36.0, HC - 30.0)
ax.set_facecolor('none')
MOD = [('ihc', 'IHC score', E.GRIS, (0, (2, 1.2))), ('ERBB2', 'ERBB2 mRNA', E.GH, '-'), ('MI+0', 'IHC + mRNA', E.TINTA, (0, (4, 1.5)))]
from sklearn.metrics import roc_auc_score
aucs = {}
for k, nom, col, ls in MOD:
    f, tp, _ = roc_curve(oof.y, oof[k])
    aucs[k] = roc_auc_score(oof.y, oof[k])
    ax.plot(f, tp, color=col, lw=1.0, ls=ls, drawstyle='steps-post' if k != 'ihc' else 'default')
aucs['MI+0'] = td.loc['MI+0', 'auc_rep_media']          # media de las 10 repeticiones
ax.plot([0, 1], [0, 1], color=E.GRIS_CLARO, lw=0.6)
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.set_xticks([0, 0.5, 1])
ax.set_yticks([0, 0.5, 1])
ax.set_xlabel('1 − specificity')
ax.set_ylabel('Sensitivity')
for i, (k, nom, col, ls) in enumerate(MOD):
    yy = YC + HC - 24.0 - i * 6.2
    L.t(XB + WB - 23.0, yy, nom, fontsize=5.8, color=col, weight='bold')
    L.t(XB + WB - 23.0, yy - 2.7, f"AUC {aucs[k]:.2f}", fontsize=5.6, color=E.TINTA2)
L.guardar('fig4_v5')
