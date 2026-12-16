"""Fig. S5 (Online Resource 1). Pronóstico de GH− frente a GL− en los HER2-negativos de SCAN-B.
(a) Kaplan-Meier del intervalo libre de recaída (corte cuando queda < 10 % del grupo en riesgo).
(b) «Escalera»: HR de GH− para recaída (RFI) y supervivencia global (OS) según se ajusta por la clínica y la biología."""
import numpy as np
import pandas as pd
from statsmodels.duration.survfunc import SurvfuncRight

import estilo as E
from lienzo import Lienzo
import lienzo
lienzo.SOBRIO = True

E.aplicar()
S = pd.read_csv(f"{E.RES}/adenda_scanb_superv.csv", index_col=0)
C = pd.read_csv(f"{E.RES}/adenda_G_cox_scanb.tsv", sep='\t')
T = pd.read_csv(f"{E.RES}/adenda_G_cox_tcga.tsv", sep='\t').iloc[0]

W, H = 174.0, 76.0
L = Lienzo(W, H)
A = L.A


def ic(r):
    return f"{r.HR_GH:.2f} ({r.ic_inf:.2f}–{r.ic_sup:.2f})"


# ── a: Kaplan-Meier de la recaída ───────────────────────────────────────────────────────────────────────
XA, WA = 3.0, 80.0
L.letra(0.0, H - 0.5, 'a')
L.tarjeta(XA, 3.0, WA, H - 6.0, 'Relapse-free interval, SCAN-B', E.TINTA,
          'Relapse-free interval in HER2-negative tumors (SCAN-B).\nShaded bands are 95% confidence intervals.')
ax = L.ax(XA + 12.0, 16.0, WA - 22.0, H - 26.0)
ax.set_facecolor('none')
for g in ('GL-', 'GH-'):
    d = S[S.grupo == g].dropna(subset=['RFI_t', 'RFI'])
    sf = SurvfuncRight(d.RFI_t / 365.25, d.RFI)
    ok = sf.n_risk >= 0.10 * len(d)
    x = np.r_[0, sf.surv_times[ok]]
    y = np.r_[1, sf.surv_prob[ok]]
    se = np.r_[0, sf.surv_prob_se[ok]]
    ax.fill_between(x, 100 * (y - 1.96 * se), 100 * np.minimum(1, y + 1.96 * se), step='post', color=E.GRUPO[g], alpha=0.18, lw=0)
    ax.step(x, 100 * y, where='post', color=E.GRUPO[g], lw=1.1)
    ax.text(x[-1] + 0.12, 100 * y[-1] + 0.5, f"{E.ETIQ[g]}", color=E.GRUPO[g], fontsize=6.6, weight='bold', va='center')
    ax.text(x[-1] + 0.12, 100 * y[-1] - 1.1, f"{int(d.RFI.sum())} relapses\nin {len(d):,}",
            color=E.GRUPO[g], fontsize=5.6, va='center', linespacing=1.0)
ax.set_xlim(0, 7.4)
ax.set_xticks([0, 2, 4, 6])
ax.set_ylim(84, 100.5)
ax.set_yticks([85, 90, 95, 100])
ax.set_xlabel('Years from diagnosis')
ax.set_ylabel('Free of relapse (%)')
L.rejilla(ax, 'y')
r = C[(C.modelo == 'G1 sin ajustar') & (C.desenlace == 'RFI')].iloc[0]
L.pastilla(XA + WA - 1.8, 7.0, f"unadjusted HR {ic(r)}", E.GH)
L.t(XA + 1.8, 7.0, 'Bands: 95% confidence intervals.', fontsize=5.4, color=E.TINTA2, va='center')

# ── b: escalera de HR ───────────────────────────────────────────────────────────────────────────────────
XB = XA + WA + 6.0
WB = W - XB
L.letra(XB - 4.5, H - 0.5, 'b')
L.tarjeta(XB, 3.0, WB, H - 6.0, 'Hazard ratio, GH$^{-}$ vs GL$^{-}$ (SCAN-B)', E.TINTA,
          'Hazard ratio of GH$^{-}$ against GL$^{-}$ (Cox models, SCAN-B).\nValues below 1 mean fewer events in GH$^{-}$.')
FILAS = [('G1 sin ajustar', 'unadjusted'), ('G1 clínico', '+ age, size, nodes, grade'),
         ('G2 clínico+biológico', '+ ER, lobular, Luminal A'), ('G3 ER+ clínico+biológico', 'same, ER-positive only')]
BY, BH = 24.0, H - 36.0           # caja de los ejes de b (los nombres de fila se colocan con ella)
ax = L.ax(XB + 34.0, BY, WB - 38.0, BH)
ax.set_facecolor('none')
ax.set_xscale('log')
ax.axvline(1, color=E.TINTA2, lw=0.6, ls=(0, (2.5, 1.5)))
for k, (des, mk, mfc, dy) in enumerate([('RFI', 'o', E.GH, -0.16), ('OS', 's', 'white', 0.16)]):
    xs, ys = [], []
    for i, (m, _) in enumerate(FILAS):
        r = C[(C.modelo == m) & (C.desenlace == des)].iloc[0]
        y = i + dy
        ax.plot([r.ic_inf, r.ic_sup], [y, y], color=E.GH, lw=0.8, alpha=0.55 if des == 'OS' else 0.9, solid_capstyle='butt')
        ax.plot(r.HR_GH, y, marker=mk, ms=3.6 if mk == 'o' else 3.2, mfc=mfc, mec=E.GH, mew=0.8, ls='none', zorder=3)
        xs.append(r.HR_GH)
        ys.append(y)
ax.set_ylim(len(FILAS) - 0.45, -0.75)
ax.set_xlim(0.38, 1.7)
ax.set_xticks([0.5, 0.75, 1, 1.5])
ax.set_xticklabels(['0.5', '0.75', '1', '1.5'])
ax.minorticks_off()
ax.set_yticks([])
ax.spines['left'].set_visible(False)
ax.set_xlabel('Hazard ratio (log scale)')
L.rejilla(ax, 'x')
ax.text(1.0, -0.72, 'no difference', fontsize=5.6, color=E.TINTA2, ha='center', va='bottom')
for i, (_, nom) in enumerate(FILAS):
    yy = BY + BH * (len(FILAS) - 0.45 - i) / (len(FILAS) - 0.45 + 0.75)
    L.t(XB + 33.0, yy, nom, fontsize=5.9, ha='right', va='center', weight='bold' if i == 0 else 'normal')
# leyenda de las dos medidas
xl, yl = XB + 2.5, 11.5
L.A.plot([xl + 1.0], [yl], marker='o', ms=3.6, mfc=E.GH, mec=E.GH, mew=0.8)
L.t(xl + 2.8, yl, 'relapse-free interval', fontsize=5.8, va='center')
L.A.plot([xl + 1.0], [yl - 4.0], marker='s', ms=3.2, mfc='white', mec=E.GH, mew=0.8)
L.t(xl + 2.8, yl - 4.0, 'overall survival', fontsize=5.8, va='center')
L.t(XB + WB - 1.8, yl - 2.0, 'TCGA-BRCA, progression-free interval:\n'
    f"unadjusted HR {T.HR_GH:.2f} ({T.ic_inf:.2f}–{T.ic_sup:.2f}), {int(T.eventos)} events",
    fontsize=5.6, color=E.TINTA2, ha='right', va='center', linespacing=1.3)
L.guardar('figS5_pronostico')
