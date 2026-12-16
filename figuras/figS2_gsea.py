"""Fig. S2 (Online Resource 1). GSEA preordenada con los 50 conjuntos Hallmark, en los cuatro contrastes:
GH− frente a GL− (TCGA, TCGA sin el amplicón 17q12, SCAN-B) y GH− frente a GH+ (TCGA). NES; relleno = FDR < 0,05.
Ordenados por el NES de TCGA GH− frente a GL−. Datos: reanalisis/resultados/capas/C1_gsea_*.tsv."""
import numpy as np
import pandas as pd

import estilo as E
from lienzo import Lienzo
import lienzo
lienzo.SOBRIO = True

E.aplicar()
CAP = f"{E.RES}/capas"
CON = [('TCGA-BRCA\nGH$^{-}$ vs GL$^{-}$', 'C1_gsea_tcga_GHneg_vs_GLneg.tsv', E.GL),
       ('TCGA-BRCA, without\n17q12 amplicon genes', 'C1_gsea_tcga_GHneg_vs_GLneg_sin_amplicon.tsv', E.GL),
       ('SCAN-B\nGH$^{-}$ vs GL$^{-}$', 'C1_gsea_scanb_GHneg_vs_GLneg.tsv', E.GL),
       ('TCGA-BRCA\nGH$^{-}$ vs GH$^{+}$', 'C1_gsea_tcga_GHneg_vs_GHpos.tsv', E.POS)]
tabs = [pd.read_csv(f"{CAP}/{f}", sep='\t').set_index('Term') for _, f, _ in CON]
orden = list(tabs[0].NES.sort_values().index)          # de abajo (más alto en GL−) a arriba (más alto en GH−)
N = len(orden)

ARREGLOS = {'Epithelial Mesenchymal Transition': 'EMT', 'Pperoxisome': 'Peroxisome',
            'heme Metabolism': 'Heme Metabolism'}


def etiqueta(s_):
    """Nombre legible del conjunto (la librería de Enrichr trae erratas)."""
    s_ = ' '.join(s_.split())
    return ARREGLOS.get(s_, s_)


W, H = 174.0, 168.0
L = Lienzo(W, H)
X0, Y0, DX, AW = 52.0, 12.0, 30.5, 26.0
AH = H - Y0 - 16.0
for j, ((nom, _, cneg), tb) in enumerate(zip(CON, tabs)):
    ax = L.ax(X0 + j * DX, Y0, AW, AH)
    tb = tb.reindex(orden)
    y = np.arange(N)
    sig = tb['FDR q-val'] < 0.05
    col = np.where(tb.NES > 0, E.GH, cneg)
    ax.hlines(y, 0, tb.NES, color=[c for c in col], lw=0.6, alpha=0.55, zorder=2)
    ax.scatter(tb.NES[sig], y[sig], s=7, c=col[sig], lw=0, zorder=3)
    ax.scatter(tb.NES[~sig], y[~sig], s=7, facecolors='white', edgecolors=col[~sig], linewidths=0.5, zorder=3)
    ax.axvline(0, color=E.TINTA2, lw=0.5)
    ax.set_xlim(-3.2, 3.2)
    ax.set_xticks([-2, 0, 2])
    ax.set_xticklabels(['−2', '0', '+2'])
    ax.set_ylim(-0.7, N - 0.3)
    ax.set_yticks(y)
    ax.set_yticklabels([etiqueta(s_) for s_ in orden] if j == 0 else [], fontsize=5.0)
    ax.tick_params(axis='y', length=0)
    if j:
        ax.spines['left'].set_visible(False)
    L.rejilla(ax, 'x')
    for yy in range(0, N, 5):          # una guía cada cinco filas, para seguir la fila con la vista
        ax.axhline(yy - 0.5, color=lienzo.REJILLA, lw=0.35, zorder=0)
    ax.set_xlabel('NES', labelpad=1)
    ax.text(0.5, 1.01, nom, transform=ax.transAxes, ha='center', va='bottom', fontsize=5.8, linespacing=1.05)
L.t(1.0, H - 1.0, 'Hallmark gene sets, preranked GSEA', fontsize=6.5, weight='bold')
L.t(1.0, H - 4.4, 'Filled: FDR < 0.05. Brown: higher in GH$^{-}$; orange: higher in GL$^{-}$; gray: higher in GH$^{+}$.',
    fontsize=5.4, color=E.TINTA2)
L.guardar('figS2_gsea')
