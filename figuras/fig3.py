"""Fig. 3. De dónde viene el ARNm alto de ERBB2 en los HER2-negativos.
(a) GSEA preordenada Hallmark: GH− frente a GL− (TCGA, SCAN-B) y GH− frente a GH+ (TCGA).
(b) Descomposición de la varianza del ARNm (adenda D1): parte única del número de copias, de la metilación y del
    programa luminal, y parte compartida, en las tres cohortes.
(c) Correlación de ESR1, FOXA1 y GATA3 con ERBB2: simple (hueco) y parcial (relleno).
(d) Número de copias de ERBB2 (GISTIC) por grupo en TCGA y METABRIC."""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

import estilo as E
from lienzo import Lienzo, tinte
import lienzo
lienzo.SOBRIO = True

E.aplicar()
CAP = f"{E.RES}/capas"
W, H = 174.0, 128.0
L = Lienzo(W, H)
A = L.A
METIL = "#7B6BA8"             # metilación (no se usa en otro concepto)
COMP = E.GRIS_CLARO           # varianza compartida
CNC = E.CN[1]                 # número de copias (ganancia)

# ── a: GSEA ─────────────────────────────────────────────────────────────────────────────────────────────
XA, YA, WA, HA = 3.0, 62.0, 92.0, 63.0
L.letra(0.0, H - 0.5, 'a')
L.tarjeta(XA, YA, WA, HA, 'Hallmark gene sets, preranked GSEA', E.TINTA,
          'Hallmark gene sets, preranked GSEA. Dot size: −log$_{10}$ FDR; color: the group\nwhere the set is higher.')
G = {'TCGA\nGH$^{-}$ vs GL$^{-}$': ('C1_gsea_tcga_GHneg_vs_GLneg.tsv', E.GL),
     'SCAN-B\nGH$^{-}$ vs GL$^{-}$': ('C1_gsea_scanb_GHneg_vs_GLneg.tsv', E.GL),
     'TCGA\nGH$^{-}$ vs GH$^{+}$': ('C1_gsea_tcga_GHneg_vs_GHpos.tsv', E.POS)}
tabs = {k: pd.read_csv(f"{CAP}/{f}", sep='\t').set_index('Term') for k, (f, _) in G.items()}
# conjuntos: los 6 de mayor |NES| con FDR < 0,05 en cada contraste, sin repetir
sel = []
for k, tb in tabs.items():
    s = tb[tb['FDR q-val'] < 0.05]
    for term in list(s.sort_values('NES', ascending=False).index[:3]) + list(s.sort_values('NES').index[:3]):
        if term not in sel:
            sel.append(term)
nes1 = tabs[list(tabs)[0]].reindex(sel).NES.fillna(0)
sel = list(nes1.sort_values().index)            # de abajo (más alto en GL−) a arriba (más alto en GH−)
ax = L.ax(XA + 42.0, YA + 4.0, WA - 47.0, HA - 22.0)
ax.set_facecolor('none')
for j, (k, (f, cneg)) in enumerate(G.items()):
    tb = tabs[k].reindex(sel)
    for i, term in enumerate(sel):
        nes, q = tb.loc[term, 'NES'], tb.loc[term, 'FDR q-val']
        if np.isnan(nes):
            continue
        tam = 4 + 26 * min(-np.log10(max(q, 1e-3)), 3) / 3
        col = E.GH if nes > 0 else cneg
        ax.scatter(j, i, s=tam, c=col if q < 0.05 else 'white', edgecolors=col, linewidths=0.6, zorder=3)
    ax.text(j, len(sel) - 0.2, k, ha='center', va='bottom', fontsize=5.8, linespacing=1.0)
ax.set_yticks(range(len(sel)))
ax.set_yticklabels([s_.replace('Epithelial Mesenchymal Transition', 'EMT').replace('Interferon', 'IFN')
                    .replace(' Response', ' resp.') for s_ in sel], fontsize=5.8)
ax.set_xticks([])
ax.set_xlim(-0.5, 2.5)
ax.set_ylim(-0.7, len(sel) - 0.3)
for sp in ('left', 'bottom'):
    ax.spines[sp].set_visible(False)
ax.tick_params(axis='y', length=0)
for i in range(len(sel)):
    ax.axhline(i, color=lienzo.REJILLA, lw=0.35, zorder=0)
for xv in (0.5, 1.5):
    ax.axvline(xv, color=lienzo.REJILLA, lw=0.5, zorder=0)
L.t(XA + 1.8, YA + HA - 1.0, 'Color: group in which the set is higher.\nDot size: −log$_{10}$ FDR. Open: FDR ≥ 0.05.', fontsize=5.4, color=E.TINTA2, linespacing=1.2)

# ── b: varianza ─────────────────────────────────────────────────────────────────────────────────────────
XB, WB = XA + WA + 4.0, W - (XA + WA + 4.0)
L.letra(XB - 3.5, H - 0.5, 'b')
L.tarjeta(XB, YA, WB, HA, 'Variance of ERBB2 mRNA explained (R$^2$)', E.TINTA,
          'Variance of ERBB2 mRNA in HER2-negative tumors\nexplained by each block of variables (R$^2$).')
v = pd.read_csv(f"{CAP}/D1_varianza.tsv", sep='\t')
FIL = [('TCGA', 'TCGA-BRCA'), ('METABRIC con RRBS', 'METABRIC'), ('SCAN-B (solo luminal)', 'SCAN-B')]
BLO = [('copias', 'copy number', CNC), ('metilacion', 'methylation', METIL), ('luminal', 'luminal (ESR1, FOXA1, GATA3)', E.LUMA)]
ax = L.ax(XB + 15.0, YA + 14.0, WB - 20.0, HA - 24.0)
ax.set_facecolor('none')
for i, (coh, nom) in enumerate(FIL):
    d = v[v.cohorte == coh].set_index('bloque')
    y = len(FIL) - 1 - i
    x = 0.0
    for b, _, col in BLO:
        if b in d.index:
            w = d.loc[b, 'unico']
            ax.barh(y, w, left=x, height=0.62, color=col, lw=0)
            x += w
    tot = d.R2_total.iloc[0]
    ax.barh(y, tot - x, left=x, height=0.62, color=COMP, lw=0)
    ax.text(tot + 0.01, y, f"{tot:.2f}", va='center', fontsize=5.8)
    ax.text(-0.012, y + 0.05, nom, ha='right', va='center', fontsize=6.0, weight='bold')
    ax.text(-0.012, y - 0.33, f"n = {int(d.n.iloc[0]):,}", ha='right', va='center', fontsize=5.4, color=E.TINTA2)
ax.set_xlim(0, 0.45)
ax.set_xticks([0, 0.1, 0.2, 0.3, 0.4])
ax.set_yticks([])
ax.spines['left'].set_visible(False)
ax.set_xlabel('R$^2$')
L.rejilla(ax, 'x')
ax.set_ylim(-0.6, len(FIL) - 0.4)
yl = YA + 3.4
x = XB + 2.0
for _, nom, col in BLO + [(None, 'shared', COMP)]:
    A.add_patch(Rectangle((x, yl - 1.1), 2.4, 2.4, fc=col, ec='none'))
    L.t(x + 3.2, yl + 0.1, nom.split(' (')[0], fontsize=5.6, va='center')
    x += 4.4 + 1.05 * len(nom.split(' (')[0])

# ── c: correlaciones parciales ──────────────────────────────────────────────────────────────────────────
YC, HCc = 3.0, 55.0
XC, WCc = 3.0, 92.0
L.letra(0.0, YC + HCc + 1.5, 'c')
L.tarjeta(XC, YC, WCc, HCc, 'Correlation with ERBB2 mRNA', E.TINTA,
          'Correlation with ERBB2 mRNA alone (open) and adjusted for the other two genes\nand, where available, copy number (filled). HER2-negative tumors.')
pc = pd.read_csv(f"{CAP}/D1_parciales.tsv", sep='\t')
COH = [('TCGA', 'o'), ('METABRIC', 's'), ('SCAN-B', '^')]
GEN = ['ESR1', 'FOXA1', 'GATA3']
ax = L.ax(XC + 16.0, YC + 10.0, WCc - 22.0, HCc - 19.0)
ax.set_facecolor('none')
for gi, g in enumerate(GEN):
    for ci, (coh, mk) in enumerate(COH):
        r = pc[(pc.cohorte == coh) & (pc.gen == g)].iloc[0]
        y = len(GEN) - 1 - gi + (1 - ci) * 0.24
        ax.annotate('', xy=(r.r_parcial, y), xytext=(r.r_simple, y),
                    arrowprops=dict(arrowstyle='-|>,head_length=0.25,head_width=0.12', color=tinte(E.LUMA, 0.45), lw=0.6, shrinkA=2, shrinkB=2.5))
        ax.scatter(r.r_simple, y, marker=mk, s=11, facecolors='white', edgecolors=E.LUMA, linewidths=0.6, zorder=3)
        ax.scatter(r.r_parcial, y, marker=mk, s=11, c=E.LUMA, lw=0, zorder=3)
    ax.text(-0.27, len(GEN) - 1 - gi, g, ha='right', va='center', fontsize=6.4, weight='bold', style='italic')
ax.axvline(0, color=E.TINTA2, lw=0.6)
ax.set_xlim(-0.25, 0.48)
ax.set_xticks([-0.2, 0, 0.2, 0.4])
ax.set_xticklabels([E.sg(x_, 1) if x_ else '0' for x_ in [-0.2, 0, 0.2, 0.4]])
ax.set_yticks([])
ax.spines['left'].set_visible(False)
ax.set_ylim(-0.5, len(GEN) - 0.5)
ax.set_xlabel('Correlation with ERBB2 mRNA')
L.rejilla(ax, 'x')
for yv in (0.5, 1.5):
    ax.axhline(yv, color=lienzo.REJILLA, lw=0.5, zorder=0)
hs = [Line2D([], [], marker='o', ls='', mfc='white', mec=E.TINTA2, ms=3.2, label='alone'),
      Line2D([], [], marker='o', ls='', color=E.TINTA2, ms=3.2, label='partial')] + [Line2D([], [], marker=mk, ls='', color=E.TINTA2, ms=3.2, label=coh.replace('TCGA', 'TCGA-BRCA')) for coh, mk in COH]
ax.legend(handles=hs, loc='lower right', bbox_to_anchor=(1.0, 1.0), ncol=5, fontsize=5.4, handletextpad=0.2, columnspacing=0.9)

# ── d: número de copias ─────────────────────────────────────────────────────────────────────────────────
XD = XC + WCc + 4.0
WD = W - XD
L.letra(XD - 3.5, YC + HCc + 1.5, 'd')
L.tarjeta(XD, YC, WD, HCc, 'ERBB2 copy number (GISTIC)', E.TINTA,
          'ERBB2 copy number (GISTIC) in each group.')
t = pd.read_csv(f"{E.RES}/fig_tcga.csv", index_col=0)
mb = pd.read_csv(f"{CAP}/fig_metabric.csv", index_col=0)
ax = L.ax(XD + 9.0, YC + 12.0, WD - 13.0, HCc - 22.0)
ax.set_facecolor('none')
x = 0
for coh, d, col in [('TCGA-BRCA', t, 'gistic'), ('METABRIC', mb, 'cna')]:
    xs = []
    for g in ['GL-', 'GH-', 'GH+']:
        s = d.loc[d.grupo == g, col].dropna()
        abajo = 0
        for k in (-1, 0, 1, 2):
            p = 100 * (s == k).mean()
            ax.bar(x, p, bottom=abajo, width=0.78, color=E.CN[k], lw=0)
            if k in (1, 2) and p >= 6:
                ax.text(x, abajo + p / 2, f"{p:.0f}", ha='center', va='center', fontsize=5.4,
                        color='white' if k == 2 else E.TINTA)
            abajo += p
        ax.text(x, -4, E.ETIQ[g], ha='center', va='top', fontsize=5.8, color=E.GRUPO[g] if g != 'GH+' else E.TINTA2)
        xs.append(x)
        x += 1
    ax.text(np.mean(xs), 104, coh, ha='center', va='bottom', fontsize=5.8, weight='bold')
    x += 0.6
ax.set_xlim(-0.6, x - 0.9)
ax.set_ylim(0, 100)
ax.set_yticks([0, 50, 100])
ax.set_ylabel('Tumors (%)')
L.rejilla(ax, 'y')
ax.set_xticks([])
ax.spines['bottom'].set_visible(False)
x = XD + 2.0
for k, nom in [(-1, 'loss'), (0, 'neutral'), (1, 'gain'), (2, 'amplification')]:
    A.add_patch(Rectangle((x, YC + 2.3), 2.4, 2.4, fc=E.CN[k], ec='none'))
    L.t(x + 3.2, YC + 3.5, nom, fontsize=5.6, va='center')
    x += 4.6 + 1.05 * len(nom)
L.guardar('fig3')
