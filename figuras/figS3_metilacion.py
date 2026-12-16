"""Fig. S3 (Online Resource 1). Metilación 450K de ERBB2 en TCGA-BRCA, sonda a sonda.
(a) Diferencia de β mediano (GH− menos GL−) a lo largo del gen; relleno = q < 0,05; banda = promotor (TSS −1.500 a +500 pb).
(b) β medio del promotor frente al ARNm en los HER2-negativos."""
import json

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import estilo as E
from lienzo import Lienzo
import lienzo
lienzo.SOBRIO = True

E.aplicar()
CAP = f"{E.RES}/capas"
DAT = f"{E.RES}/../datos/capas"
METIL = "#7B6BA8"
TSS = 39687914
fp = pd.read_csv(f"{CAP}/C3_sondas_tcga.tsv", sep='\t')
fp['d'] = fp['beta_GH-'] - fp['beta_GL-']
fp['kb'] = (fp.pos - TSS) / 1000
son = pd.read_csv(f"{DAT}/tcga_metilacion_sondas.csv", index_col=0)
met = pd.read_csv(f"{DAT}/tcga_metilacion_erbb2.csv", index_col=0)
met = met[met.index.str[13:15] == '01'].sort_index()
met.index = met.index.str[:12]
met = met[~met.index.duplicated()]
prom = son[(son.chromstart >= TSS - 1500) & (son.chromstart <= TSS + 500)].index
t = pd.read_csv(f"{E.RES}/fig_tcga.csv", index_col=0)
dn = t[~t.her2pos].join(met[prom].mean(axis=1).rename('b'), how='inner')

W, H = 174.0, 62.0
L = Lienzo(W, H)
L.letra(0.0, H - 0.5, 'a')
L.tarjeta(3.0, 3.0, 108.0, H - 6.0, 'ERBB2 450K probes, GH$^{-}$ minus GL$^{-}$', E.TINTA,
          'Difference in median β (GH$^{-}$ minus GL$^{-}$) for each of the 50 probes. Filled: FDR < 0.05.\nShaded: promoter (1.5 kb upstream to 0.5 kb downstream of the transcription start).')
ax = L.ax(16.0, 12.0, 90.0, H - 22.0)
ax.set_facecolor('none')
ax.axvspan(-1.5, 0.5, color=METIL, alpha=0.12, lw=0)
ax.axhline(0, color=E.TINTA2, lw=0.6)
ax.text(-0.5, 1.0, 'promoter', transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=5.4, color=METIL)
ax.text(1.0, 1.0, 'filled: FDR < 0.05', transform=ax.transAxes, ha='right', va='top', fontsize=5.4, color=E.TINTA2)
sig = fp.q_BH < 0.05
ax.scatter(fp.kb[~sig], fp.d[~sig], s=9, facecolors='white', edgecolors=METIL, linewidths=0.6, zorder=3)
ax.scatter(fp.kb[sig], fp.d[sig], s=9, c=METIL, lw=0, zorder=3)
ax.set_xlabel('Position relative to the transcription start (kb)')
ax.set_ylabel('Δ median β')
L.rejilla(ax, 'y')
L.letra(114.0, H - 0.5, 'b')
L.tarjeta(117.0, 3.0, W - 117.0, H - 6.0, 'Promoter β and ERBB2 mRNA', E.TINTA,
          f'HER2-negative tumors (n = {len(dn)}).')
ax = L.ax(129.0, 12.0, W - 135.0, H - 22.0)
ax.set_facecolor('none')
for g in ('GL-', 'GH-'):
    s = dn[dn.grupo == g]
    ax.scatter(s.ERBB2, s.b, s=3, c=E.GRUPO[g], lw=0, alpha=0.8)
r = spearmanr(dn.ERBB2, dn.b)
ax.text(0.98, 0.97, f"ρ = {E.sg(r.correlation)}\nn = {len(dn)}", transform=ax.transAxes, ha='right', va='top', fontsize=5.8)
ax.set_xlabel('ERBB2 mRNA, log$_2$(CPM + 1)')
ax.set_ylabel('Promoter β')
L.rejilla(ax, 'y')
L.guardar('figS3_metilacion')
