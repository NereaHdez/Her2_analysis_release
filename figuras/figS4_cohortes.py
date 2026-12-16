"""Fig. S4 (Online Resource 1). ERBB2 en las cohortes de comprobación.
(a) CPTAC 2020: ARNm frente a proteína por espectrometría de masas, por estado HER2 clínico.
(b) TCGA-BRCA con proteína de CPTAC: ARNm frente a proteína.
(c) FUSCC, HR−: ARNm frente a proteína (hojas Fig S8a y S8b de los datos fuente, unidas por código).
(d) MBC Project, metástasis HER2−: ERBB2 frente a FOXA1.
(e) FUSCC, HR+: ganancia del pico 17q12 en HER2-0 frente a HER2-low.
Mismos datos y filtros que analisis_capas.py (C6, C8, C9); las cifras coinciden con RESUMEN_CAPAS.md."""
import json

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import estilo as E
from lienzo import Lienzo
import lienzo
lienzo.SOBRIO = True

E.aplicar()
DAT = f"{E.RES}/../datos/capas"
NEG = E.IHC[2]          # HER2-negativo en la clínica (ámbar de la escala de IHC)
POS = E.POS             # HER2-positivo (neutro, como GL+/GH+)


def J(f):
    return json.load(open(f"{DAT}/{f}"))


def valores(f, entrez=None):
    d = pd.DataFrame(J(f))
    if entrez is not None:
        d = d[d.entrezGeneId == entrez]
    return d.sort_values('sampleId').groupby('patientId')['value'].first()


def rho(x, y):
    return spearmanr(x, y).correlation


# (a) CPTAC 2020
cm = pd.DataFrame(J('cptac_mrna.json')).groupby('patientId').value.first()
cp = pd.DataFrame(J('cptac_prot.json')).groupby('patientId').value.first()
cs = pd.DataFrame(J('cptac_PATIENT.json')).pivot_table(index='patientId', columns='clinicalAttributeId',
                                                       values='value', aggfunc='first')
if 'ERBB2_UPDATED_CLINICAL_STATUS' not in cs:
    cs = pd.DataFrame(J('cptac_SAMPLE.json')).pivot_table(index='patientId', columns='clinicalAttributeId',
                                                          values='value', aggfunc='first')
ca = pd.DataFrame({'mrna': cm, 'prot': cp}).dropna().join(cs[['ERBB2_UPDATED_CLINICAL_STATUS']])
st = ca.ERBB2_UPDATED_CLINICAL_STATUS.astype(str).str.lower()
ca['estado'] = np.where(st.str.startswith('neg'), 'neg', np.where(st.str.startswith('pos'), 'pos', 'otro'))

# (b) TCGA-BRCA con CPTAC
t = pd.read_csv(f"{E.RES}/fig_tcga.csv", index_col=0)
tb = t.assign(prot=valores('tcga_cptac_prot.json', 2064).reindex(t.index)).dropna(subset=['prot'])
tb['estado'] = np.where(tb.her2pos, 'pos', 'neg')

# (c) y (e) FUSCC
X = pd.ExcelFile(f"{DAT}/fuscc_source_data.xlsx")
s8a, s8b = X.parse('Fig S8a', index_col=0), X.parse('Fig S8b', index_col=0)
s8a.index = s8a.index.str.replace('_RNA_T', '')
s8b.index = s8b.index.str.replace('_PRO_T', '')
fu = s8a.join(s8b, how='inner', lsuffix='_r')
fu['estado'] = np.where(fu.group == 'HER2_pos', 'pos', 'neg')
e5 = X.parse('Fig 5e-h&S10h-i', index_col=0)
ga = pd.crosstab(e5['HER2_low_status_RE'], e5['Amp_Peak.21_17q12'])

# (d) MBC Project
mm = pd.DataFrame(J('mbc_mrna.json'))
mm['gen'] = mm.entrezGeneId.map({2064: 'ERBB2', 3169: 'FOXA1'})
w = mm.pivot_table(index=['patientId', 'sampleId'], columns='gen', values='value', aggfunc='first').reset_index()
w = w.sort_values('sampleId').groupby('patientId').first()
pp = pd.DataFrame(J('mbc_PATIENT.json')).pivot_table(index='patientId', columns='clinicalAttributeId',
                                                     values='value', aggfunc='first')
w = w.join(pp[['HER2_POSITIVE']])
mb = w[w.HER2_POSITIVE.astype(str).str.lower().isin(['no', 'false', 'negative', '0'])][['ERBB2', 'FOXA1']].dropna()
mb = np.log2(mb + 1)

# ── dibujo ──────────────────────────────────────────────────────────────────────────────────────────────
W, H = 174.0, 118.0
L = Lienzo(W, H)
CW = W / 3
AH = 42.0
FILA1 = H - 7.0 - AH              # base de los ejes de la fila 1
Y2 = FILA1 - 12.0                 # altura de la letra de la fila 2
AH2 = Y2 - 7.0 - 10.0
FILA2 = 10.0


def nube(ax, d, x, y):
    o = d[d.estado == 'otro'] if 'estado' in d else d.iloc[:0]
    ax.scatter(o[x], o[y], s=5, facecolors='white', edgecolors=E.GRIS, linewidths=0.5, zorder=2)
    for e_, c in (('neg', NEG), ('pos', POS)):
        s = d[d.estado == e_]
        ax.scatter(s[x], s[y], s=5, c=c, lw=0, alpha=0.85, zorder=3)


def texto_rho(ax, d, x, y, con_neg=True):
    filas = [f"all: ρ = {E.sg(rho(d[x], d[y]))}, n = {len(d)}"]
    if con_neg:
        n = d[d.estado == 'neg']
        filas.append(f"HER2$^{{-}}$: ρ = {E.sg(rho(n[x], n[y]))}, n = {len(n)}")
    ax.text(0.03, 0.97, '\n'.join(filas), transform=ax.transAxes, ha='left', va='top', fontsize=5.6,
            linespacing=1.3)


def leyenda(ax, otro=False):
    from matplotlib.lines import Line2D
    h = [Line2D([], [], ls='', marker='o', ms=2.6, mfc=NEG, mec='none', label='HER2$^{-}$'),
         Line2D([], [], ls='', marker='o', ms=2.6, mfc=POS, mec='none', label='HER2$^{+}$')]
    if otro:
        h.append(Line2D([], [], ls='', marker='o', ms=2.6, mfc='white', mec=E.GRIS, mew=0.5,
                        label='equivocal or missing'))
    ax.legend(handles=h, loc='lower right', fontsize=5.4, frameon=False, handletextpad=0.1, borderpad=0.2,
              labelspacing=0.25)


# fila 1: ARNm frente a proteína
paneles = [('a', 'CPTAC 2020', ca, 'mrna', 'prot', 'ERBB2 mRNA (log$_2$)', True),
           ('b', 'TCGA-BRCA, CPTAC protein', tb, 'ERBB2', 'prot', 'ERBB2 mRNA, log$_2$(CPM + 1)', False),
           ('c', 'FUSCC, HR$^{-}$ tumors', fu, 'mRNA', 'Protein', 'ERBB2 mRNA (source data)', False)]
for i, (le, tit, d, x, y, xl, otro) in enumerate(paneles):
    x0 = i * CW
    L.letra(x0, H - 0.5, le)
    L.tarjeta(x0 + 3.0, FILA1 + AH + 2.0, CW - 4.0, 6.0, tit, E.TINTA)
    ax = L.ax(x0 + 11.0, FILA1, CW - 15.0, AH)
    ax.set_facecolor('none')
    nube(ax, d, x, y)
    texto_rho(ax, d, x, y, con_neg=(le != 'c'))
    ax.set_xlabel(xl)
    ax.set_ylabel('HER2 protein, mass spectrometry' if le != 'c' else 'HER2 protein (source data)')
    L.rejilla(ax, 'both')
    leyenda(ax, otro)

# fila 2: (d) MBC y (e) ganancia de 17q12, cada uno en media fila
MW = W / 2
L.letra(0.0, Y2, 'd')
L.tarjeta(3.0, Y2 - 8.0, MW - 4.0, 6.0, 'MBC Project, HER2$^{-}$ metastases', E.TINTA)
ax = L.ax(11.0, FILA2, MW - 20.0, AH2)
ax.set_facecolor('none')
ax.scatter(mb.ERBB2, mb.FOXA1, s=5, c=NEG, lw=0, alpha=0.85, zorder=3)
ax.text(0.03, 0.97, f"ρ = {E.sg(rho(mb.ERBB2, mb.FOXA1))}, n = {len(mb)}", transform=ax.transAxes,
        ha='left', va='top', fontsize=5.6)
ax.set_xlabel('ERBB2 mRNA, log$_2$(RSEM + 1)')
ax.set_ylabel('FOXA1 mRNA, log$_2$(RSEM + 1)')
L.rejilla(ax, 'both')

x0 = MW
L.letra(x0, Y2, 'e')
L.tarjeta(x0 + 3.0, Y2 - 8.0, MW - 4.0, 6.0, 'FUSCC, HR$^{+}$ tumors: 17q12 gain', E.TINTA)
ax = L.ax(x0 + 20.0, FILA2 + 8.0, MW - 30.0, AH2 - 16.0)
ax.set_facecolor('none')
filas = [('HER2_low', 'HER2-low', E.IHC[2]), ('HER2_0', 'HER2-0', E.IHC[0])]
for k, (clave, nom, c) in enumerate(filas):
    g, n = ga.loc[clave, 'Ga'], ga.loc[clave].sum()
    ax.barh(k, 100 * g / n, height=0.55, color=c, edgecolor=E.TINTA2, lw=0.5, zorder=3)
    ax.text(100 * g / n + 0.8, k, f"{g}/{n} ({100 * g / n:.0f}%)", ha='left', va='center', fontsize=5.6)
ax.set_yticks([0, 1], [f[1] for f in filas])
ax.set_ylim(-0.6, 1.6)
ax.set_xlim(0, 40)
ax.set_xlabel('Tumors with a gain of the 17q12 peak (%)')
L.rejilla(ax, 'x')

L.guardar('figS4_cohortes')
