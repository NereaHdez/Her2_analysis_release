"""Tabla 1 del artículo: perfil de los cuatro grupos en TCGA-BRCA y de GL−/GH− en SCAN-B.
Porcentajes sobre los tumores con dato de cada variable; p de χ² (Yates en 2×2) GL− frente a GH−, con analisis.chi.
Salida: reanalisis/resultados/tabla1.tex"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import analisis as A  # noqa: E402

RES = Path(__file__).parent.parent / 'resultados'
OUT = Path(__file__).parent.parent / 'resultados' / 'tabla1.tex'
T = pd.read_csv(RES / 'fig_tcga.csv', index_col=0)
S = pd.read_csv(RES / 'fig_scanb.csv', index_col=0)


def fp(p):
    if np.isnan(p):
        return '--'
    if p >= 0.001:
        return f'{p:.2f}' if p >= 0.1 else f'{p:.2g}'
    e = int(np.floor(np.log10(p)))
    m = p / 10 ** e
    if round(m) == 10:
        m, e = 1, e + 1
    return f'{m:.0f} $\\times$ 10$^{{{e}}}$'


def fila(nombre, f, grupos_t=('GL-', 'GH-', 'GL+', 'GH+'), grupos_s=('GL-', 'GH-')):
    """f(df) -> serie booleana con NaN donde falta el dato."""
    celdas = []
    for d, gs in [(T, grupos_t), (S, grupos_s)]:
        vals = {}
        for g in gs:
            s = f(d[d.grupo == g]).dropna().astype(bool)
            vals[g] = s
            celdas.append(f'{100 * s.mean():.1f}' if len(s) else '--')
        celdas.append(fp(A.chi(vals['GL-'], vals['GH-'])))
    return f'\\quad {nombre} & ' + ' & '.join(celdas) + ' \\\\'


def sub(col, v):
    return lambda d: (d[col] == v).where(d[col].notna())


def binaria(col):
    return lambda d: d[col].map({True: True, False: False, 'True': True, 'False': False})


nT, nS = T.grupo.value_counts(), S.grupo.value_counts()
med = lambda d, g: d.loc[d.grupo == g, 'ERBB2'].median()  # noqa: E731
lin = []
lin.append('\\begin{table*}[t]')
lin.append('\\centering')
lin.append('\\caption{Histology, hormone receptors and PAM50 subtype of the four groups in TCGA-BRCA and of the two HER2-negative groups in SCAN-B. '
           'Values are percentages of the tumors with data for each variable. '
           'The $p$-values compare GL$^{-}$ and GH$^{-}$ with the $\\chi^2$ test. '
           'For SCAN-B, only the two HER2-negative groups are shown.}')
lin.append('\\label{tab:perfil}')
lin.append('\\small')
lin.append('\\setlength{\\tabcolsep}{4.5pt}')
lin.append('\\begin{tabular}{@{}lccccc@{\\hspace{10pt}}ccc@{}}')
lin.append('\\toprule')
lin.append(' & \\multicolumn{5}{c}{TCGA-BRCA} & \\multicolumn{3}{c}{SCAN-B} \\\\')
lin.append('\\cmidrule(lr){2-6}\\cmidrule(l){7-9}')
lin.append(' & GL$^{-}$ & GH$^{-}$ & GL$^{+}$ & GH$^{+}$ & $p$ & GL$^{-}$ & GH$^{-}$ & $p$ \\\\')
lin.append('\\midrule')
lin.append('Tumors ($n$) & ' + ' & '.join(f'{nT[g]:,}' for g in ('GL-', 'GH-', 'GL+', 'GH+')) + ' & & '
           + ' & '.join(f'{nS[g]:,}' for g in ('GL-', 'GH-')) + ' & \\\\')
lin.append('ERBB2 mRNA, median & ' + ' & '.join(f'{med(T, g):.2f}' for g in ('GL-', 'GH-', 'GL+', 'GH+')) + ' & & '
           + ' & '.join(f'{med(S, g):.2f}' for g in ('GL-', 'GH-')) + ' & \\\\')
lin.append('\\addlinespace')
lin.append('\\multicolumn{9}{@{}l}{\\textit{Histology and receptors (\\%)}} \\\\')
lin.append(fila('Lobular (ILC)', binaria('ILC')))
lin.append(fila('ER-positive', binaria('ER')))
lin.append(fila('PR-positive', binaria('PR')))
lin.append(fila('Triple-negative', binaria('TNBC')))
lin.append('\\addlinespace')
lin.append('\\multicolumn{9}{@{}l}{\\textit{PAM50 subtype, official (\\%)}} \\\\')
for v, nom in [('LumA', 'Luminal A'), ('LumB', 'Luminal B'), ('Her2', 'HER2-enriched'), ('Basal', 'Basal-like'), ('Normal', 'Normal-like')]:
    lin.append(fila(nom, sub('pam50_oficial', v)))
lin.append('\\addlinespace')
lin.append('\\multicolumn{9}{@{}l}{\\textit{PAM50 subtype, 48 genes without ERBB2 and GRB7 (\\%)}} \\\\')
for v, nom in [('LumA', 'Luminal A'), ('Her2', 'HER2-enriched'), ('Basal', 'Basal-like')]:
    lin.append(fila(nom, sub('pam50_48', v)))
lin.append('\\bottomrule')
lin.append('\\end{tabular}')
lin.append('\\end{table*}')
OUT.write_text('% Generada por reanalisis/scripts/tabla1.py (no editar a mano)\n' + '\n'.join(lin) + '\n')
print('->', OUT)
print('\n'.join(lin))
