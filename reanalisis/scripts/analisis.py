"""Reanálisis ERBB2 (PLAN_REANALISIS.md, md5 en PLAN.md5).

A reproducción en TCGA, B circularidad de PAM50 (50 frente a 48 genes), C mediación (KHB + bootstrap),
D validación externa en SCAN-B (GSE202203) y E sensibilidad al umbral.
Escribe resultados/*.tsv y resultados/RESUMEN.md.
"""
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import warnings
from statsmodels.tools.sm_exceptions import ConvergenceWarning, PerfectSeparationWarning
warnings.simplefilter("ignore", ConvergenceWarning)
warnings.simplefilter("ignore", PerfectSeparationWarning)
from scipy.stats import chi2_contingency, kruskal, mannwhitneyu, spearmanr

R = Path(__file__).resolve().parents[1]   # carpeta reanalisis/ del repositorio
D, OUT = R / 'datos', R / 'resultados'
OUT.mkdir(exist_ok=True)
SEMILLA, NBOOT = 20261215, 2000
lineas = []


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    lineas.append(s)


# ---------------------------------------------------------------- PAM50
CEN = pd.read_csv(D / 'pam50_centroides.csv', index_col=0).rename(index={'CDCA1': 'NUF2', 'KNTC2': 'NDC80', 'ORC6L': 'ORC6'})
ALIAS = {'NUF2': ['CDCA1'], 'NDC80': ['KNTC2'], 'ORC6': ['ORC6L']}  # por si SCAN-B usa los nombres antiguos


def pam50(expr, quitar=()):
    """Centroide más cercano como genefu::intrinsic.cluster.predict(pam50.robust): escalado robusto q=0,05 + Spearman."""
    genes = [g for g in CEN.index if g not in quitar]
    X = expr[genes].astype(float)
    q1, q2 = X.quantile(0.05), X.quantile(0.95)
    Xs = ((X - q1) / (q2 - q1) - 0.5) * 2
    C = CEN.loc[genes]
    cor = pd.DataFrame({k: Xs.apply(lambda r: spearmanr(r, C[k]).correlation, axis=1) for k in C.columns})
    return cor.idxmax(axis=1)


def chi(a, b):
    """χ² (Yates en 2x2, como scipy por defecto) de una variable booleana/categórica entre dos grupos."""
    tab = pd.crosstab(pd.concat([a, b]), np.r_[np.zeros(len(a)), np.ones(len(b))])
    if tab.shape[0] < 2:
        return np.nan
    return chi2_contingency(tab.values)[1]


def pct(s):
    return 100 * s.mean()


def logit(df, y, xs):
    X = sm.add_constant(df[xs].astype(float))
    return sm.Logit(df[y].astype(float), X).fit(disp=0)


def tabla_or(m, nombre):
    ci = np.exp(m.conf_int())
    return pd.DataFrame({'modelo': nombre, 'OR': np.exp(m.params), 'ic_inf': ci[0], 'ic_sup': ci[1], 'p': m.pvalues}).drop('const')


def khb(df, y, x, controles, mediador, rng):
    """Mediación KHB: b_x del modelo reducido con el residuo del mediador menos b_x del modelo completo.
    Además, producto de coeficientes (a de logit mediador~x+controles, b de y~x+controles+mediador)."""
    def una(d):
        res = d[mediador] - sm.OLS(d[mediador].astype(float), sm.add_constant(d[[x] + controles].astype(float))).fit().fittedvalues
        d = d.assign(_res=res)
        red = logit(d, y, [x] + controles + ['_res']).params[x]
        com = logit(d, y, [x] + controles + [mediador]).params
        a = logit(d, mediador, [x] + controles).params[x]
        return red - com[x], red, a * com[mediador]
    est = una(df)
    boots = []
    for _ in range(NBOOT):
        i = rng.integers(0, len(df), len(df))
        try:
            boots.append(una(df.iloc[i].reset_index(drop=True)))
        except Exception:
            continue
    b = np.array(boots)
    return {'indirecto_khb': est[0], 'ic_khb': tuple(np.percentile(b[:, 0], [2.5, 97.5])),
            'proporcion_mediada': est[0] / est[1],
            'ic_prop': tuple(np.percentile(b[:, 0] / b[:, 1], [2.5, 97.5])),
            'indirecto_axb': est[2], 'ic_axb': tuple(np.percentile(b[:, 2], [2.5, 97.5])), 'n_boot': len(b)}


def comparar(df, etiqueta, umbral_col='ERBB2', umbral=None, base='todos'):
    """Tabla GL−/GH− con las variables clave."""
    filas = []
    for var in ['ILC', 'ER', 'PR', 'TNBC', 'LumA_oficial', 'LumA_50', 'LumA_48', 'Basal_oficial', 'Her2_oficial']:
        if var not in df or df[var].isna().all():
            continue
        a = df.loc[df.grupo == 'GL-', var].dropna().astype(bool)
        b = df.loc[df.grupo == 'GH-', var].dropna().astype(bool)
        filas.append({'cohorte': etiqueta, 'variable': var, 'GL-_n': len(a), 'GL-_%': pct(a), 'GH-_n': len(b), 'GH-_%': pct(b), 'p_chi2': chi(a, b)})
    return pd.DataFrame(filas)


def grupos(df, umbral):
    alto = df['ERBB2'] >= umbral
    return np.where(df.her2pos, np.where(alto, 'GH+', 'GL+'), np.where(alto, 'GH-', 'GL-'))


# ---------------------------------------------------------------- TCGA
def carga_tcga():
    expr = pd.read_csv(D / 'tcga_expr.csv', index_col=0)  # ya es una muestra de tumor primario por paciente (construye_tcga_xena.py)
    log(f'TCGA: {len(expr)} pacientes con expresión de tumor primario')
    cli = pd.read_csv(D / 'cbio_brca_tcga_PATIENT.csv', index_col=0)
    pc = pd.read_csv(D / 'cbio_brca_tcga_pan_can_atlas_2018_PATIENT.csv', index_col=0)
    df = expr.join(cli, how='left').join(pc[['SUBTYPE']], how='left')
    ihc = df.HER2_IHC_SCORE
    fish = df.HER2_FISH_STATUS
    df['excl_sin_ihc'] = ihc.isna()
    df['excl_2_sin_fish'] = (ihc == 2) & ~fish.isin(['Negative', 'Positive'])
    # Adenda 15-12: IHC 0 o 1+ con FISH positiva = IHC y FISH discordantes (ASCO/CAP los daría como positivos); se excluyen
    df['excl_discordante'] = ihc.isin([0, 1]) & (fish == 'Positive')
    df['excluir'] = df.excl_sin_ihc | df.excl_2_sin_fish | df.excl_discordante
    log(f'  IHC 0/1+ con FISH positiva (discordantes, excluidos): {df.excl_discordante.sum()}')
    log(f'  sin IHC: {df.excl_sin_ihc.sum()}; 2+ sin FISH definitiva: {df.excl_2_sin_fish.sum()} '
        f'(sin dato {((ihc == 2) & fish.isna()).sum()}, dudosa/indeterminada {((ihc == 2) & fish.isin(["Equivocal", "Indeterminate", "[Not Evaluated]"])).sum()})')
    df['her2pos'] = (ihc == 3) | ((ihc == 2) & (fish == 'Positive'))
    df['ihc'] = ihc
    df['ILC'] = (df.HISTOLOGICAL_DIAGNOSIS == 'Infiltrating Lobular Carcinoma').where(df.HISTOLOGICAL_DIAGNOSIS.notna())
    df['ER'] = df.ER_STATUS_BY_IHC.map({'Positive': True, 'Negative': False})
    df['PR'] = df.PR_STATUS_BY_IHC.map({'Positive': True, 'Negative': False})
    df['TNBC'] = ((df.ER == False) & (df.PR == False) & (~df.her2pos)).where(df.ER.notna() & df.PR.notna())  # noqa: E712
    sub = df.SUBTYPE.str.replace('BRCA_', '')
    df['pam50_oficial'] = sub
    df['pam50_50'] = pam50(df)  # se calcula sobre todos los tumores primarios
    df['pam50_48'] = pam50(df, quitar=('ERBB2', 'GRB7'))
    return df


def bloque(df, nombre, cols_modelo, comparar_ihc=True):
    """Análisis A/B/C sobre una cohorte ya filtrada (TCGA o SCAN-B)."""
    rng = np.random.default_rng(SEMILLA)
    med = df.ERBB2.median()
    df['grupo'] = grupos(df, med)
    log(f'\n## {nombre}: n analítica = {len(df)}; mediana ERBB2 = {med:.3f} log2(CPM+1)')
    log('  grupos: ' + ', '.join(f'{g} {n}' for g, n in df.grupo.value_counts().sort_index().items()))
    for k in ['oficial', '50', '48']:
        col = 'pam50_' + k
        if col in df and df[col].notna().any():
            df['LumA_' + k] = (df[col] == 'LumA').where(df[col].notna())
            df['Basal_' + k] = (df[col] == 'Basal').where(df[col].notna())
            df['Her2_' + k] = (df[col] == 'Her2').where(df[col].notna())
    # concordancias PAM50
    if df.pam50_oficial.notna().any():
        m = df.pam50_oficial.notna()
        log(f'  PAM50 propio (50 genes) frente al oficial: {100 * (df.pam50_50[m] == df.pam50_oficial[m]).mean():.1f} % de acuerdo (n={m.sum()})')
        log(f'  PAM50 48 genes frente al oficial: {100 * (df.pam50_48[m] == df.pam50_oficial[m]).mean():.1f} %')
    log(f'  PAM50 48 frente a 50 genes: {100 * (df.pam50_48 == df.pam50_50).mean():.1f} % de acuerdo')
    log('  cambios 50→48: ' + str(pd.crosstab(df.pam50_50, df.pam50_48).to_dict()))

    neg = df[df.grupo.isin(['GL-', 'GH-'])].copy()
    tab = comparar(neg, nombre)
    log('\n' + tab.to_string(index=False, float_format=lambda x: f'{x:.3g}'))
    # tabla por los cuatro grupos
    cuatro = df.groupby('grupo')[[c for c in ['ILC', 'ER', 'PR', 'TNBC', 'LumA_oficial', 'LumA_48', 'Her2_oficial', 'Basal_oficial'] if c in df]].apply(lambda g: 100 * g.astype(float).mean())
    log('\n  % por grupo (4 grupos):\n' + cuatro.round(1).to_string())
    a, b = neg.loc[neg.grupo == 'GL-', 'ERBB2'], neg.loc[neg.grupo == 'GH-', 'ERBB2']
    log(f'  ERBB2 mediana GL- {a.median():.3f}, GH- {b.median():.3f}, Mann-Whitney p = {mannwhitneyu(a, b).pvalue:.2e}')

    # deciles ERBB2 frente a % ILC en los HER2-negativos
    negall = df[~df.her2pos & df.ILC.notna()].copy()
    negall['dec'] = pd.qcut(negall.ERBB2, 10, labels=False)
    d = negall.groupby('dec').agg(erbb2=('ERBB2', 'median'), ilc=('ILC', 'mean'))
    r = spearmanr(d.erbb2, d.ilc)
    log(f'  Spearman deciles ERBB2 frente a % ILC (HER2-neg): rho = {r.correlation:.3f}, p = {r.pvalue:.2e}')

    # modelos
    ors = []
    neg['y'] = (neg.grupo == 'GH-').astype(int)
    base = neg.dropna(subset=['ILC', 'ER'] + (['ihc'] if comparar_ihc else []))
    m1 = logit(base, 'y', cols_modelo)
    ors.append(tabla_or(m1, 'M1 (todos)'))
    for k in ['oficial', '48']:
        col = 'LumA_' + k
        if col not in base or base[col].isna().all():
            continue
        cc = base.dropna(subset=[col]).copy()
        cc[col] = cc[col].astype(int)
        m1c = logit(cc, 'y', cols_modelo)
        m2c = logit(cc, 'y', cols_modelo + [col])
        lr = 2 * (m2c.llf - m1c.llf)
        from scipy.stats import chi2
        ors.append(tabla_or(m1c, f'M1 (n={len(cc)}, mismos que M2 {k})'))
        ors.append(tabla_or(m2c, f'M2 + LumA {k} (LR p={chi2.sf(lr, 1):.2e})'))
        md = khb(cc, 'y', 'ILC', [c for c in cols_modelo if c != 'ILC'], col, rng)
        log(f'  Mediación ILC→LumA_{k}→GH-: KHB {md["indirecto_khb"]:.3f} IC95 [{md["ic_khb"][0]:.3f}, {md["ic_khb"][1]:.3f}]; '
            f'proporción mediada {md["proporcion_mediada"]:.2f} [{md["ic_prop"][0]:.2f}, {md["ic_prop"][1]:.2f}]; '
            f'a×b {md["indirecto_axb"]:.3f} [{md["ic_axb"][0]:.3f}, {md["ic_axb"][1]:.3f}] ({md["n_boot"]} remuestreos)')
    ors = pd.concat(ors)
    log('\n' + ors.to_string(float_format=lambda x: f'{x:.3g}'))

    # sensibilidad al umbral: percentiles de los HER2-negativos y de toda la cohorte
    sens = []
    for ref in ['HER2-neg', 'toda']:
        dist = df.loc[~df.her2pos, 'ERBB2'] if ref == 'HER2-neg' else df.ERBB2
        for q in [25, 33, 50, 67, 75]:
            u = np.percentile(dist, q)
            g = df.loc[~df.her2pos].assign(grupo=lambda x: np.where(x.ERBB2 >= u, 'GH-', 'GL-'))
            t = comparar(g, f'{nombre} {ref} P{q}')
            t['umbral'] = u
            sens.append(t)
    sens = pd.concat(sens)
    return tab, ors, sens, cuatro


def tcga():
    df = carga_tcga()
    cohorte = df[~df.excluir].copy()
    df.to_csv(OUT / 'tcga_completo.csv')
    neg = cohorte[~cohorte.her2pos]
    r = kruskal(*[cohorte.loc[(cohorte.ihc == k) & ~((k == 2) & cohorte.her2pos), 'ERBB2'] for k in [0, 1, 2]], cohorte.loc[(cohorte.ihc == 2) & cohorte.her2pos, 'ERBB2'], cohorte.loc[cohorte.ihc == 3, 'ERBB2'])
    log(f'  Kruskal-Wallis ERBB2 por categoría IHC (0, 1+, 2+/ISH-, 2+/ISH+, 3+): p = {r.pvalue:.2e}')
    log(f'  Rango ERBB2 cohorte {cohorte.ERBB2.min():.2f}-{cohorte.ERBB2.max():.2f}; en HER2-neg rango {neg.ERBB2.max() - neg.ERBB2.min():.2f}')
    ilc = cohorte[cohorte.ILC == True]  # noqa: E712
    log(f'  ILC LumA (oficial) en la cohorte: {pct((ilc.pam50_oficial == "LumA")[ilc.pam50_oficial.notna()]):.1f} %')
    # descriptivo, no prerregistrado: IHC 0 en los lobulillares HER2-negativos frente al resto
    a0, b0 = neg.loc[neg.ILC == True, 'ihc'] == 0, neg.loc[neg.ILC == False, 'ihc'] == 0  # noqa: E712
    log(f'  IHC 0 en HER2-neg: ILC {pct(a0):.1f} % (n={len(a0)}) frente a no ILC {pct(b0):.1f} % (n={len(b0)}), χ² p = {chi(a0, b0):.2f}')
    for sub, nom in [(neg, 'HER2-neg'), (neg[neg.ILC == True], 'ILC HER2-neg')]:  # noqa: E712
        s = spearmanr(sub.CDH1, sub.ERBB2)
        log(f'  Spearman CDH1-ERBB2 {nom}: rho = {s.correlation:.3f}, p = {s.pvalue:.3f} (n={len(sub)})')
    return bloque(cohorte, 'TCGA-BRCA', ['ILC', 'ER', 'ihc'])


# ---------------------------------------------------------------- SCAN-B
def carga_scanb():
    meta = {}
    for f in sorted((D / 'scanb').glob('*series_matrix.txt.gz')):
        tit, car = None, {}
        for linea in gzip.open(f, 'rt'):
            p = linea.rstrip('\n').split('\t')
            if p[0] == '!Sample_title':
                tit = [x.strip('"') for x in p[1:]]
            elif p[0] == '!Sample_characteristics_ch1':
                vals = [x.strip('"') for x in p[1:]]
                k = vals[0].split(':')[0]
                car[k] = [v.split(': ', 1)[1] if ': ' in v else np.nan for v in vals]
        meta.update({t: {k: v[i] for k, v in car.items()} for i, t in enumerate(tit)})
    meta = pd.DataFrame(meta).T
    cnt = pd.read_csv(D / 'scanb' / 'GSE202203_RawCounts_gene_3207.tsv.gz', sep='\t', index_col=0)
    lib = cnt.sum(axis=0)
    genes = list(CEN.index) + ['ERBB2', 'CDH1', 'ESR1', 'GRB7']
    filas = {}
    for g in genes:
        for nom in [g] + ALIAS.get(g, []):
            if nom in cnt.index:
                filas[g] = cnt.loc[nom]
                break
    faltan = [g for g in genes if g not in filas]
    log(f'\nSCAN-B: {cnt.shape[1]} muestras; genes que faltan: {faltan}')
    expr = np.log2(pd.DataFrame(filas).div(lib, axis=0) * 1e6 + 1)
    df = expr.join(meta)
    df['pam50_50'] = pam50(df)
    df['pam50_48'] = pam50(df, quitar=('ERBB2', 'GRB7'))
    df['pam50_oficial'] = df['pam50 subtype'].replace({'NA': np.nan, 'HER2': 'Her2'})  # SCAN-B escribe HER2; TCGA, Her2
    log('  histología: ' + str(df['histopathological type'].value_counts(dropna=False).to_dict()))
    log('  her2: ' + str(df['her2 status'].value_counts(dropna=False).to_dict()))
    # Estado HER2 (corregido 15-12-2026): en GEO el campo «her2 status» vale NA en 393 de los 411 tumores que el grupo
    # clínico marca como HER2-positivos, así que se usa el grupo clínico cuando dice el HER2 y el campo «her2 status»
    # cuando el grupo falta. Los tumores con los dos campos en contradicción se excluyen.
    grupo = df['clinical groups']
    pos_g = grupo.isin(['ERpHER2p', 'ERnHER2p'])
    neg_g = grupo.isin(['ERpHER2n', 'TNBC'])
    h2 = df['her2 status']
    contradice = (pos_g & (h2 == '0')) | (neg_g & (h2 == '1'))
    her2 = pd.Series(np.nan, index=df.index, dtype=object)
    her2[pos_g] = True
    her2[neg_g] = False
    sin_g = ~(pos_g | neg_g)
    her2[sin_g & (h2 == '1')] = True
    her2[sin_g & (h2 == '0')] = False
    her2[contradice] = np.nan
    log(f'  HER2 por grupo clínico y campo her2: positivos {(her2 == True).sum()}, negativos {(her2 == False).sum()}, '  # noqa: E712
        f'sin dato {her2.isna().sum() - contradice.sum()}, contradictorios {contradice.sum()}')
    df = df[her2.notna()].copy()
    df['her2pos'] = her2[her2.notna()].astype(bool)
    h = df['histopathological type'].replace({'NA': np.nan})
    df['ILC'] = (h == 'Lobular').where(h.notna())
    df['ER'] = df['er status'].map({'1': True, '0': False})
    df['PR'] = df['pgr status'].map({'1': True, '0': False})
    df['TNBC'] = ((df.ER == False) & (df.PR == False) & ~df.her2pos).where(df.ER.notna() & df.PR.notna())  # noqa: E712
    return df


def main():
    tabs, orss, senss = [], [], []
    t, o, s, c = tcga()
    tabs.append(t); orss.append(o.assign(cohorte='TCGA')); senss.append(s)
    c.to_csv(OUT / 'tcga_cuatro_grupos.tsv', sep='\t')
    if (D / 'scanb' / 'GSE202203_RawCounts_gene_3207.tsv.gz').exists() and '--sin-scanb' not in sys.argv:
        sb = carga_scanb()
        t, o, s, c = bloque(sb, 'SCAN-B (GSE202203)', ['ILC', 'ER'], comparar_ihc=False)
        tabs.append(t); orss.append(o.assign(cohorte='SCAN-B')); senss.append(s)
        c.to_csv(OUT / 'scanb_cuatro_grupos.tsv', sep='\t')
    pd.concat(tabs).to_csv(OUT / 'comparacion_GL_GH.tsv', sep='\t', index=False)
    pd.concat(orss).to_csv(OUT / 'regresiones.tsv', sep='\t')
    pd.concat(senss).to_csv(OUT / 'sensibilidad_umbral.tsv', sep='\t', index=False)
    (OUT / 'RESUMEN.md').write_text('# Reanálisis ERBB2: salida de analisis.py\n\n```\n' + '\n'.join(lineas) + '\n```\n')


if __name__ == '__main__':
    main()
