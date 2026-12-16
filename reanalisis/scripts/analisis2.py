"""Adenda del 15-12 (ADENDA_20261215_cn_supervivencia.md, md5 en PLAN.md5).

F número de copias de ERBB2 en TCGA, G pronóstico en SCAN-B (y TCGA descriptivo), H AUC IHC 0 frente a 1+/2+.
Reutiliza las cargas de analisis.py para que grupos y PAM50 sean idénticos.
Escribe resultados/adenda_*.tsv y resultados/RESUMEN_ADENDA.md.
"""
import json
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import chi2_contingency, mannwhitneyu
from sklearn.metrics import roc_auc_score
from statsmodels.duration.hazard_regression import PHReg

import analisis as A

warnings.simplefilter('ignore')
OUT, D = A.OUT, A.D
rng = np.random.default_rng(A.SEMILLA)
lineas = []


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    lineas.append(s)


def prepara(df):
    df = df.copy()
    df['grupo'] = A.grupos(df, df.ERBB2.median())
    for k in ['oficial', '48']:
        df['LumA_' + k] = (df['pam50_' + k] == 'LumA').where(df['pam50_' + k].notna())
    return df


def logit_tabla(df, y, xs, nombre):
    m = A.logit(df, y, xs)
    ci = np.exp(m.conf_int())
    t = pd.DataFrame({'modelo': nombre, 'n': int(m.nobs), 'OR': np.exp(m.params), 'ic_inf': ci[0], 'ic_sup': ci[1], 'p': m.pvalues}).drop('const')
    log(t.to_string(float_format=lambda x: f'{x:.3g}'))
    return t


# ------------------------------------------------------------------ F. número de copias (TCGA)
def numero_copias():
    log('## F. Número de copias de ERBB2 (TCGA)')
    tc = A.carga_tcga()
    coh = prepara(tc[~tc.excluir])
    for p in ['gistic', 'log2CNA']:
        d = pd.DataFrame(json.load(open(D / f'cn_erbb2_{p}.json')))
        d = d[d.sampleId.str[13:15] == '01'].groupby('patientId')['value'].first()
        coh[p] = d.reindex(coh.index)
    neg = coh[coh.grupo.isin(['GL-', 'GH-'])].copy()
    log(f'  HER2-neg con número de copias: {neg.gistic.notna().sum()} de {len(neg)}')
    filas = []
    for g in ['GL-', 'GH-', 'GL+', 'GH+']:
        s = coh.loc[coh.grupo == g, 'gistic'].dropna()
        filas.append({'grupo': g, 'n': len(s), **{f'gistic_{v:+d}_%': 100 * (s == v).mean() for v in [-2, -1, 0, 1, 2]},
                      'log2CNA_mediana': coh.loc[coh.grupo == g, 'log2CNA'].median()})
    tab = pd.DataFrame(filas)
    log(tab.to_string(index=False, float_format=lambda x: f'{x:.3g}'))
    a, b = neg[neg.grupo == 'GL-'], neg[neg.grupo == 'GH-']
    nc = neg.dropna(subset=['gistic'])          # solo tumores con número de copias (un NaN no es «sin ganancia»)
    for v, nom in [(1, 'ganancia +1'), (2, 'amplificación +2')]:
        x = pd.crosstab(nc.grupo, nc.gistic == v)
        log(f'  {nom}: GL- {100 * (a.gistic.dropna() == v).mean():.1f} % frente a GH- {100 * (b.gistic.dropna() == v).mean():.1f} %, χ² p = {chi2_contingency(x.values)[1]:.2e}')
    log(f'  log2CNA mediana GL- {a.log2CNA.median():.3f}, GH- {b.log2CNA.median():.3f}, Mann-Whitney p = {mannwhitneyu(a.log2CNA.dropna(), b.log2CNA.dropna()).pvalue:.2e}')
    # F2
    neg['y'] = (neg.grupo == 'GH-').astype(int)
    cc = neg.dropna(subset=['log2CNA', 'ER', 'ILC', 'LumA_48']).copy()
    cc['LumA_48'] = cc.LumA_48.astype(int)
    log('\n  F2 logit GH- ~ log2CNA + ER + LumA(48) + ILC:')
    t2 = logit_tabla(cc, 'y', ['log2CNA', 'ER', 'LumA_48', 'ILC'], 'F2')
    # F3
    log('\n  F3 R² de ERBB2 mRNA (HER2-neg):')
    r2 = {}
    for nom, xs in [('log2CNA', ['log2CNA']), ('ER+LumA48', ['ER', 'LumA_48']), ('todo', ['log2CNA', 'ER', 'LumA_48'])]:
        m = sm.OLS(cc.ERBB2.astype(float), sm.add_constant(cc[xs].astype(float))).fit()
        r2[nom] = m.rsquared
        log(f'    {nom}: R² = {m.rsquared:.3f}' + (f'; coef log2CNA {m.params["log2CNA"]:.2f} (p={m.pvalues["log2CNA"]:.1e})' if 'log2CNA' in xs else ''))
    tab.to_csv(OUT / 'adenda_F_numero_copias.tsv', sep='\t', index=False)
    t2.to_csv(OUT / 'adenda_F2_logit.tsv', sep='\t')
    coh[['grupo', 'ERBB2', 'gistic', 'log2CNA', 'ihc', 'her2pos']].to_csv(OUT / 'adenda_tcga_cn.csv')
    return coh


# ------------------------------------------------------------------ G. pronóstico
def cox(df, tiempo, evento, xs, nombre):
    d = df.dropna(subset=[tiempo, evento] + xs)
    m = PHReg(d[tiempo].astype(float), d[xs].astype(float), status=d[evento].astype(int)).fit()
    ci = np.exp(m.conf_int())
    i = xs.index('GH')
    r = {'modelo': nombre, 'desenlace': evento, 'n': len(d), 'eventos': int(d[evento].sum()),
         'HR_GH': np.exp(m.params[i]), 'ic_inf': ci[i, 0], 'ic_sup': ci[i, 1], 'p': m.pvalues[i]}
    log(f'  {nombre:<28} {evento:<5} n={r["n"]:<5} eventos={r["eventos"]:<4} HR GH- {r["HR_GH"]:.2f} [{r["ic_inf"]:.2f}, {r["ic_sup"]:.2f}] p={r["p"]:.3g}')
    return r


def pronostico():
    log('\n## G. Pronóstico (SCAN-B)')
    sb = prepara(A.carga_scanb())
    neg = sb[sb.grupo.isin(['GL-', 'GH-'])].copy()
    num = lambda c: pd.to_numeric(neg[c].replace('NA', np.nan), errors='coerce')  # noqa: E731
    neg['GH'] = (neg.grupo == 'GH-').astype(int)
    neg['edad'] = num('age at diagnosis')
    neg['tamano'] = num('tumor size')
    neg['ganglios'] = neg['lymph node status'].map({'NodeNegative': 0, 'SubMicroMet': 0, '1to3': 1, '4toX': 1})
    neg['nhg'] = neg['nhg'].map({'G1': 1, 'G2': 2, 'G3': 3})
    neg['RFI_t'], neg['RFI'] = num('relapse free interval days'), num('relapse free interval event')
    neg['OS_t'], neg['OS'] = num('overall survival days'), num('overall survival event')
    neg['ERi'] = neg.ER.astype(float)
    neg['ILCi'] = neg.ILC.astype(float)
    neg['LumAi'] = neg.LumA_oficial.astype(float)
    log(f'  HER2-neg: {len(neg)}; con RFI {neg.RFI.notna().sum()} (eventos {int(neg.RFI.sum())}); con OS {neg.OS.notna().sum()} (eventos {int(neg.OS.sum())})')
    clin = ['GH', 'edad', 'tamano', 'ganglios', 'nhg']
    filas = []
    for t, e in [('RFI_t', 'RFI'), ('OS_t', 'OS')]:
        filas.append(cox(neg, t, e, ['GH'], 'G1 sin ajustar'))
        filas.append(cox(neg, t, e, clin, 'G1 clínico'))
        filas.append(cox(neg, t, e, clin + ['ERi', 'ILCi', 'LumAi'], 'G2 clínico+biológico'))
        filas.append(cox(neg[neg.ER == True], t, e, clin + ['ILCi', 'LumAi'], 'G3 ER+ clínico+biológico'))  # noqa: E712
    res = pd.DataFrame(filas)
    res.to_csv(OUT / 'adenda_G_cox_scanb.tsv', sep='\t', index=False)
    neg[['grupo', 'RFI_t', 'RFI', 'OS_t', 'OS', 'ER', 'ILC', 'LumA_oficial']].to_csv(OUT / 'adenda_scanb_superv.csv')

    log('\n  TCGA (PFS de PanCancer Atlas, descriptivo):')
    tc = prepara(A.carga_tcga().pipe(lambda x: x[~x.excluir]))
    pc = pd.read_csv(D / 'cbio_brca_tcga_pan_can_atlas_2018_PATIENT.csv', index_col=0)
    tn = tc[tc.grupo.isin(['GL-', 'GH-'])].join(pc[['PFS_MONTHS', 'PFS_STATUS']])
    tn['GH'] = (tn.grupo == 'GH-').astype(int)
    tn['PFS'] = tn.PFS_STATUS.astype(str).str.startswith('1').astype(float).where(tn.PFS_STATUS.notna())
    r = cox(tn, 'PFS_MONTHS', 'PFS', ['GH'], 'TCGA sin ajustar')
    pd.DataFrame([r]).to_csv(OUT / 'adenda_G_cox_tcga.tsv', sep='\t', index=False)
    tn[['grupo', 'PFS_MONTHS', 'PFS']].to_csv(OUT / 'adenda_tcga_superv.csv')


# ------------------------------------------------------------------ H. AUC IHC 0 frente a 1+/2+
def auc_ihc(coh):
    log('\n## H. ERBB2 mRNA para IHC 0 frente a 1+/2+ (TCGA, HER2-neg)')
    neg = coh[~coh.her2pos].dropna(subset=['ihc'])
    y = (neg.ihc > 0).astype(int).values
    x = neg.ERBB2.values
    auc = roc_auc_score(y, x)
    b = []
    for _ in range(A.NBOOT):
        i = rng.integers(0, len(y), len(y))
        if y[i].min() != y[i].max():
            b.append(roc_auc_score(y[i], x[i]))
    lo, hi = np.percentile(b, [2.5, 97.5])
    log(f'  n = {len(y)} (IHC 0: {(y == 0).sum()}, 1+/2+: {(y == 1).sum()}); AUC = {auc:.3f} [{lo:.3f}, {hi:.3f}]')
    for k in [0, 1, 2]:
        log(f'    mediana ERBB2 IHC {k}: {neg.loc[neg.ihc == k, "ERBB2"].median():.3f} (n={(neg.ihc == k).sum()})')
    pd.DataFrame([{'n': len(y), 'n_ihc0': int((y == 0).sum()), 'auc': auc, 'ic_inf': lo, 'ic_sup': hi}]).to_csv(OUT / 'adenda_H_auc.tsv', sep='\t', index=False)


if __name__ == '__main__':
    coh = numero_copias()
    pronostico()
    auc_ihc(coh)
    (OUT / 'RESUMEN_ADENDA.md').write_text('# Adenda: salida de analisis2.py\n\n```\n' + '\n'.join(lineas) + '\n```\n')
