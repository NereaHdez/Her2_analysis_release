"""
Independent external replication of the G1/G2 scheme in METABRIC.

Mirrors the TCGA-BRCA analysis (cohort-median ERBB2 split within HER2 status)
in a fully independent primary-tumour cohort (Illumina microarray, European).

Replicates:
  - ERBB2 mRNA gradient across G1-G4 (Kruskal-Wallis)
  - ILC enrichment in G2 vs G1 (real histology, not imputed)
  - Decile-ILC monotonic trend (Spearman)
  - Non-amplification of G2 via SNP6 HER2 copy-number status
  - Intrinsic (claudin) subtype shift
  - Overall and relapse-free survival, G2 vs G1 (KM + Cox, uni/multivariable)

Outputs:
  metabric_validation_results.txt
  her2_lnbi_paper/figures/fig_metabric_validation.pdf  (+ .png)
"""
import warnings; warnings.filterwarnings('ignore')
import os, sys
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import kruskal, mannwhitneyu, fisher_exact, chi2_contingency, spearmanr
import statsmodels.api as sm
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test

import nature_style as NS
NS.apply()

BASE = 'Validaciones extra/brca_metabric/'
FIG_DIR = os.path.join('her2_lnbi_paper', 'figures', '')
os.makedirs(FIG_DIR, exist_ok=True)

_log_lines = []
def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s); _log_lines.append(s)

# ── Load ──────────────────────────────────────────────────────────────────────
samp = pd.read_csv(BASE+'data_clinical_sample.txt', sep='\t', skiprows=4)
pat  = pd.read_csv(BASE+'data_clinical_patient.txt', sep='\t', skiprows=4)
mrna = pd.read_csv(BASE+'data_mrna_illumina_microarray.txt', sep='\t')

# ERBB2 / CDH1 expression (microarray log-intensity)
def gene_series(symbol):
    row = mrna[mrna['Hugo_Symbol'] == symbol]
    s = row.iloc[0, 2:].astype(float)
    s.name = symbol
    return s

erbb2 = gene_series('ERBB2'); cdh1 = gene_series('CDH1')
expr = pd.DataFrame({'SAMPLE_ID': erbb2.index, 'ERBB2': erbb2.values, 'CDH1': cdh1.values})

clin = samp.merge(pat, on='PATIENT_ID', how='left')
df = clin.merge(expr, on='SAMPLE_ID', how='inner')
log('=== METABRIC merged cohort:', len(df), 'samples with mRNA ===')

# ── Define HER2 class from IHC, then G1-G4 by cohort-median ERBB2 ───────────────
df['her2_class'] = df['HER2_STATUS'].map({'Negative': 'Negative', 'Positive': 'Positive'})
ds = df[df['her2_class'].notna() & df['ERBB2'].notna()].copy()
MED = ds['ERBB2'].median()
log(f'Analytic cohort (HER2 status + mRNA): n={len(ds)}; ERBB2 cohort median = {MED:.3f} (microarray log-intensity)')

ds['group'] = np.select(
    [(ds.her2_class=='Negative') & (ds.ERBB2 <  MED),
     (ds.her2_class=='Negative') & (ds.ERBB2 >= MED),
     (ds.her2_class=='Positive') & (ds.ERBB2 <  MED),
     (ds.her2_class=='Positive') & (ds.ERBB2 >= MED)],
    ['G1','G2','G3','G4'], default='NA')
for g in ['G1','G2','G3','G4']:
    log(f'  {g}: n={int((ds.group==g).sum())}')

# Convenience flags
ds['is_ILC']  = (ds['ONCOTREE_CODE'] == 'ILC')                       # pure ILC
ds['is_ILC_incl_mixed'] = ds['ONCOTREE_CODE'].isin(['ILC','MDLC'])   # + mixed
ds['is_ER_pos'] = (ds['ER_STATUS'] == 'Positive')
ds['is_LumA'] = (ds['CLAUDIN_SUBTYPE'] == 'LumA')
ds['GRADE_num'] = pd.to_numeric(ds['GRADE'], errors='coerce')
ds['AGE'] = pd.to_numeric(ds['AGE_AT_DIAGNOSIS'], errors='coerce')
ds['NODES'] = pd.to_numeric(ds['LYMPH_NODES_EXAMINED_POSITIVE'], errors='coerce')

# =============================================================================
log('\n========== 1. ERBB2 mRNA GRADIENT ACROSS GROUPS ==========')
present = [g for g in ['G1','G2','G3','G4'] if (ds.group==g).sum() > 0]
log(f'Note: groups present = {present} (G3 empty: no IHC-HER2+ tumour falls below the ERBB2 median)')
groups_vals = [ds[ds.group==g]['ERBB2'].dropna().values for g in present]
H, pK = kruskal(*groups_vals)
log(f'Kruskal-Wallis across {present}: H={H:.1f}, p={pK:.2e}')
for g in ['G1','G2','G3','G4']:
    v = ds[ds.group==g]['ERBB2']
    log(f'  {g}: median ERBB2 = {v.median():.3f} (n={v.notna().sum()})')

# =============================================================================
log('\n========== 2. ILC ENRICHMENT G2 vs G1 ==========')
neg = ds[ds.her2_class=='Negative'].copy()
for label, col in [('Pure ILC (ONCOTREE ILC)','is_ILC'),
                   ('ILC incl. mixed (ILC+MDLC)','is_ILC_incl_mixed')]:
    g1 = neg[neg.group=='G1'][col]; g2 = neg[neg.group=='G2'][col]
    ct = [[g2.sum(), (~g2).sum()], [g1.sum(), (~g1).sum()]]
    OR, pF = fisher_exact(ct)
    log(f'{label}: G1={100*g1.mean():.1f}% ({g1.sum()}/{len(g1)}), '
        f'G2={100*g2.mean():.1f}% ({g2.sum()}/{len(g2)}); OR={OR:.2f}, Fisher p={pF:.2e}')

# Decile-ILC monotonic trend (HER2-neg)
neg_e = neg.dropna(subset=['ERBB2']).copy()
neg_e['decile'] = pd.qcut(neg_e['ERBB2'], 10, labels=False, duplicates='drop')
dec = neg_e.groupby('decile')['is_ILC'].mean()
rho, pr = spearmanr(dec.index, dec.values)
log(f'Decile-ILC trend (HER2-neg): Spearman rho={rho:.3f}, p={pr:.2e}')

# =============================================================================
log('\n========== 3. MOLECULAR GRADIENT G1 vs G2 ==========')
for label, col in [('ER positivity','is_ER_pos'), ('PAM50/claudin LumA','is_LumA')]:
    g1 = neg[neg.group=='G1'][col]; g2 = neg[neg.group=='G2'][col]
    ct = [[g2.sum(), (~g2).sum()], [g1.sum(), (~g1).sum()]]
    OR, pF = fisher_exact(ct)
    log(f'{label}: G1={100*g1.mean():.1f}%, G2={100*g2.mean():.1f}%; OR={OR:.2f}, p={pF:.2e}')

log('\nClaudin subtype distribution by group (HER2-neg):')
sub_tab = pd.crosstab(neg['group'], neg['CLAUDIN_SUBTYPE'], normalize='index')*100
log(sub_tab.round(1).to_string())

# =============================================================================
log('\n========== 4. NON-AMPLIFICATION (SNP6) ==========')
log('HER2_SNP6 copy-number status by group:')
snp_tab = pd.crosstab(ds['group'], ds['HER2_SNP6'])
log(snp_tab.to_string())
snp_pct = pd.crosstab(ds['group'], ds['HER2_SNP6'], normalize='index')*100
log('\nRow %:'); log(snp_pct.round(1).to_string())
# G2 vs G1 GAIN/amplification rate
for g in ['G1','G2']:
    sub = ds[(ds.group==g) & ds['HER2_SNP6'].isin(['NEUTRAL','GAIN','LOSS'])]
    gain = (sub['HER2_SNP6']=='GAIN').mean()*100
    log(f'  {g}: SNP6 GAIN(amplified) = {gain:.1f}% (n={len(sub)})')
g1s = ds[(ds.group=='G1')]['HER2_SNP6']; g2s = ds[(ds.group=='G2')]['HER2_SNP6']
ct = [[(g2s=='GAIN').sum(), (g2s=='NEUTRAL').sum()],
      [(g1s=='GAIN').sum(), (g1s=='NEUTRAL').sum()]]
OR, pF = fisher_exact(ct)
log(f'G2 vs G1 GAIN-vs-NEUTRAL: OR={OR:.2f}, Fisher p={pF:.2e}')

# =============================================================================
log('\n========== 5. SURVIVAL G2 vs G1 ==========')
neg['OS_t']  = pd.to_numeric(neg['OS_MONTHS'], errors='coerce')
neg['OS_e']  = neg['OS_STATUS'].map(lambda x: 1 if str(x).startswith('1') else (0 if str(x).startswith('0') else np.nan))
neg['RFS_t'] = pd.to_numeric(neg['RFS_MONTHS'], errors='coerce')
neg['RFS_e'] = neg['RFS_STATUS'].map(lambda x: 1 if str(x).startswith('1') else (0 if str(x).startswith('0') else np.nan))

surv_results = {}
for tlab, tcol, ecol in [('OS','OS_t','OS_e'), ('RFS','RFS_t','RFS_e')]:
    sub = neg[neg.group.isin(['G1','G2'])].dropna(subset=[tcol,ecol]).copy()
    g1 = sub[sub.group=='G1']; g2 = sub[sub.group=='G2']
    lr = logrank_test(g1[tcol], g2[tcol], g1[ecol], g2[ecol])
    # Univariable Cox
    cph = CoxPHFitter()
    cx = sub[[tcol,ecol]].copy(); cx['G2'] = (sub.group=='G2').astype(int)
    cph.fit(cx, tcol, ecol)
    hr = np.exp(cph.params_['G2']); ci = np.exp(cph.confidence_intervals_.loc['G2'].values)
    pcox = cph.summary.loc['G2','p']
    log(f'[{tlab}] events: G1={int(g1[ecol].sum())}/{len(g1)}, G2={int(g2[ecol].sum())}/{len(g2)}; '
        f'log-rank p={lr.p_value:.2e}')
    log(f'[{tlab}] Univariable Cox (G2 vs G1): HR={hr:.2f} (95% CI {ci[0]:.2f}-{ci[1]:.2f}), p={pcox:.2e}')
    # Multivariable Cox
    mv = sub[[tcol,ecol]].copy()
    mv['G2'] = (sub.group=='G2').astype(int)
    mv['age'] = sub['AGE']; mv['grade'] = sub['GRADE_num']
    mv['ER_pos'] = sub['is_ER_pos'].astype(int); mv['nodes'] = sub['NODES']
    mv = mv.dropna()
    try:
        cphm = CoxPHFitter(); cphm.fit(mv, tcol, ecol)
        hrm = np.exp(cphm.params_['G2']); cim = np.exp(cphm.confidence_intervals_.loc['G2'].values)
        pm = cphm.summary.loc['G2','p']
        log(f'[{tlab}] Multivariable Cox (G2 vs G1, +age/grade/ER/nodes, n={len(mv)}): '
            f'HR={hrm:.2f} (95% CI {cim[0]:.2f}-{cim[1]:.2f}), p={pm:.3f}')
    except Exception as e:
        log(f'[{tlab}] Multivariable Cox failed: {e}')
    surv_results[tlab] = (sub, tcol, ecol, hr, ci, pcox, lr.p_value)

# Continuous ERBB2 within HER2-neg (OS)
sub = neg.dropna(subset=['OS_t','OS_e','ERBB2'])
cph = CoxPHFitter(); cx = sub[['OS_t','OS_e']].copy(); cx['ERBB2'] = sub['ERBB2']
cph.fit(cx,'OS_t','OS_e')
hr=np.exp(cph.params_['ERBB2']); ci=np.exp(cph.confidence_intervals_.loc['ERBB2'].values)
log(f'[OS] Continuous ERBB2 (per unit, HER2-neg): HR={hr:.2f} (95% CI {ci[0]:.2f}-{ci[1]:.2f}), p={cph.summary.loc["ERBB2","p"]:.2e}')

# =============================================================================
#  FIGURE — Independent replication in METABRIC
# =============================================================================
log('\n========== Building figure ==========')
fig = plt.figure(figsize=NS.figsize_double(150))
gs = fig.add_gridspec(3, 2, hspace=0.55, wspace=0.32)

GORDER = ['G1','G2','G3','G4']; GCOL = [NS.PALETTE[g] for g in GORDER]

# (a) ERBB2 gradient
ax = fig.add_subplot(gs[0,0]); NS.add_panel_label(ax,'a')
pcol = [NS.PALETTE[g] for g in present]
parts = ax.violinplot(groups_vals, positions=range(len(present)), showmedians=True, showextrema=False)
for pc,c in zip(parts['bodies'],pcol):
    pc.set_facecolor(c); pc.set_alpha(0.7); pc.set_edgecolor('none')
parts['cmedians'].set_color('black'); parts['cmedians'].set_linewidth(1.2)
ax.axhline(MED, color=NS.PALETTE['median_line'], lw=0.8, ls='--', alpha=0.5)
ax.set_xticks(range(len(present))); ax.set_xticklabels(present)
ax.set_ylabel('ERBB2 mRNA (microarray)'); ax.set_xlabel('Group')
ax.text(0.98,0.02,f'Kruskal-Wallis\nP = {pK:.1e}', transform=ax.transAxes,
        ha='right', va='bottom', fontsize=5.5, color=NS.PALETTE['annotation'])

# (b) ILC enrichment G1 vs G2
ax = fig.add_subplot(gs[0,1]); NS.add_panel_label(ax,'b')
g1i = neg[neg.group=='G1']['is_ILC']; g2i = neg[neg.group=='G2']['is_ILC']
vals=[100*g1i.mean(),100*g2i.mean()]
ax.bar([0,1], vals, color=[NS.PALETTE['G1'],NS.PALETTE['G2']], width=0.6, edgecolor='white')
for i,(v,nn) in enumerate(zip(vals,[g1i,g2i])):
    ax.text(i, v+0.4, f'{v:.1f}%\n(n={nn.sum()}/{len(nn)})', ha='center', fontsize=5.5)
OR,pF = fisher_exact([[g2i.sum(),(~g2i).sum()],[g1i.sum(),(~g1i).sum()]])
NS.add_significance_bracket(ax,0,1,max(vals)*1.18,pF,height=max(vals)*0.04)
ax.set_xticks([0,1]); ax.set_xticklabels(['N-Low','N-High'])
ax.set_ylabel('Pure ILC (%)'); ax.set_ylim(0,max(vals)*1.5)
ax.set_xlabel(f'OR = {OR:.2f}')

# (c) SNP6 amplification status by group
ax = fig.add_subplot(gs[1,0]); NS.add_panel_label(ax,'c')
snp_order=['NEUTRAL','GAIN','LOSS']
snp_cols={'NEUTRAL':'#0072B2','GAIN':'#D55E00','LOSS':'#56B4E9'}
bottom=np.zeros(4)
for st in snp_order:
    vals=[100*(ds[ds.group==g]['HER2_SNP6']==st).mean() for g in GORDER]
    ax.bar(range(4), vals, bottom=bottom, label=st, color=snp_cols[st], edgecolor='white', width=0.7)
    bottom+=np.array(vals)
ax.set_xticks(range(4)); ax.set_xticklabels(GORDER)
ax.set_ylabel('SNP6 HER2 CN status (%)'); ax.set_ylim(0,100)
ax.legend(fontsize=5.5, loc='lower right', ncol=3)
ax.set_xlabel('Group')

# (d) Claudin subtype by group (HER2-neg)
ax = fig.add_subplot(gs[1,1]); NS.add_panel_label(ax,'d')
sub_order=['LumA','LumB','Her2','Basal','claudin-low','Normal']
sub_cols={'LumA':'#E69F00','LumB':'#F0E442','Her2':'#009E73','Basal':'#D55E00','claudin-low':'#7B2D8B','Normal':'#BBBBBB'}
bottom=np.zeros(2); xs=['G1','G2']
for st in sub_order:
    vals=[100*(neg[neg.group==g]['CLAUDIN_SUBTYPE']==st).mean() for g in xs]
    ax.bar(range(2), vals, bottom=bottom, label=st, color=sub_cols[st], edgecolor='white', width=0.55)
    bottom+=np.array(vals)
ax.set_xticks(range(2)); ax.set_xticklabels(xs)
ax.set_ylabel('Intrinsic subtype (%)'); ax.set_ylim(0,100)
ax.legend(fontsize=5, loc='center left', bbox_to_anchor=(1.0,0.5))
ax.set_xlabel('Group')

# (e) KM OS  (f) KM RFS
for idx,(tlab,row) in enumerate([('OS',2),('RFS',2)]):
    ax = fig.add_subplot(gs[2,idx]); NS.add_panel_label(ax,'e' if idx==0 else 'f')
    sub,tcol,ecol,hr,ci,pcox,lrp = surv_results[tlab]
    kmf=KaplanMeierFitter()
    for g in ['G1','G2']:
        m=sub.group==g
        kmf.fit(sub[m][tcol], sub[m][ecol], label=g)
        kmf.plot_survival_function(ax=ax, ci_show=True, color=NS.PALETTE[g], lw=1.2)
    ax.set_xlabel('Months'); ax.set_ylabel(f'{tlab} probability')
    ax.set_ylim(0,1.02); ax.legend(fontsize=6, loc='lower left')
    ax.text(0.98,0.98,f'HR = {hr:.2f}\n({ci[0]:.2f}-{ci[1]:.2f})\nlog-rank P = {lrp:.1e}',
            transform=ax.transAxes, ha='right', va='top', fontsize=5.5, color=NS.PALETTE['annotation'])

NS.save_figure(fig,'fig_metabric_validation', formats=('pdf','png'))
plt.close(fig)
log('\nFigure saved: fig_metabric_validation.pdf/.png')

with open('metabric_validation_results.txt','w',encoding='utf-8') as f:
    f.write('\n'.join(_log_lines))
print('\nResults written to metabric_validation_results.txt')
