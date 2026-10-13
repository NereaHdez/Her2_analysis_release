"""
Supplementary metastatic-context analysis: does the ERBB2-luminal axis persist
in metastatic breast cancer? (MBC Project, RNA-seq, n~158).

No PAM50 available -> test luminal axis via ER status + canonical luminal gene
expression (ESR1, GATA3, FOXA1) and proliferation (MKI67) across the median
ERBB2 split within HER2-negative metastatic samples.
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu, fisher_exact, spearmanr
import nature_style as NS; NS.apply()

BASE='Validaciones extra/brca_mbcproject_2022/'
out=[]
def log(*a):
    s=' '.join(str(x) for x in a); print(s); out.append(s)

samp=pd.read_csv(BASE+'data_clinical_sample.txt',sep='\t',skiprows=4)
mrna=pd.read_csv(BASE+'data_mrna_seq_v2_rsem.txt',sep='\t')
genes=['ERBB2','ESR1','GATA3','FOXA1','MKI67','CDH1']
gmat={}
for g in genes:
    r=mrna[mrna['Hugo_Symbol']==g]
    if len(r):
        s=r.iloc[0,2:].astype(float); gmat[g]=np.log2(s+1)
E=pd.DataFrame(gmat); E.index.name='SAMPLE_ID'; E=E.reset_index()

df=samp.merge(E,on='SAMPLE_ID',how='inner')
log(f'MBC samples with mRNA: {len(df)}')
# HER2 status
df['her2']=df['BX_HER2OVERALL'].map(lambda x:'Negative' if str(x).upper()=='NEGATIVE'
                                    else ('Positive' if str(x).upper()=='POSITIVE' else np.nan))
df['ER']=df['BX_ER'].map(lambda x:'Positive' if str(x).upper()=='POSITIVE'
                         else ('Negative' if str(x).upper()=='NEGATIVE' else np.nan))
df['is_ILC']=df['BX_HISTOLOGY'].isin(['ILC','MIXED_IDLC'])
ds=df[df.her2.notna() & df['ERBB2'].notna()].copy()
log(f'With HER2 status + ERBB2: n={len(ds)} (neg={int((ds.her2=="Negative").sum())}, pos={int((ds.her2=="Positive").sum())})')

neg=ds[ds.her2=='Negative'].copy()
MED=neg['ERBB2'].median()
neg['group']=np.where(neg['ERBB2']<MED,'G1','G2')
log(f'HER2-neg metastatic n={len(neg)}; ERBB2 median(log2 RSEM)={MED:.2f}; '
    f'G1={int((neg.group=="G1").sum())} G2={int((neg.group=="G2").sum())}')

log('\n=== Luminal axis across G1/G2 (metastatic) ===')
# ER prevalence
g1e=neg[neg.group=='G1']['ER'].eq('Positive'); g2e=neg[neg.group=='G2']['ER'].eq('Positive')
g1e=g1e[neg[neg.group=='G1']['ER'].notna()]; g2e=g2e[neg[neg.group=='G2']['ER'].notna()]
if len(g1e)>3 and len(g2e)>3:
    OR,p=fisher_exact([[g2e.sum(),(~g2e).sum()],[g1e.sum(),(~g1e).sum()]])
    log(f'ER+: G1={100*g1e.mean():.0f}%(n={len(g1e)}) G2={100*g2e.mean():.0f}%(n={len(g2e)}); OR={OR:.2f} p={p:.3f}')

log('\nLuminal/proliferation gene expression (log2 RSEM), G1 vs G2 (MWU):')
for g in ['ESR1','GATA3','FOXA1','MKI67','CDH1']:
    if g not in neg: continue
    a=neg[neg.group=='G1'][g].dropna(); b=neg[neg.group=='G2'][g].dropna()
    p=mannwhitneyu(a,b).pvalue
    log(f'  {g}: G1 med={a.median():.2f} G2 med={b.median():.2f}; p={p:.3f}')

log('\nERBB2 vs luminal-gene correlation within HER2-neg metastatic (Spearman):')
for g in ['ESR1','GATA3','FOXA1']:
    if g not in neg: continue
    d=neg.dropna(subset=['ERBB2',g])
    rho,p=spearmanr(d['ERBB2'],d[g])
    log(f'  ERBB2~{g}: rho={rho:.2f}, p={p:.3f} (n={len(d)})')

# ── compact supplementary figure ─────────────────────────────────────────────
fig,axes=plt.subplots(1,3,figsize=NS.figsize_double(55)); fig.subplots_adjust(wspace=0.42)
# (a) ESR1 by group
ax=axes[0]; NS.add_panel_label(ax,'a')
dd=[neg[neg.group=='G1']['ESR1'].dropna(),neg[neg.group=='G2']['ESR1'].dropna()]
parts=ax.violinplot(dd,positions=[0,1],showmedians=True,showextrema=False)
for pc,c in zip(parts['bodies'],[NS.PALETTE['G1'],NS.PALETTE['G2']]):
    pc.set_facecolor(c); pc.set_alpha(.7); pc.set_edgecolor('none')
parts['cmedians'].set_color('black')
ax.set_xticks([0,1]); ax.set_xticklabels(['N-Low','N-High']); ax.set_ylabel('ESR1 mRNA (log2 RSEM)')
p=mannwhitneyu(dd[0],dd[1]).pvalue; ax.set_title(f'ESR1  P={p:.3f}',fontsize=7)
ax.set_xlabel('HER2-neg metastatic')
# (b) ERBB2 vs ESR1 scatter
ax=axes[1]; NS.add_panel_label(ax,'b')
d=neg.dropna(subset=['ERBB2','ESR1'])
ax.scatter(d['ERBB2'],d['ESR1'],s=6,alpha=.5,color=NS.PALETTE['G2'],edgecolor='none')
rho,p=spearmanr(d['ERBB2'],d['ESR1'])
ax.set_xlabel('ERBB2 mRNA (log2 RSEM)'); ax.set_ylabel('ESR1 mRNA (log2 RSEM)')
ax.set_title(f'rho={rho:.2f}, P={p:.3f}',fontsize=7)
# (c) ER+ prevalence
ax=axes[2]; NS.add_panel_label(ax,'c')
vals=[100*g1e.mean(),100*g2e.mean()]
ax.bar([0,1],vals,color=[NS.PALETTE['G1'],NS.PALETTE['G2']],width=.6,edgecolor='white')
ax.set_xticks([0,1]); ax.set_xticklabels(['N-Low','N-High']); ax.set_ylabel('ER+ (%)'); ax.set_ylim(0,105)
ax.set_title('ER positivity',fontsize=7); ax.set_xlabel('HER2-neg metastatic')
NS.save_figure(fig,'figS_metastatic_mbc',formats=('pdf','png'))
plt.close(fig)
log('\nFigure saved: figS_metastatic_mbc.pdf/png')

with open('mbc_metastatic_results.txt','w',encoding='utf-8') as f: f.write('\n'.join(out))
print('written mbc_metastatic_results.txt')
