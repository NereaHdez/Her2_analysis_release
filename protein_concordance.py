"""
Protein-anchored concordance: treat HER2 protein (RPPA) as the functional readout
and ask where IHC HER2 status disagrees with it, and whether ERBB2 mRNA captures
the discordant (IHC-negative / protein-high) compartment.

MAIN (n with IHC + protein): IHC<->protein discordance + mRNA capture.
SUPP (500 excluded): applicability where IHC is missing (473) or equivocal (25).
"""
import warnings; warnings.filterwarnings('ignore')
import sys; sys.path.insert(0,'tcga_pipeline')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score
from common import load_data
import nature_style as NS; NS.apply()
FIG='her2_lnbi_paper/figures/'

ctx=load_data(); df=ctx['df']; ds=ctx['ds']; rppa=ctx['rppa_d']
MED=ctx['MEDIAN_ERBB2']
_g=pd.read_csv('erbb2_gistic_cna.csv'); _g.columns=['pid','gistic']
ds=ds.merge(_g,on='pid',how='left')

# ---- protein reference from HER2-positive (IHC) ----
pos=ds[(ds.her2_class=='Positive')&ds.HER2.notna()]['HER2']
THR=pos.quantile(0.25)          # lower quartile of bona-fide HER2-positive protein
THR_med=pos.median()
print(f'HER2-positive protein: median={THR_med:.2f}, Q1(threshold)={THR:.2f} (n={len(pos)})')

mc=ds[ds.HER2.notna()&ds.ERBB2_log2.notna()].copy()   # IHC-known w/ protein+mRNA
mc['prot_high']=mc.HER2>=THR
neg=mc[mc.her2_class=='Negative']; posg=mc[mc.her2_class=='Positive']
print(f'\\nCohort with IHC+protein+mRNA: n={len(mc)} (neg={len(neg)}, pos={len(posg)})')

# ---- concordance IHC vs protein ----
print('\\n=== IHC status x protein status (HER2-pos protein Q1 cut) ===')
ct=pd.crosstab(mc.her2_class, mc.prot_high.map({True:'protein-high',False:'protein-low'}))
print(ct.to_string())
disc_neg = neg.prot_high.mean()*100   # IHC-neg but protein-high
disc_pos = (~posg.prot_high).mean()*100 # IHC-pos but protein-low
print(f'\\nIHC-NEGATIVE but protein-high: {disc_neg:.0f}% ({neg.prot_high.sum()}/{len(neg)})')
print(f'IHC-POSITIVE but protein-low:  {disc_pos:.0f}% ({(~posg.prot_high).sum()}/{len(posg)})')
# of IHC-neg/protein-high, how many mRNA-high
dh=neg[neg.prot_high]
print(f'IHC-neg/protein-high that are ERBB2 mRNA-high: {100*(dh.ERBB2_log2>=MED).mean():.0f}% (n={len(dh)})')
_luma=100*(dh.Subtype=='BRCA_LumA').mean(); _er=100*(dh.er_ihc_status=='Positive').mean()
print(f'   their PAM50 LumA: {_luma:.0f}%, ER+: {_er:.0f}%')

# ---- does mRNA capture protein-high (within IHC-neg)? ----
y=neg.prot_high.astype(int)
auc=roc_auc_score(y, neg.ERBB2_log2)
print(f'\\nERBB2 mRNA -> protein-high within IHC-negative: AUC={auc:.3f} (n={len(neg)}, pos={y.sum()})')

# =====================================================================
# FIGURE: scatter mRNA vs protein, coloured by IHC status
# =====================================================================
fig=plt.figure(figsize=NS.figsize_double(66))
gs=fig.add_gridspec(1,3,wspace=0.42,width_ratios=[1.5,0.85,0.8])
cmap={'Negative':NS.PALETTE['G1'],'Positive':NS.PALETTE['G4']}

# panel a: scatter mRNA vs protein, by IHC status; amplified (GISTIC=2) ringed
ax=fig.add_subplot(gs[0,0]); NS.add_panel_label(ax,'a',x=-0.16)
for cls,lab in [('Negative','IHC-negative'),('Positive','IHC-positive')]:
    s=mc[mc.her2_class==cls]
    ax.scatter(s.ERBB2_log2,s.HER2,s=7,alpha=0.4,color=cmap[cls],edgecolor='none',label=lab,rasterized=True)
amp=mc[mc.gistic>=2]
ax.scatter(amp.ERBB2_log2,amp.HER2,s=18,facecolor='none',edgecolor='black',lw=0.5,
           label='high-amplified (GISTIC=2)',rasterized=True)
ax.axhline(THR,color='#333',lw=0.8,ls='--'); ax.axvline(MED,color=NS.PALETTE['median_line'],lw=0.8,ls=':')
ax.text(ax.get_xlim()[1],THR,' HER2+ protein Q1',va='bottom',ha='right',fontsize=5.5,color='#333',
        zorder=10,bbox=dict(facecolor='white',edgecolor='none',alpha=0.85,pad=1.5))
ax.set_xlabel('ERBB2 mRNA [log$_2$(CPM+1)]'); ax.set_ylabel('HER2 protein (RPPA log$_2$-ratio)')
ax.legend(fontsize=5,loc='upper left')

# panel b: protein distribution by IHC status
ax=fig.add_subplot(gs[0,1]); NS.add_panel_label(ax,'b',x=-0.28)
parts=ax.violinplot([neg.HER2.dropna(),posg.HER2.dropna()],positions=[0,1],showmedians=True,showextrema=False)
for pc,c in zip(parts['bodies'],[cmap['Negative'],cmap['Positive']]):
    pc.set_facecolor(c); pc.set_alpha(.7); pc.set_edgecolor('none')
parts['cmedians'].set_color('black')
ax.axhline(THR,color='#333',lw=0.8,ls='--')
ax.set_xticks([0,1]); ax.set_xticklabels(['IHC-neg','IHC-pos'])
ax.set_ylabel('HER2 protein (RPPA)')
ax.set_xlabel(f'{disc_neg:.0f}% IHC-neg\nin HER2+ band')

# panel c: copy-number of the IHC-neg/protein-high discordant cases
ax=fig.add_subplot(gs[0,2]); NS.add_panel_label(ax,'c',x=-0.3)
dhc=dh.dropna(subset=['gistic'])
seg=[('Diploid / loss', (dhc.gistic<=0).mean()*100, '#0072B2'),
     ('Low-level gain', (dhc.gistic==1).mean()*100, '#E69F00'),
     ('High amplification', (dhc.gistic==2).mean()*100, '#D55E00')]
bottom=0
for lab,v,c in seg:
    ax.bar(0,v,bottom=bottom,color=c,width=0.6,edgecolor='white',lw=0.4,label=lab)
    if v>=5: ax.text(0,bottom+v/2,f'{v:.0f}%',ha='center',va='center',fontsize=6,color='white',fontweight='bold')
    bottom+=v
ax.set_xticks([]); ax.set_ylim(0,100); ax.set_ylabel('IHC-neg / protein-high (%)')
ax.set_xlabel('96% FISH-negative')
ax.legend(fontsize=5,loc='lower center',bbox_to_anchor=(0.5,1.01))
NS.save_figure(fig,'fig_protein_concordance',figures_dir=FIG,formats=('pdf','png')); plt.close(fig)
print('\\nsaved fig_protein_concordance.pdf/png')

# =====================================================================
# SUPPLEMENTARY: the 500 excluded
# =====================================================================
print('\\n=== SUPPLEMENTARY: 500 IHC-unclassifiable ===')
excl=df[df.her2_class.isna()].merge(rppa[['pid','HER2']],on='pid',how='left')
excl['missing_ihc']=excl.her2_ihc_score.isna()
miss=excl[excl.missing_ihc]; equiv=excl[~excl.missing_ihc]
print(f'Total excluded: {len(excl)} (missing IHC: {len(miss)}, equivocal IHC2+: {len(equiv)})')
for lab,sub in [('missing-IHC',miss),('equivocal',equiv),('all excluded',excl)]:
    wp=sub[sub.HER2.notna()]
    ph=100*(wp.HER2>=THR).mean() if len(wp) else np.nan
    mh=100*(sub.ERBB2_log2>=MED).mean()
    print(f'  {lab:14s} n={len(sub)}: with protein={len(wp)}, protein-high={ph:.0f}%, mRNA-high={mh:.0f}%')
