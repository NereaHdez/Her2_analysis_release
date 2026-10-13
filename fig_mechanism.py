"""
New Fig 4 = mechanism figure, leading with NON-AMPLIFICATION (the core of the
blind-spot thesis), methylation as secondary support. Saves fig_mechanism.pdf.
Panels: (a) ERBB2 copy-number category by group; (b) 17q12 amplicon high-amp by
gene; (c) ERBB2 promoter methylation by group; (d) promoter beta vs mRNA.
"""
import warnings; warnings.filterwarnings('ignore')
import sys; sys.path.insert(0,'tcga_pipeline')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from common import load_data, DATA_DIR
import nature_style as NS; NS.apply()
FIG='her2_lnbi_paper/figures/'
CNA='brca_tcga_pan_can_atlas_2018/brca_tcga_pan_can_atlas_2018/data_cna.txt'

ds=load_data()['ds']; MED=load_data()['MEDIAN_ERBB2']
groups=['G1','G2','G4']; gcol={g:NS.PALETTE[g] for g in groups}
GLABEL={'G1':'N-Low','G2':'N-High','G3':'P-Low','G4':'P-High'}

# --- CNA ---
CORE=['ERBB2','GRB7','STARD3','MIEN1','PGAP3']
cna=pd.read_csv(CNA,sep='\t')
cna=cna[cna['Hugo_Symbol'].isin(CORE)].set_index('Hugo_Symbol').drop(columns=['Entrez_Gene_Id'])
cna.columns=[c[:12] for c in cna.columns]; cna=cna.T.groupby(level=0).first(); cna.index.name='pid'
d=ds[['pid','group','her2_class','ERBB2_log2']].drop_duplicates('pid').merge(cna.reset_index(),on='pid',how='inner')

# --- methylation ---
betas=pd.read_csv(DATA_DIR+'erbb2_methyl_betas.tsv',sep='\t',index_col=0)
probes=pd.read_csv(DATA_DIR+'erbb2_methyl_probes.csv')
def mt(x):
    v=[int(a) for a in str(x).split(';') if a.strip().lstrip('-').isdigit()]; return min(v,key=abs) if v else np.nan
probes['minTSS']=probes['distToTSS'].apply(mt); probes=probes.set_index('probeID')
st=pd.Series(betas.columns).str[13:15].values; betas=betas[betas.columns[st=='01']]
bt=betas.T.copy(); bt.index=bt.index.str[:12]; bt=bt.groupby(level=0).mean()
grp=ds.set_index('pid')[['group','her2_class','ERBB2_log2']]; m=bt.join(grp,how='inner')
isl=[p for p in probes.index if p in bt.columns and probes.loc[p,'CGIposition']=='Island' and abs(probes.loc[p,'minTSS'])<=200]
m['prom']=m[isl].mean(axis=1)

fig=plt.figure(figsize=NS.figsize_double(112))
gs=fig.add_gridspec(2,2,hspace=0.5,wspace=0.34)

# (a) ERBB2 CN category stacked
ax=fig.add_subplot(gs[0,0]); NS.add_panel_label(ax,'a',x=-0.18)
cats=[('Neutral / loss',lambda s:(s<=0),'#0072B2'),('Low-level gain',lambda s:(s==1),'#E69F00'),
      ('High-level amplification',lambda s:(s==2),'#D55E00')]
gx=np.arange(len(groups)); bottom=np.zeros(len(groups))
for lab,fn,c in cats:
    vals=[100*fn(d[d.group==g]['ERBB2']).mean() for g in groups]
    ax.bar(gx,vals,bottom=bottom,color=c,edgecolor='white',lw=0.4,label=lab,width=0.62)
    for i,v in enumerate(vals):
        if v>=6: ax.text(i,bottom[i]+v/2,f'{v:.0f}',ha='center',va='center',fontsize=5.5,color='white',fontweight='bold')
    bottom+=np.array(vals)
ax.set_xticks(gx); ax.set_xticklabels([GLABEL[g] for g in groups]); ax.set_ylim(0,100); ax.set_ylabel('ERBB2 copy-number (%)')
ax.legend(fontsize=4.9,loc='lower center',bbox_to_anchor=(0.5,1.01),handlelength=0.9)
ax.set_xlabel('high-level amplification: 4% N-High vs 71% P-High')

# (b) amplicon high-amp by gene
ax=fig.add_subplot(gs[0,1]); NS.add_panel_label(ax,'b',x=-0.16)
bx=np.arange(len(CORE)); w=0.26
for i,g in enumerate(groups):
    vals=[100*(d[d.group==g][gene]==2).mean() for gene in CORE]
    ax.bar(bx+(i-1)*w,vals,w,color=gcol[g],label=GLABEL[g],edgecolor='white',lw=0.3)
ax.set_xticks(bx); ax.set_xticklabels(CORE,fontstyle='italic',rotation=30,ha='right')
ax.set_ylabel('High-level amplification (%)'); ax.set_ylim(0,100)
ax.legend(fontsize=6,title='Group',loc='upper left',bbox_to_anchor=(0.0,1.0),
          ncol=3,columnspacing=0.6,handlelength=0.8,frameon=False)
ax.set_xlabel('17q12 amplicon co-amplifies in P-High, not N-High')

# (c) promoter methylation by group
ax=fig.add_subplot(gs[1,0]); NS.add_panel_label(ax,'c',x=-0.18)
data=[m[m.group==g]['prom'].dropna().values for g in groups]
parts=ax.violinplot(data,positions=range(len(groups)),showmedians=True,showextrema=False)
for pc,g in zip(parts['bodies'],groups):
    pc.set_facecolor(gcol[g]); pc.set_alpha(.7); pc.set_edgecolor('none')
parts['cmedians'].set_color('black')
ax.set_xticks(range(len(groups))); ax.set_xticklabels([GLABEL[g] for g in groups])
ax.set_ylabel(r'Promoter island $\beta$'); ax.set_ylim(0,max(0.2,m['prom'].max()*1.1))
ax.set_xlabel('promoter unmethylated in all groups')

# (d) promoter beta vs mRNA
ax=fig.add_subplot(gs[1,1]); NS.add_panel_label(ax,'d',x=-0.16)
hn=m[m.her2_class=='Negative'].dropna(subset=['prom','ERBB2_log2'])
ax.scatter(hn['prom'],hn['ERBB2_log2'],s=5,alpha=.4,color=NS.PALETTE['G2'],edgecolor='none')
rho,p=spearmanr(hn['prom'],hn['ERBB2_log2'])
ax.set_xlabel(r'Promoter island $\beta$'); ax.set_ylabel('ERBB2 mRNA [log$_2$(CPM+1)]')
ax.set_title(f'HER2-neg: $\\rho$={rho:.2f}, P={p:.3f}',fontsize=7)
NS.save_figure(fig,'fig_mechanism',figures_dir=FIG,formats=('pdf','png')); plt.close(fig)
print('fig_mechanism done; promoter island probes:',len(isl))
