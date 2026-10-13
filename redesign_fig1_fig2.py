"""
Redesigned Fig 1 (concept + data: the algorithm blind spot) and
Fig 2 (integrated molecular fingerprint forest plot), aligned with the
amplification-centric-blind-spot thesis. Overwrites fig1_distribution / fig2_npj.
"""
import warnings; warnings.filterwarnings('ignore')
import sys; sys.path.insert(0,'tcga_pipeline')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy.stats import kruskal
from common import load_data, DATA_DIR
import nature_style as NS; NS.apply()
FIG='her2_lnbi_paper/figures/'

ctx=load_data(); df=ctx['df']; ds=ctx['ds']; MED=ctx['MEDIAN_ERBB2']

# ============================================================ FIG 1
fig=plt.figure(figsize=NS.figsize_double(72))
gs=fig.add_gridspec(1,2,wspace=0.38)

# (a) ERBB2 mRNA continuum by IHC
ax=fig.add_subplot(gs[0,0]); NS.add_panel_label(ax,'a')
def ihc_det(r):
    s=str(r.get('her2_ihc_score','')).strip(); f=str(r.get('her2_fish_status','')).strip()
    if s=='2+': return '2+/ISH+' if f=='Positive' else ('2+/ISH−' if f=='Negative' else None)
    return s if s in ['0','1+','3+'] else None
df2=df.copy(); df2['d']=df2.apply(ihc_det,axis=1)
order=['0','1+','2+/ISH−','2+/ISH+','3+']
data=[df2[df2.d==s]['ERBB2_log2'].dropna().values for s in order]
parts=ax.violinplot(data,positions=range(len(order)),showmedians=True,showextrema=False)
for pc,c in zip(parts['bodies'],NS.IHC_COLORS):
    pc.set_facecolor(c); pc.set_alpha(.75); pc.set_edgecolor('none')
parts['cmedians'].set_color('black'); parts['cmedians'].set_linewidth(1.1)
ax.axhline(MED,color=NS.PALETTE['median_line'],lw=0.8,ls='--',alpha=0.6)
H,p=kruskal(*[d for d in data if len(d)>5])
ax.set_xticks(range(len(order)))
ax.set_xticklabels([f'{s}\n(n={len(data[i])})' for i,s in enumerate(order)],fontsize=5.3)
ax.set_xlabel('IHC HER2 score',labelpad=2); ax.set_ylabel('ERBB2 mRNA [log$_2$(CPM+1)]')
ax.text(0.97,0.03,f'Kruskal–Wallis\nP = {p:.0e}',transform=ax.transAxes,ha='right',va='bottom',
        fontsize=5.3,color=NS.PALETTE['annotation'])

# (b) 2x2 G1-G4 grid with n
ax=fig.add_subplot(gs[0,1]); NS.add_panel_label(ax,'b')
ax.set_xlim(0,2); ax.set_ylim(0,2); ax.axis('off')
n={g:int((ds.group==g).sum()) for g in ['G1','G2','G3','G4']}
cells=[('N-Low','G1',0,0,NS.PALETTE['G1']),('N-High','G2',0,1,NS.PALETTE['G2']),
       ('P-Low','G3',1,0,NS.PALETTE['G3']),('P-High','G4',1,1,NS.PALETTE['G4'])]
for label,g,col,row,c in cells:
    hl = (g=='G2')
    ax.add_patch(Rectangle((col,row),0.98,0.98,facecolor=c,alpha=0.85 if hl else 0.5,
                 edgecolor='#d62728' if hl else 'white',lw=1.8 if hl else 0.5,zorder=2))
    ax.text(col+0.49,row+0.62,label,ha='center',va='center',fontsize=9,fontweight='bold',color='white')
    ax.text(col+0.49,row+0.34,f'n={n[g]}',ha='center',va='center',fontsize=6.5,color='white')
ax.text(-0.06,0.5,'mRNA-low',rotation=90,va='center',ha='center',fontsize=6)
ax.text(-0.06,1.5,'mRNA-high',rotation=90,va='center',ha='center',fontsize=6)
ax.text(0.5,2.08,'HER2-negative',ha='center',fontsize=6); ax.text(1.5,2.08,'HER2-positive',ha='center',fontsize=6)
ax.text(1.0,-0.13,f'split at cohort median ERBB2 = {MED:.2f}',ha='center',fontsize=5.3,color='#666')
NS.save_figure(fig,'fig1_distribution',figures_dir=FIG,formats=('pdf','png')); plt.close(fig)
print('Fig 1 done')

# ============================================================ FIG 2
# odds ratios G2 vs G1
neg=ds[ds.her2_class=='Negative'].copy()
mut=pd.read_csv(DATA_DIR+'TCGA-BRCA.somaticmutation_wxs.tsv.gz',sep='\t',usecols=['gene','Tumor_Sample_Barcode','effect'])
mut['pid']=mut['Tumor_Sample_Barcode'].str[:12]; ns=mut[mut.effect!='synonymous_variant']
seq=set(mut.pid)
def feat_clin(d,fn): return fn(d)
def OR(mask_g2,mask_g1):
    a=mask_g2.sum(); b=(~mask_g2).sum(); c=mask_g1.sum(); dd=(~mask_g1).sum()
    a=max(a,0.5);b=max(b,0.5);c=max(c,0.5);dd=max(dd,0.5)
    orv=(a/b)/(c/dd); se=np.sqrt(1/a+1/b+1/c+1/dd)
    return orv, np.exp(np.log(orv)-1.96*se), np.exp(np.log(orv)+1.96*se)
g1=neg[neg.group=='G1']; g2=neg[neg.group=='G2']
rows=[]
clin=[('ER positive',lambda d:d.er_ihc_status=='Positive'),
      ('PR positive',lambda d:d.pr_ihc_status=='Positive'),
      ('PAM50 Luminal A',lambda d:d.Subtype=='BRCA_LumA'),
      ('ILC histology',lambda d:d.histologic_type=='Infiltrating Lobular Carcinoma'),
      ('PAM50 Basal-like',lambda d:d.Subtype=='BRCA_Basal'),
      ('TNBC',lambda d:(d.er_ihc_status=='Negative')&(d.pr_ihc_status=='Negative'))]
for lab,fn in clin:
    o,lo,hi=OR(fn(g2),fn(g1)); rows.append((lab,o,lo,hi))
muts=['PIK3CA','GATA3','CDH1','TP53']
g2s=set(g2.pid)&seq; g1s=set(g1.pid)&seq
for gene in muts:
    gp=set(ns[ns.gene==gene].pid)
    m2=pd.Series([p in gp for p in g2s]); m1=pd.Series([p in gp for p in g1s])
    o,lo,hi=OR(m2,m1); rows.append((f'{gene} mutation',o,lo,hi))
F=pd.DataFrame(rows,columns=['feat','or','lo','hi']).sort_values('or')

fig=plt.figure(figsize=NS.figsize_double(72))
gs=fig.add_gridspec(1,2,width_ratios=[1.5,0.8],wspace=0.45)
# (a) forest
ax=fig.add_subplot(gs[0,0]); NS.add_panel_label(ax,'a',x=-0.5)
y=np.arange(len(F))
for i,(_,r) in enumerate(F.iterrows()):
    c=NS.PALETTE['G2'] if r['or']>1 else NS.PALETTE['G1']
    ax.plot([r['lo'],r['hi']],[i,i],color=c,lw=1.1,zorder=2)
    ax.plot(r['or'],i,'o',color=c,ms=4,zorder=3)
ax.axvline(1,color='#333',lw=0.7,ls='--')
ax.set_yticks(y); ax.set_yticklabels(F['feat'],fontsize=6.5)
ax.set_xscale('log'); ax.set_xlabel('Odds ratio, N-High vs N-Low (log scale)')
ax.set_xlim(0.05,30)
ax.text(0.02,1.02,'depleted in G2',transform=ax.transAxes,fontsize=5.2,color=NS.PALETTE['G1'],ha='left')
ax.text(0.98,1.02,'enriched in G2',transform=ax.transAxes,fontsize=5.2,color=NS.PALETTE['G2'],ha='right')
# (b) PAM50 stacked
ax=fig.add_subplot(gs[0,1]); NS.add_panel_label(ax,'b',x=-0.35)
pam=['BRCA_LumA','BRCA_LumB','BRCA_Her2','BRCA_Basal','BRCA_Normal']
for i,(label,g) in enumerate([('N-Low','G1'),('N-High','G2')]):
    pv=ds[(ds.group==g)&ds.Subtype.notna()]; bottom=0
    for s in pam:
        v=(pv.Subtype==s).mean()*100
        ax.bar(i,v,bottom=bottom,color=NS.PAM50_COLORS[s],edgecolor='white',lw=0.4,
               label=NS.PAM50_LABELS[s] if i==0 else None,width=0.6)
        if v>6: ax.text(i,bottom+v/2,f'{v:.0f}',ha='center',va='center',fontsize=5.5,color='white',fontweight='bold')
        bottom+=v
ax.set_xticks([0,1]); ax.set_xticklabels(['N-Low','N-High']); ax.set_ylim(0,102)
ax.set_ylabel('PAM50 subtype (%)')
ax.legend(fontsize=4.8,loc='lower center',bbox_to_anchor=(0.5,1.01),ncol=2,columnspacing=0.6,handlelength=0.8)
NS.save_figure(fig,'fig2_npj',figures_dir=FIG,formats=('pdf','png')); plt.close(fig)
print('Fig 2 done'); print(F.round(2).to_string())
