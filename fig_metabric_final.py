"""
METABRIC validation figure (honest, luminal-axis reframe).

Panels:
  a  ERBB2 mRNA gradient G1/G2/G4 (METABRIC microarray)
  b  Luminal molecular gradient G1->G2 (ER+, LumA up; Basal down) - robust replication
  c  SNP6 HER2 copy-number status by group - non-amplification
  d  Cross-platform: ILC-vs-IDC ERBB2 effect size collapses within LumA in BOTH
     TCGA (RNA-seq) and METABRIC (microarray)  => ILC is a subtype-composition effect
  e  Kaplan-Meier OS G1 vs G2 (METABRIC, 30-yr follow-up)
  f  Time-window HR (G2 vs G1): early benefit -> late reversal (crossing hazards),
     reconciling METABRIC with SCAN-B (HR 0.64 over shorter contemporary follow-up)
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import kruskal, mannwhitneyu, fisher_exact
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test
import nature_style as NS
NS.apply()
from generate_npj_figures import load_data

BASE='Validaciones extra/brca_metabric/'

# ── METABRIC ────────────────────────────────────────────────────────────────
samp=pd.read_csv(BASE+'data_clinical_sample.txt',sep='\t',skiprows=4)
pat =pd.read_csv(BASE+'data_clinical_patient.txt',sep='\t',skiprows=4)
mrna=pd.read_csv(BASE+'data_mrna_illumina_microarray.txt',sep='\t')
e=mrna[mrna.Hugo_Symbol=='ERBB2'].iloc[0,2:].astype(float)
M=samp.merge(pat,on='PATIENT_ID',how='left').merge(
    pd.DataFrame({'SAMPLE_ID':e.index,'ERBB2':e.values}),on='SAMPLE_ID',how='inner')
M=M[M.HER2_STATUS.isin(['Negative','Positive'])&M.ERBB2.notna()].copy()
MED=M.ERBB2.median()
M['group']=np.select(
    [(M.HER2_STATUS=='Negative')&(M.ERBB2<MED),(M.HER2_STATUS=='Negative')&(M.ERBB2>=MED),
     (M.HER2_STATUS=='Positive')&(M.ERBB2<MED),(M.HER2_STATUS=='Positive')&(M.ERBB2>=MED)],
    ['G1','G2','G3','G4'],default='NA')
M['is_ILC']=M.ONCOTREE_CODE=='ILC'; M['is_ER']=M.ER_STATUS=='Positive'
M['is_LumA']=M.CLAUDIN_SUBTYPE=='LumA'; M['is_Basal']=M.CLAUDIN_SUBTYPE=='Basal'
Mneg=M[M.HER2_STATUS=='Negative'].copy()

# ── TCGA (for panel d cross-platform) ───────────────────────────────────────
_,ds,_=load_data()
T=ds[ds.her2_class=='Negative'].copy()
T['is_ILC']=T.histologic_type=='Infiltrating Lobular Carcinoma'
T['is_LumA']=T.Subtype=='BRCA_LumA'

def rbc(ilc,idc):
    """signed rank-biserial: +ve => ILC ranks higher than IDC."""
    ilc=ilc.dropna(); idc=idc.dropna()
    if len(ilc)<6 or len(idc)<6: return np.nan,np.nan
    U=mannwhitneyu(ilc,idc).statistic; p=mannwhitneyu(ilc,idc).pvalue
    return 2*U/(len(ilc)*len(idc))-1, p

# effect sizes
eff={}
eff['TCGA_all'] =rbc(T[T.is_ILC].ERBB2_log2, T[~T.is_ILC].ERBB2_log2)
eff['TCGA_LumA']=rbc(T[T.is_LumA&T.is_ILC].ERBB2_log2, T[T.is_LumA&~T.is_ILC].ERBB2_log2)
eff['MB_all']  =rbc(Mneg[Mneg.is_ILC].ERBB2, Mneg[(Mneg.ONCOTREE_CODE=='IDC')].ERBB2)
eff['MB_LumA'] =rbc(Mneg[Mneg.is_LumA&Mneg.is_ILC].ERBB2, Mneg[Mneg.is_LumA&(Mneg.ONCOTREE_CODE=='IDC')].ERBB2)

# ── Figure ───────────────────────────────────────────────────────────────────
fig=plt.figure(figsize=(NS.DOUBLE_COL, NS.DOUBLE_COL*0.64))
gs=fig.add_gridspec(2,3,hspace=0.62,wspace=0.38)
present=[g for g in ['G1','G2','G4'] if (M.group==g).sum()>0]

# (a) gradient
ax=fig.add_subplot(gs[0,0]); NS.add_panel_label(ax,'a',x=-0.18)
gv=[M[M.group==g].ERBB2.values for g in present]
parts=ax.violinplot(gv,positions=range(len(present)),showmedians=True,showextrema=False)
for pc,g in zip(parts['bodies'],present):
    pc.set_facecolor(NS.PALETTE[g]); pc.set_alpha(0.7); pc.set_edgecolor('none')
parts['cmedians'].set_color('black'); parts['cmedians'].set_linewidth(1.2)
ax.axhline(MED,color=NS.PALETTE['median_line'],lw=0.8,ls='--',alpha=0.5)
H,pK=kruskal(*gv)
_GL={'G1':'N-Low','G2':'N-High','G4':'P-High'}
ax.set_xticks(range(len(present))); ax.set_xticklabels([_GL[g] for g in present])
ax.set_ylabel('ERBB2 mRNA (microarray)'); ax.set_xlabel('Group (METABRIC)')
ax.text(0.97,0.03,f'Kruskal–Wallis\nP < 1e-300',transform=ax.transAxes,ha='right',va='bottom',
        fontsize=5.5,color=NS.PALETTE['annotation'])

# (b) luminal gradient G1->G2 grouped bars
ax=fig.add_subplot(gs[0,1]); NS.add_panel_label(ax,'b',x=-0.22)
cats=[('ER+','is_ER'),('Luminal A','is_LumA'),('Basal','is_Basal')]
x=np.arange(len(cats)); w=0.38
g1v=[100*Mneg[Mneg.group=='G1'][c].mean() for _,c in cats]
g2v=[100*Mneg[Mneg.group=='G2'][c].mean() for _,c in cats]
ax.bar(x-w/2,g1v,w,color=NS.PALETTE['G1'],label='N-Low',edgecolor='white',lw=.3)
ax.bar(x+w/2,g2v,w,color=NS.PALETTE['G2'],label='N-High',edgecolor='white',lw=.3)
for i,(_,c) in enumerate(cats):
    a=Mneg[Mneg.group=='G1'][c]; b=Mneg[Mneg.group=='G2'][c]
    OR,p=fisher_exact([[b.sum(),(~b).sum()],[a.sum(),(~a).sum()]])
    sym='***' if p<1e-3 else ('**' if p<1e-2 else ('*' if p<0.05 else 'ns'))
    ax.text(i,max(g1v[i],g2v[i])+3,sym,ha='center',fontsize=7,fontweight='bold')
ax.set_xticks(x); ax.set_xticklabels([c for c,_ in cats])
ax.set_ylabel('Prevalence (%)'); ax.set_ylim(0,105); ax.legend(fontsize=6,loc='upper right')
ax.set_xlabel('Luminal axis replicates (METABRIC)')

# (c) SNP6
ax=fig.add_subplot(gs[0,2]); NS.add_panel_label(ax,'c',x=-0.22)
order=['NEUTRAL','GAIN','LOSS']; col={'NEUTRAL':'#0072B2','GAIN':'#D55E00','LOSS':'#56B4E9'}
gg=['G1','G2','G4']; gg_labels=['N-Low','N-High','P-High']; bottom=np.zeros(len(gg))
for st in order:
    v=[100*(M[M.group==g].HER2_SNP6==st).mean() for g in gg]
    ax.bar(range(len(gg)),v,bottom=bottom,label=st,color=col[st],edgecolor='white',width=.7); bottom+=np.array(v)
ax.set_xticks(range(len(gg))); ax.set_xticklabels(gg_labels)
ax.set_ylabel('SNP6 HER2 CN status (%)'); ax.set_ylim(0,110)
ax.legend(fontsize=5.5,ncol=3,loc='lower center',bbox_to_anchor=(0.5,1.01),frameon=False)
ax.set_xlabel('N-High mostly non-amplified')

# (d) cross-platform within-LumA collapse
ax=fig.add_subplot(gs[1,0]); NS.add_panel_label(ax,'d',x=-0.18)
labels=['TCGA\n(RNA-seq)','METABRIC\n(microarray)']
allv=[eff['TCGA_all'][0],eff['MB_all'][0]]; allp=[eff['TCGA_all'][1],eff['MB_all'][1]]
lumv=[eff['TCGA_LumA'][0],eff['MB_LumA'][0]]; lump=[eff['TCGA_LumA'][1],eff['MB_LumA'][1]]
x=np.arange(2); w=0.38
ax.bar(x-w/2,allv,w,color='#7B2D8B',label='All HER2-neg',edgecolor='white',lw=.3)
ax.bar(x+w/2,lumv,w,color='#cba0d4',label='Within Luminal A',edgecolor='white',lw=.3)
for i in range(2):
    for xx,v,p in [(x[i]-w/2,allv[i],allp[i]),(x[i]+w/2,lumv[i],lump[i])]:
        sym='***' if p<1e-3 else ('**' if p<1e-2 else ('*' if p<0.05 else 'ns'))
        ax.text(xx,v+0.02 if v>=0 else v-0.05,sym,ha='center',fontsize=6,
                fontweight='bold',color='#222' if sym!='ns' else '#888')
ax.axhline(0,color='#333',lw=0.6)
ax.set_xticks(x); ax.set_xticklabels(labels)
ax.set_ylabel('ILC vs IDC ERBB2\n(rank-biserial r)'); ax.legend(fontsize=5.5,loc='upper right')
ax.set_xlabel('ILC effect collapses within LumA (both platforms)')

# (e) KM OS
ax=fig.add_subplot(gs[1,1]); NS.add_panel_label(ax,'e',x=-0.18)
Mneg['OS_t']=pd.to_numeric(Mneg.OS_MONTHS,errors='coerce')
Mneg['OS_e']=Mneg.OS_STATUS.map(lambda x:1 if str(x).startswith('1') else (0 if str(x).startswith('0') else np.nan))
sub=Mneg[Mneg.group.isin(['G1','G2'])].dropna(subset=['OS_t','OS_e'])
kmf=KaplanMeierFitter()
_LM={'G1':'N-Low','G2':'N-High'}
for g in ['G1','G2']:
    m=sub.group==g; kmf.fit(sub[m].OS_t,sub[m].OS_e,label=_LM[g])
    kmf.plot_survival_function(ax=ax,ci_show=True,color=NS.PALETTE[g],lw=1.2)
lr=logrank_test(sub[sub.group=='G1'].OS_t,sub[sub.group=='G2'].OS_t,
                sub[sub.group=='G1'].OS_e,sub[sub.group=='G2'].OS_e)
ax.set_xlabel('Months'); ax.set_ylabel('OS probability'); ax.set_ylim(0,1.02); ax.legend(fontsize=6,loc='lower left')
ax.text(0.97,0.97,f'log-rank P = {lr.p_value:.2f}\n(30-yr follow-up)',transform=ax.transAxes,
        ha='right',va='top',fontsize=5.5,color=NS.PALETTE['annotation'])

# (f) time-window HR
ax=fig.add_subplot(gs[1,2]); NS.add_panel_label(ax,'f',x=-0.22)
def hr_window(cap=None,landmark=None):
    d=sub.copy()
    if landmark is not None:
        d=d[d.OS_t>landmark]
    if cap is not None:
        d=d.assign(e=np.where(d.OS_t>cap,0,d.OS_e),t=np.minimum(d.OS_t,cap))
    else:
        d=d.assign(e=d.OS_e,t=d.OS_t)
    X=d[['t','e']].copy(); X['G2']=(d.group=='G2').astype(int)
    c=CoxPHFitter(); c.fit(X,'t','e')
    return np.exp(c.params_['G2']),np.exp(c.confidence_intervals_.loc['G2'].values)
windows=[('0–5 yr',dict(cap=60)),('0–10 yr',dict(cap=120)),('0–15 yr',dict(cap=180)),
         ('Full FU',dict()),('>5 yr',dict(landmark=60))]
hrs=[];cis=[]
for lab,kw in windows:
    h,ci=hr_window(**kw); hrs.append(h); cis.append(ci)
yy=np.arange(len(windows))[::-1]
for y,h,ci in zip(yy,hrs,cis):
    c='#0072B2' if h<1 else '#D55E00'
    ax.plot([ci[0],ci[1]],[y,y],color=c,lw=1.2); ax.plot(h,y,'o',color=c,ms=4)
ax.axvline(1,color='#333',lw=0.6,ls='--')
ax.set_yticks(yy); ax.set_yticklabels([w[0] for w in windows])
ax.set_xlabel('OS hazard ratio (N-High vs N-Low)'); ax.set_xlim(0.6,1.5)
ax.text(0.5,-0.42,'Early benefit (HR<1) reverses late — reconciles SCAN-B (HR 0.64, shorter FU)',
        transform=ax.transAxes,ha='center',va='top',fontsize=5,color=NS.PALETTE['annotation'])

NS.save_figure(fig,'fig_metabric_validation',formats=('pdf','png'))
plt.close(fig)
print('done. effect sizes:',{k:(round(v[0],3),f'{v[1]:.2g}') for k,v in eff.items()})
