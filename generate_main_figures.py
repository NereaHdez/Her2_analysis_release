"""
Unify main figures 2, 4, 5, 6 under the Nature Portfolio style (nature_style).
Reuses the canonical TCGA pipeline loader (tcga_pipeline/common.load_data) and
the SCAN-B per-sample tables. Overwrites the legacy figure PDFs referenced by
main_npj.tex:  fig2_npj, fig_methylation_erbb2, fig5_npj, fig6_npj
(+ figS_ilc_classifier for the de-emphasised ILC classifier -> supplementary).
"""
import warnings; warnings.filterwarnings('ignore')
import os, sys
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu, fisher_exact, chi2_contingency, spearmanr
from statsmodels.stats.proportion import proportion_confint
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test

sys.path.insert(0, 'tcga_pipeline')
from common import load_data, DATA_DIR
import nature_style as NS; NS.apply()
FIG = os.path.join('her2_lnbi_paper', 'figures', '')

ctx = load_data(); ds = ctx['ds']; MED = ctx['MEDIAN_ERBB2']
print(f'TCGA ds n={len(ds)}, median={MED:.3f}')

def wilson(k, n):
    if n == 0: return 0, 0, 0
    lo, hi = proportion_confint(k, n, method='wilson')
    return 100*k/n, 100*lo, 100*hi

# =============================================================================
# FIG 2 — luminal compartment (ER+/TNBC/ILC ; PAM50 ; mutations)
# =============================================================================
def fig2():
    print('\n[Fig2] molecular profile...')
    fig = plt.figure(figsize=NS.figsize_double(62))
    gs = fig.add_gridspec(1, 3, wspace=0.42, width_ratios=[1.15, 0.8, 1.05])
    GORD = ['G1','G2','G3','G4']

    # (a) receptor/histology proportions
    ax = fig.add_subplot(gs[0,0]); NS.add_panel_label(ax,'a',x=-0.2)
    metrics = {
        'ER+':  lambda s: (s['er_ihc_status']=='Positive'),
        'TNBC': lambda s: ((s['er_ihc_status']=='Negative')&(s['pr_ihc_status']=='Negative')),
        'ILC':  lambda s: (s['histologic_type']=='Infiltrating Lobular Carcinoma'),
    }
    mcol = {'ER+':NS.PALETTE['LumA'], 'TNBC':'#E74C3C', 'ILC':NS.PALETTE['ILC']}
    x = np.arange(4); w = 0.26
    for i,(lab,fn) in enumerate(metrics.items()):
        ys=[]; los=[]; his=[]
        for g in GORD:
            s = fn(ds[ds.group==g]); p,lo,hi = wilson(int(s.sum()), len(s))
            ys.append(p); los.append(p-lo); his.append(hi-p)
        ax.bar(x+(i-1)*w, ys, w, yerr=[los,his], label=lab, color=mcol[lab],
               edgecolor='white', lw=0.3, error_kw=dict(lw=0.6, capsize=1.5))
    ax.set_xticks(x); ax.set_xticklabels(['N-Low','N-High','P-Low','P-High']); ax.set_ylim(0,108)
    ax.set_ylabel('Prevalence (%)'); ax.legend(fontsize=6, ncol=3, loc='upper center',
                                               columnspacing=0.8, handlelength=0.9)
    ax.set_xlabel('Group')

    # (b) PAM50 stacked G1 vs G2
    ax = fig.add_subplot(gs[0,1]); NS.add_panel_label(ax,'b',x=-0.28)
    pam = ['BRCA_LumA','BRCA_LumB','BRCA_Her2','BRCA_Basal','BRCA_Normal']
    for i,(label,g) in enumerate([('N-Low','G1'),('N-High','G2')]):
        pv = ds[(ds.group==g)&ds.Subtype.notna()]; bottom=0
        for s in pam:
            v = (pv.Subtype==s).mean()*100
            ax.bar(i, v, bottom=bottom, color=NS.PAM50_COLORS[s], edgecolor='white', lw=0.4,
                   label=NS.PAM50_LABELS[s] if i==0 else None, width=0.62)
            if v>5: ax.text(i, bottom+v/2, f'{v:.0f}', ha='center', va='center',
                            fontsize=5.5, color='white', fontweight='bold')
            bottom+=v
    g12 = ds[ds.group.isin(['G1','G2'])&ds.Subtype.notna()]
    _,pp,_,_ = chi2_contingency(pd.crosstab(g12.group, g12.Subtype))
    ax.set_xticks([0,1]); ax.set_xticklabels(['N-Low','N-High']); ax.set_ylim(0,102)
    ax.set_ylabel('PAM50 subtype (%)')
    ax.legend(fontsize=5, loc='lower center', bbox_to_anchor=(0.5,1.02), ncol=3,
              columnspacing=0.6, handlelength=0.8)
    ax.set_xlabel(f'$\\chi^2$ P = {pp:.0e}')

    # (c) mutation frequencies G1 vs G2
    ax = fig.add_subplot(gs[0,2]); NS.add_panel_label(ax,'c',x=-0.2)
    mut = pd.read_csv(DATA_DIR+'TCGA-BRCA.somaticmutation_wxs.tsv.gz', sep='\t',
                      usecols=['sample','gene'])
    mut['pid'] = mut['sample'].str[:12]
    genes = ['TP53','PIK3CA','GATA3','CDH1','MAP3K1','KMT2C']
    mset = {g:set(mut[mut.gene==g]['pid']) for g in genes}
    res=[]
    for g in genes:
        for grp in ['G1','G2']:
            pids = set(ds[ds.group==grp]['pid'])
            k = len(pids & mset[g]); n=len(pids)
            res.append((g,grp,100*k/n,k,n))
    R = pd.DataFrame(res, columns=['gene','grp','pct','k','n'])
    y = np.arange(len(genes)); h=0.38
    for grp,off,c in [('G1',h/2,NS.PALETTE['G1']),('G2',-h/2,NS.PALETTE['G2'])]:
        v = [R[(R.gene==g)&(R.grp==grp)]['pct'].iloc[0] for g in genes]
        ax.barh(y+off, v, height=h, color=c, edgecolor='white', lw=0.3, label={'G1':'N-Low','G2':'N-High'}[grp])
    for i,g in enumerate(genes):
        a=R[(R.gene==g)&(R.grp=='G1')].iloc[0]; b=R[(R.gene==g)&(R.grp=='G2')].iloc[0]
        OR,p = fisher_exact([[b.k,b.n-b.k],[a.k,a.n-a.k]])
        sym='***' if p<1e-3 else '**' if p<1e-2 else '*' if p<0.05 else ''
        if sym: ax.text(max(a.pct,b.pct)+1.5, i, sym, va='center', fontsize=6, fontweight='bold')
    ax.set_yticks(y); ax.set_yticklabels(genes, fontstyle='italic'); ax.invert_yaxis()
    ax.set_xlabel('Mutated (%)'); ax.legend(fontsize=6, loc='lower right'); ax.set_xlim(0,72)

    NS.save_figure(fig,'fig2_npj',figures_dir=FIG,formats=('pdf','png')); plt.close(fig)
    print('  Fig2 done.')

# =============================================================================
# FIG 4 — ERBB2 methylation
# =============================================================================
def fig4():
    print('\n[Fig4] methylation...')
    betas = pd.read_csv(DATA_DIR+'erbb2_methyl_betas.tsv', sep='\t', index_col=0)
    probes = pd.read_csv(DATA_DIR+'erbb2_methyl_probes.csv')
    def _min_abs_tss(x):
        vals=[int(v) for v in str(x).split(';') if v.strip().lstrip('-').isdigit()]
        return min(vals,key=abs) if vals else np.nan
    probes['minTSS']=probes['distToTSS'].apply(_min_abs_tss)
    probes=probes.set_index('probeID')
    # primary tumour samples only ('01'); patient-level mean of replicates (matches step16)
    st = pd.Series(betas.columns).str[13:15].values
    betas = betas[betas.columns[st=='01']]
    bt = betas.T.copy(); bt.index = bt.index.str[:12]
    bt = bt.groupby(level=0).mean()
    grp = ds.set_index('pid')['group']
    common = bt.index.intersection(grp.index)
    bt = bt.loc[common]; gp = grp.loc[common]

    # promoter island probes: CGI Island within +/-200 bp of TSS (min |TSS|)
    isl = [p for p in probes.index if p in bt.columns
           and probes.loc[p,'CGIposition']=='Island' and abs(probes.loc[p,'minTSS'])<=200]
    prom = bt[isl].mean(axis=1)

    fig = plt.figure(figsize=NS.figsize_double(58))
    gs = fig.add_gridspec(1,3,wspace=0.42)

    # (a) mean beta vs distance to TSS by group (G1,G2,G4)
    ax = fig.add_subplot(gs[0,0]); NS.add_panel_label(ax,'a',x=-0.2)
    pr = probes.loc[[p for p in probes.index if p in bt.columns]].sort_values('minTSS')
    for g in ['G1','G2','G4']:
        m = gp==g
        mean_beta = bt.loc[m, pr.index].median(axis=0)
        # rolling smooth (window=3) to reduce probe-spacing noise
        smoothed = pd.Series(mean_beta.values).rolling(3, center=True, min_periods=1).mean()
        _alpha = 0.45 if g=='G4' else 1.0
        ax.plot(pr['minTSS'].values, smoothed.values, marker='o', ms=2, lw=1.0,
                color=NS.PALETTE[g], alpha=_alpha, label={'G1':'N-Low','G2':'N-High','G4':'P-High'}.get(g,g))
    ax.axvspan(-200,200,color='#fff2cc',alpha=0.6,zorder=0)
    ax.set_xlabel('Distance to TSS (bp)'); ax.set_ylabel(r'Median methylation ($\beta$)')
    ax.set_ylim(0,1); ax.set_xlim(-2000,2000); ax.legend(fontsize=6, loc='upper right')

    # (b) promoter island beta by group
    ax = fig.add_subplot(gs[0,1]); NS.add_panel_label(ax,'b',x=-0.25)
    gg=['G1','G2','G4']
    data=[prom[gp==g].dropna().values for g in gg]
    parts=ax.violinplot(data,positions=range(len(gg)),showmedians=True,showextrema=False)
    for pc,g in zip(parts['bodies'],gg):
        pc.set_facecolor(NS.PALETTE[g]); pc.set_alpha(.7); pc.set_edgecolor('none')
    parts['cmedians'].set_color('black')
    ax.set_xticks(range(len(gg))); ax.set_xticklabels(['N-Low','N-High','P-High'])
    ax.set_ylabel(r'Promoter island $\beta$'); ax.set_ylim(0, max(0.25, prom.max()*1.15))
    ax.set_xlabel(r'$\beta$ < 0.20 in all groups (unmethylated range)')

    # (c) promoter beta vs ERBB2 mRNA (HER2-neg)
    ax = fig.add_subplot(gs[0,2]); NS.add_panel_label(ax,'c',x=-0.2)
    neg = ds[ds.her2_class=='Negative'].set_index('pid')
    d = pd.DataFrame({'beta':prom, 'mrna':neg['ERBB2_log2']}).dropna()
    ax.scatter(d['beta'],d['mrna'],s=5,alpha=.4,color=NS.PALETTE['G2'],edgecolor='none')
    rho,p=spearmanr(d['beta'],d['mrna'])
    ax.set_xlabel(r'Promoter island $\beta$'); ax.set_ylabel('ERBB2 mRNA [log$_2$(CPM+1)]')
    ax.set_title(f'$\\rho$ = {rho:.2f}, P = {p:.3f}', fontsize=7)

    NS.save_figure(fig,'fig_methylation_erbb2',figures_dir=FIG,formats=('pdf','png')); plt.close(fig)
    print(f'  Fig4 done. (promoter island probes={len(isl)})')

# =============================================================================
# FIG 5 — RPPA within-IHC + CPTAC
# =============================================================================
def fig5():
    print('\n[Fig5] RPPA + CPTAC...')
    fig = plt.figure(figsize=NS.figsize_double(60))
    gs = fig.add_gridspec(1,2,wspace=0.3, width_ratios=[1.5,1])

    # (a) HER2 protein by mRNA split within IHC score
    axa = fig.add_subplot(gs[0,0]); NS.add_panel_label(axa,'a',x=-0.13)
    scores=['0','1+','2+']; labels=['IHC 0','IHC 1+','IHC 2+/ISH$-$']
    pos=0; xticks=[]; xlabels=[]
    for score,lab in zip(scores,labels):
        # HER2-negative only: drops IHC 2+/ISH+ (HER2-positive) from the 2+ panel
        sub = ds[(ds.her2_ihc_score==score)&(ds.her2_class=='Negative')&ds.HER2.notna()&ds.ERBB2_log2.notna()].copy()
        if len(sub)<10: pos+=2.6; continue
        m = sub.ERBB2_log2.median()
        lo = sub[sub.ERBB2_log2<m]['HER2'].dropna(); hi=sub[sub.ERBB2_log2>=m]['HER2'].dropna()
        _,p = mannwhitneyu(hi,lo,alternative='two-sided')
        for vals,xx,c in [(lo,pos,NS.PALETTE['mRNA_low']),(hi,pos+0.9,NS.PALETTE['mRNA_high'])]:
            parts=axa.violinplot([vals.values],positions=[xx],showmedians=True,widths=0.75,showextrema=False)
            parts['bodies'][0].set_facecolor(c); parts['bodies'][0].set_alpha(.75); parts['bodies'][0].set_edgecolor('none')
            parts['cmedians'].set_color('black')
        ymax=max(lo.max(),hi.max())
        sym='***' if p<1e-3 else '**' if p<1e-2 else '*' if p<0.05 else 'ns'
        axa.plot([pos,pos,pos+0.9,pos+0.9],[ymax+0.1,ymax+0.18,ymax+0.18,ymax+0.1],'k-',lw=0.7)
        axa.text(pos+0.45,ymax+0.22,f'{sym}\nP={p:.1e}' if p<0.05 else f'{sym}\nP={p:.2f}',
                 ha='center',fontsize=5,va='bottom')
        xticks+= [pos,pos+0.9]; xlabels+=[f'low\n(n={len(lo)})',f'high\n(n={len(hi)})']
        axa.text(pos+0.45,-0.16,lab,ha='center',va='top',fontsize=6.5,transform=axa.get_xaxis_transform())
        pos+=2.6
    axa.set_xticks(xticks); axa.set_xticklabels(xlabels,fontsize=5.5)
    axa.set_ylabel('HER2 protein (RPPA log$_2$-ratio)')
    axa.text(0.5,1.12,'mRNA-low vs mRNA-high within IHC score',transform=axa.transAxes,ha='center',fontsize=6.5)

    # (b) CPTAC scatter
    axb = fig.add_subplot(gs[0,1]); NS.add_panel_label(axb,'b',x=-0.2)
    cp = pd.read_csv(DATA_DIR+'Supplementary_Data_1_CPTAC.csv')
    cp = cp.dropna(subset=['ERBB2_mRNA','ERBB2_Protein'])
    # CPTAC mRNA is FPKM-UQ (linear); plot on log2(x+1). Spearman rho is unaffected.
    cp['mrna_log2']=np.log2(cp['ERBB2_mRNA']+1)
    axb.scatter(cp['mrna_log2'],cp['ERBB2_Protein'],s=6,alpha=.5,color=NS.PALETTE['G2'],edgecolor='none')
    rho,p=spearmanr(cp['ERBB2_mRNA'],cp['ERBB2_Protein'])
    z=np.polyfit(cp['mrna_log2'],cp['ERBB2_Protein'],1)
    xs=np.linspace(cp['mrna_log2'].min(),cp['mrna_log2'].max(),50)
    axb.plot(xs,np.polyval(z,xs),color='#333',lw=0.9,ls='--')
    axb.set_xlabel('ERBB2 mRNA (log$_2$(FPKM-UQ+1))'); axb.set_ylabel('ERBB2 protein (MS, log$_2$)')
    axb.set_title(f'CPTAC  $\\rho$={rho:.2f}, P={p:.1e}\n(n={len(cp)})',fontsize=7)

    NS.save_figure(fig,'fig5_npj',figures_dir=FIG,formats=('pdf','png')); plt.close(fig)
    print('  Fig5 done.')

# =============================================================================
# FIG 6 — SCAN-B validation (luminal gradient + survival); ILC -> supplementary
# =============================================================================
def fig6():
    print('\n[Fig6] SCAN-B...')
    cl = pd.read_csv('SCAN-B/scanb_clinical.csv')
    gn = pd.read_csv('SCAN-B/scanb_genes.csv')
    gp = gn[~gn['is_replicate']].copy()
    s = cl.merge(gp.drop(columns=['is_replicate']), on='sample_title', how='inner')
    # Group definition: GLOBAL median over ALL primary samples (matches TCGA/METABRIC
    # and the original SCAN-B pipeline), then HER2-neg low/high -> G1/G2.
    MEDG = s['ERBB2'].median()
    def _assign(r):
        if pd.isna(r['her2_class']) or pd.isna(r['ERBB2']): return np.nan
        hi = r['ERBB2'] >= MEDG
        return ('G2' if hi else 'G1') if r['her2_class']=='Negative' else ('G4' if hi else 'G3')
    s['group'] = s.apply(_assign, axis=1)
    s = s[s['group'].isin(['G1','G2'])].copy()
    print(f'  SCAN-B (global median={MEDG:.3f}) HER2-neg n={len(s)}; G1={int((s.group=="G1").sum())} G2={int((s.group=="G2").sum())}')

    fig = plt.figure(figsize=NS.figsize_double(62))
    gs = fig.add_gridspec(1,2,wspace=0.3, width_ratios=[1,1.1])

    # (a) molecular gradient G1 vs G2
    ax = fig.add_subplot(gs[0,0]); NS.add_panel_label(ax,'a',x=-0.16)
    # percentages with notna denominators (matches original SCAN-B pipeline)
    def metric_pct(sub, kind):
        if kind=='ER+':  v=sub['er_status_num']; return 100*(v==1).sum()/v.notna().sum(), (v==1)
        if kind=='Luminal A': v=sub['pam50_subtype']; return 100*(v=='LumA').sum()/v.notna().sum(), (v=='LumA')
        if kind=='TNBC': v=sub['tnbc']; return 100*v.sum()/len(sub), v.astype(bool)
    metrics=['ER+','Luminal A','TNBC']
    x=np.arange(len(metrics)); w=0.38
    g1s=s[s.group=='G1']; g2s=s[s.group=='G2']
    _LM={'G1':'N-Low','G2':'N-High'}
    for grp,sub,off,c in [('G1',g1s,-w/2,NS.PALETTE['G1']),('G2',g2s,w/2,NS.PALETTE['G2'])]:
        ys=[metric_pct(sub,k)[0] for k in metrics]
        ax.bar(x+off,ys,w,color=c,edgecolor='white',lw=0.3,label=_LM[grp])
    for i,k in enumerate(metrics):
        p1,b1=metric_pct(g1s,k); p2,b2=metric_pct(g2s,k)
        ct=pd.crosstab(pd.concat([pd.Series('G1',index=b1.index),pd.Series('G2',index=b2.index)]),
                       pd.concat([b1,b2]))
        from scipy.stats import chi2_contingency as _c2
        p=_c2(ct)[1] if ct.shape==(2,2) else 1.0
        sym='***' if p<1e-3 else '**' if p<1e-2 else '*' if p<0.05 else 'ns'
        ax.text(i,max(p1,p2)+3,sym,ha='center',fontsize=7,fontweight='bold')
    ax.set_xticks(x); ax.set_xticklabels(metrics); ax.set_ylim(0,108)
    ax.set_ylabel('Prevalence (%)'); ax.legend(fontsize=6,loc='upper right')
    ax.set_xlabel('SCAN-B luminal gradient')

    # (b) KM overall survival
    ax = fig.add_subplot(gs[0,1]); NS.add_panel_label(ax,'b',x=-0.14)
    s['t']=pd.to_numeric(s['overall_survival_days'],errors='coerce')/365.25
    s['e']=pd.to_numeric(s['overall_survival_event'],errors='coerce')
    sub=s.dropna(subset=['t','e'])
    kmf=KaplanMeierFitter()
    _LM2={'G1':'N-Low','G2':'N-High'}
    for g in ['G1','G2']:
        mm=sub.group==g; kmf.fit(sub[mm].t,sub[mm].e,label=_LM2[g])
        kmf.plot_survival_function(ax=ax,ci_show=True,color=NS.PALETTE[g],lw=1.2)
    lr=logrank_test(sub[sub.group=='G1'].t,sub[sub.group=='G2'].t,sub[sub.group=='G1'].e,sub[sub.group=='G2'].e)
    cph=CoxPHFitter(); X=sub[['t','e']].copy(); X['G2']=(sub.group=='G2').astype(int); cph.fit(X,'t','e')
    hr=np.exp(cph.params_['G2']); ci=np.exp(cph.confidence_intervals_.loc['G2'].values)
    ax.set_xlabel('Years'); ax.set_ylabel('Overall survival'); ax.set_ylim(0,1.02); ax.legend(fontsize=6,loc='lower left')
    ax.text(0.97,0.03,f'HR = {hr:.2f} ({ci[0]:.2f}–{ci[1]:.2f})\nlog-rank P = {lr.p_value:.1e}',
            transform=ax.transAxes,ha='right',va='bottom',fontsize=5.5,color=NS.PALETTE['annotation'])

    NS.save_figure(fig,'fig6_npj',figures_dir=FIG,formats=('pdf','png')); plt.close(fig)
    print('  Fig6 done.')

if __name__=='__main__':
    fig2(); fig4(); fig5(); fig6()
    print('\nAll main figures regenerated in Nature style.')
