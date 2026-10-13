"""FUSCC external-validation figure (Dai et al. Nat Commun 2023;14:5112).
6 panels. Run from her2/ directory."""
import pandas as pd, numpy as np
import matplotlib.pyplot as plt
from scipy import stats
from sklearn.linear_model import LinearRegression, LogisticRegression
from sklearn.metrics import roc_curve, roc_auc_score, r2_score
from sklearn.model_selection import cross_val_predict, LeaveOneOut
import nature_style as ns
ns.apply()
import warnings; warnings.filterwarnings('ignore')

M = pd.read_csv('Validaciones extra/fuscc_analysis/master_fuscc.csv', index_col=0)
BLUE, ORANGE, GREY = ns.PALETTE['G1'], ns.PALETTE['G2'], '#999999'
ihc4 = ['HER2_0','HER2_1','HER2_2','HER2_positive']
lab4 = ['IHC 0','IHC 1+','IHC 2+','IHC+']
M['ord'] = M['HER2_low_status_long_RE'].map({k:i for i,k in enumerate(ihc4)})
neg = M[M.HR_status=='Negative']     # TNBC multi-omic layer
hrp = M[M.HR_status=='Positive']     # luminal layer

fig, axes = plt.subplots(2, 3, figsize=(ns.DOUBLE_COL, ns.DOUBLE_COL*0.62))
(axA,axB,axC),(axD,axE,axF) = axes

# ---- A. ERBB2 multi-omic continuum across IHC (TNBC layer), z-scored ----
for omic,col,mk in [('ERBB2_mRNA',BLUE,'o'),('ERBB2_protein',ORANGE,'s'),('ERBB2_CN','#009E73','^')]:
    s = neg.dropna(subset=[omic,'ord'])
    z = (s[omic]-s[omic].mean())/s[omic].std()
    med = z.groupby(s['ord']).median()
    rho,pv = stats.spearmanr(s['ord'],s[omic])
    axA.plot(med.index, med.values, mk+'-', color=col, ms=4, lw=1.2,
             label=f'{omic.replace("ERBB2_","")} (ρ={rho:.2f})')
axA.set_xticks(range(4)); axA.set_xticklabels(lab4)
axA.set_ylabel('ERBB2 level (z-score, median)'); axA.set_xlabel('HER2 IHC')
axA.axhline(0, color='k', lw=0.4, ls=':'); axA.legend(loc='upper left', fontsize=5.5)
axA.set_title('Multi-omic ERBB2 continuum (HR–)', fontsize=7)
ns.add_panel_label(axA,'a')

# ---- B. Protein regressed from mRNA (prediction) ----
rp = neg.dropna(subset=['ERBB2_mRNA','ERBB2_protein'])
X,y = rp[['ERBB2_mRNA']].values, rp['ERBB2_protein'].values
lr = LinearRegression().fit(X,y)
yhat = cross_val_predict(LinearRegression(),X,y,cv=LeaveOneOut())
r2loo = r2_score(y,yhat); r = stats.pearsonr(rp.ERBB2_mRNA,rp.ERBB2_protein)[0]
axB.scatter(rp.ERBB2_mRNA, rp.ERBB2_protein, s=10, color=BLUE, alpha=0.6, edgecolor='none')
xs = np.linspace(rp.ERBB2_mRNA.min(), rp.ERBB2_mRNA.max(),50)
axB.plot(xs, lr.predict(xs.reshape(-1,1)), color=ORANGE, lw=1.3)
axB.set_xlabel('ERBB2 mRNA'); axB.set_ylabel('ERBB2 protein (RPPA)')
axB.set_title(f'Protein ~ mRNA: r={r:.2f}, R²(LOO)={r2loo:.2f}', fontsize=7)
ns.add_panel_label(axB,'b')

# ---- C. 17q12 amplicon FISH-blind compartment (HR+) ----
fr = []
for g in ['HER2_0','HER2_low']:
    s = hrp[hrp.HER2_low_status_RE==g].dropna(subset=['Amp_17q12_cat'])
    fr.append(np.mean(s.Amp_17q12_cat=='Ga')*100)
bars = axC.bar(['HER2-0','HER2-low'], fr, color=[BLUE,ORANGE], width=0.6)
for b,v in zip(bars,fr): axC.text(b.get_x()+b.get_width()/2, v+1.5, f'{v:.1f}%', ha='center', fontsize=6.5)
axC.set_ylabel('17q12 gain/amplification (%)'); axC.set_ylim(0,40)
axC.set_title('FISH-blind: 71.5% of HER2-low\nNOT 17q12-amplified (HR+)', fontsize=7)
ns.add_panel_label(axC,'c')

# ---- D. Luminal enrichment HER2-0 vs HER2-low (full 707) ----
def frac(df,g,col,tgt): s=df[df.HER2_low_status_RE==g][col].dropna(); return np.mean(s.isin(tgt))*100
cats=[('HR+',['Positive'],'HR_status'),('Luminal\n(PAM50)',['LumA','LumB'],'PAM50'),('Basal\n(PAM50)',['Basal'],'PAM50')]
x=np.arange(len(cats)); w=0.38
v0=[frac(M,'HER2_0',c,t) for _,t,c in cats]; vl=[frac(M,'HER2_low',c,t) for _,t,c in cats]
axD.bar(x-w/2, v0, w, label='HER2-0', color=BLUE)
axD.bar(x+w/2, vl, w, label='HER2-low', color=ORANGE)
axD.set_xticks(x); axD.set_xticklabels([c[0] for c in cats]); axD.set_ylabel('% of cases')
axD.legend(fontsize=6); axD.set_title('Luminal shift HER2-0→low (n=707)', fontsize=7)
ns.add_panel_label(axD,'d')

# ---- E. ROC: predict IHC HER2+ and CN-gain from mRNA (TNBC layer) ----
cp = neg.dropna(subset=['ERBB2_mRNA']); yp=(cp.HER2_low_status_RE=='HER2_positive').astype(int)
fpr1,tpr1,_=roc_curve(yp,cp.ERBB2_mRNA); a1=roc_auc_score(yp,cp.ERBB2_mRNA)
ca = neg.dropna(subset=['ERBB2_mRNA','ERBB2_CN']); yb=(ca.ERBB2_CN>=2).astype(int)
fpr2,tpr2,_=roc_curve(yb,ca.ERBB2_mRNA); a2=roc_auc_score(yb,ca.ERBB2_mRNA)
axE.plot(fpr1,tpr1,color=ORANGE,lw=1.3,label=f'IHC HER2+ (AUC={a1:.2f})')
axE.plot(fpr2,tpr2,color=BLUE,lw=1.3,label=f'17q12 high-amp (AUC={a2:.2f})')
axE.plot([0,1],[0,1],color=GREY,lw=0.7,ls='--')
axE.set_xlabel('1 – specificity'); axE.set_ylabel('Sensitivity')
axE.legend(loc='lower right', fontsize=5.5); axE.set_title('mRNA predicts HER2 amplification/IHC', fontsize=7)
ns.add_panel_label(axE,'e')

# ---- F. DMFS KM HER2-low vs HER2-0 (HR+) ----
from lifelines import KaplanMeierFitter, CoxPHFitter
sd = hrp.dropna(subset=['DMFS_time','DMFS_status'])
sd = sd[sd.HER2_low_status_RE.isin(['HER2_0','HER2_low'])].copy()
sd['is_low']=(sd.HER2_low_status_RE=='HER2_low').astype(int)
cph=CoxPHFitter().fit(sd[['DMFS_time','DMFS_status','is_low']],'DMFS_time','DMFS_status')
hr=np.exp(cph.params_.is_low); pv=cph.summary.loc['is_low','p']
kmf=KaplanMeierFitter()
for g,c,lb in [('HER2_0',BLUE,'HER2-0'),('HER2_low',ORANGE,'HER2-low')]:
    s=sd[sd.HER2_low_status_RE==g]; kmf.fit(s.DMFS_time,s.DMFS_status,label=lb)
    kmf.plot_survival_function(ax=axF,color=c,ci_show=False,lw=1.3)
axF.set_xlabel('Months'); axF.set_ylabel('DMFS probability'); axF.set_ylim(0.5,1.02)
axF.set_title(f'DMFS (HR+): HR={hr:.2f}, P={pv:.3f}', fontsize=7)
axF.legend(fontsize=6, loc='lower left')
ns.add_panel_label(axF,'f')

fig.tight_layout(w_pad=1.6, h_pad=2.0)
ns.save_figure(fig,'fig_fuscc_validation')
print('saved fig_fuscc_validation.pdf  | key stats:')
print(f'  protein~mRNA R2_LOO={r2loo:.3f}; IHC+ AUC={a1:.3f}; highamp AUC={a2:.3f}; DMFS HR={hr:.2f} p={pv:.3f}')
