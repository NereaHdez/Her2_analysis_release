"""Cohort-aware external validation.
Data layers split by HR status in FUSCC:
  HR-NEGATIVE (TNBC) layer: ERBB2 mRNA(174), protein(86), ERBB2 CN(152)
  HR-POSITIVE (luminal) layer: 17q12 CNV(416), ER genes, amplicon cat(377), DMFS
"""
import pandas as pd, numpy as np, sys, io
from scipy import stats
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import warnings; warnings.filterwarnings('ignore')
from sklearn.linear_model import LinearRegression, LogisticRegression
from sklearn.metrics import roc_auc_score, r2_score
from sklearn.model_selection import cross_val_predict, LeaveOneOut

m = pd.read_csv('master_fuscc.csv', index_col=0)
LOG=[]
def p(*a):
    s=' '.join(str(x) for x in a); print(s); LOG.append(s)

p('='*72); p('FUSCC EXTERNAL VALIDATION v2 (cohort-aware)'); p('='*72)

# ===================================================================
# PART A — FULL CLINICAL COHORT (n=707): luminal gradient by IHC
# ===================================================================
p('\n##### A. Luminal gradient across IHC — FULL clinical cohort (n=707) #####')
def frac_test(df, status_a, status_b, col, target, lab):
    a=df[df.HER2_low_status_RE==status_a]; b=df[df.HER2_low_status_RE==status_b]
    fa=np.mean(a[col].dropna().isin(target)); fb=np.mean(b[col].dropna().isin(target))
    tab=[[sum(b[col].isin(target)),sum(~b[col].isin(target)&b[col].notna())],
         [sum(a[col].isin(target)),sum(~a[col].isin(target)&a[col].notna())]]
    orr,pv=stats.fisher_exact(tab)
    p(f'  {lab:24s} {status_a}={fa*100:.1f}%  {status_b}={fb*100:.1f}%  OR={orr:.2f} p={pv:.2e}')

# HR+ fraction and LumA fraction: HER2-0 vs HER2-low
frac_test(m,'HER2_0','HER2_low','HR_status',['Positive'],'HR+ %')
frac_test(m,'HER2_0','HER2_low','PAM50',['LumA'],'PAM50 LumA %')
frac_test(m,'HER2_0','HER2_low','PAM50',['LumA','LumB'],'PAM50 luminal %')
frac_test(m,'HER2_0','HER2_low','PAM50',['Basal'],'PAM50 Basal %')
# across 4 ordinal IHC strata: LumA trend
ord_map={'HER2_0':0,'HER2_1':1,'HER2_2':2,'HER2_positive':3}
m['ord']=m.HER2_low_status_long_RE.map(ord_map)
sub=m.dropna(subset=['ord','PAM50'])
luma=(sub.PAM50=='LumA').astype(int)
rho,pv=stats.spearmanr(sub['ord'],luma)
p(f'  PAM50 LumA vs IHC ordinal (0/1/2/pos): Spearman rho={rho:+.3f} p={pv:.2e} n={len(sub)}')

# ===================================================================
# PART B — HR-POSITIVE LUMINAL LAYER (n~416): the G2 compartment
# ===================================================================
p('\n##### B. HR-POSITIVE luminal layer: HER2-0 vs HER2-low (n~416) #####')
hr = m[m.HR_status=='Positive'].copy()
p('  -- luminal/ER & endocrine markers (Mann-Whitney, HER2-low vs HER2-0) --')
for col in ['ESR1','FOXA1','PGR','BCL2','AR','Endocrine_sens','SETep']:
    sub=hr.dropna(subset=[col])
    a=sub[sub.HER2_low_status_RE=='HER2_0'][col]; b=sub[sub.HER2_low_status_RE=='HER2_low'][col]
    if len(a)<5 or len(b)<5: continue
    u,pv=stats.mannwhitneyu(b,a,alternative='two-sided')
    p(f'    {col:16s} HER2-0 med={a.median():.3f}  HER2-low med={b.median():.3f}  p={pv:.2e} (n0={len(a)},nlow={len(b)})')

p('  -- 17q12 amplicon (FISH-blind compartment), HR-POSITIVE --')
for grp,name in [('HER2_0','HER2-0'),('HER2_low','HER2-low')]:
    sub=hr[hr.HER2_low_status_RE==grp].dropna(subset=['Amp_17q12_cat'])
    p(f'    IHC {name:9s} n={len(sub):3d}  17q12 gain/amp = {np.mean(sub.Amp_17q12_cat=="Ga")*100:.1f}%  (non-amplified = {np.mean(sub.Amp_17q12_cat!="Ga")*100:.1f}%)')
# continuous chr17q12
sub=hr.dropna(subset=['chr17q12'])
a=sub[sub.HER2_low_status_RE=='HER2_0']['chr17q12']; b=sub[sub.HER2_low_status_RE=='HER2_low']['chr17q12']
u,pv=stats.mannwhitneyu(b,a,alternative='two-sided')
p(f'    chr17q12 (continuous log-ratio): HER2-0 med={a.median():.3f}  HER2-low med={b.median():.3f}  p={pv:.2e}')

p('  -- genomic instability (HER2-low vs HER2-0), HR-POSITIVE --')
for col in ['HRD_score','LST','LOH','NtAI']:
    sub=hr.dropna(subset=[col])
    a=sub[sub.HER2_low_status_RE=='HER2_0'][col]; b=sub[sub.HER2_low_status_RE=='HER2_low'][col]
    if len(a)<5 or len(b)<5: continue
    u,pv=stats.mannwhitneyu(b,a,alternative='two-sided')
    p(f'    {col:10s} HER2-0 med={a.median():.2f}  HER2-low med={b.median():.2f}  p={pv:.2e}')

# ===================================================================
# PART C — HR-NEGATIVE (TNBC) LAYER: ERBB2 multi-omic + prediction
# ===================================================================
p('\n##### C. HR-NEGATIVE (TNBC) layer: ERBB2 multi-omic continuum & prediction #####')
neg=m[m.HR_status=='Negative'].copy()
ord_map4={'HER2_0':0,'HER2_1':1,'HER2_2':2,'HER2_positive':3}
neg['ord']=neg.HER2_low_status_long_RE.map(ord_map4)
for omic in ['ERBB2_mRNA','ERBB2_protein','ERBB2_CN']:
    sub=neg.dropna(subset=[omic,'ord'])
    rho,pv=stats.spearmanr(sub['ord'],sub[omic])
    p(f'  {omic:14s} vs IHC ordinal: rho={rho:+.3f} p={pv:.2e} n={len(sub)}')
p('  -- concordance --')
for a,b in [('ERBB2_mRNA','ERBB2_protein'),('ERBB2_mRNA','ERBB2_CN'),('ERBB2_protein','ERBB2_CN')]:
    sub=neg.dropna(subset=[a,b]); rho,pv=stats.spearmanr(sub[a],sub[b])
    p(f'    {a} vs {b}: rho={rho:+.3f} p={pv:.2e} n={len(sub)}')

p('  -- PREDICTION MODELS (TNBC layer) --')
# C1 regress protein from mRNA
rp=neg.dropna(subset=['ERBB2_mRNA','ERBB2_protein'])
X=rp[['ERBB2_mRNA']].values; y=rp.ERBB2_protein.values
yhat=cross_val_predict(LinearRegression(),X,y,cv=LeaveOneOut())
lr=LinearRegression().fit(X,y)
p(f'    C1 protein~mRNA: n={len(rp)} r={stats.pearsonr(rp.ERBB2_mRNA,rp.ERBB2_protein)[0]:.3f} R2_LOO={r2_score(y,yhat):.3f} slope={lr.coef_[0]:.3f}')
# C2 predict ERBB2 copy gain (CN>=1) from mRNA  -- FISH surrogate
ca=neg.dropna(subset=['ERBB2_mRNA','ERBB2_CN'])
yb=(ca.ERBB2_CN>=1).astype(int).values
if yb.sum()>3 and (len(yb)-yb.sum())>3:
    auc=roc_auc_score(yb,ca.ERBB2_mRNA.values)
    pr=cross_val_predict(LogisticRegression(),ca[['ERBB2_mRNA']].values,yb,cv=LeaveOneOut(),method='predict_proba')[:,1]
    p(f'    C2 predict ERBB2 CN-gain(>=1) from mRNA: n={len(ca)} ({yb.sum()} pos) univ-AUC={auc:.3f} LOO-AUC={roc_auc_score(yb,pr):.3f}')
# C3 predict high-level amplification (CN==2) from mRNA
yb2=(ca.ERBB2_CN>=2).astype(int).values
if yb2.sum()>3:
    p(f'    C3 predict ERBB2 high-amp(CN>=2) from mRNA: n={len(ca)} ({yb2.sum()} pos) univ-AUC={roc_auc_score(yb2,ca.ERBB2_mRNA.values):.3f}')
# C4 predict IHC HER2-positive from mRNA
cp=neg.dropna(subset=['ERBB2_mRNA'])
yp=(cp.HER2_low_status_RE=='HER2_positive').astype(int).values
p(f'    C4 predict IHC HER2-pos from mRNA: n={len(cp)} ({yp.sum()} pos) AUC={roc_auc_score(yp,cp.ERBB2_mRNA.values):.3f}')
# C5 multivariate protein from mRNA+CN
rpc=neg.dropna(subset=['ERBB2_mRNA','ERBB2_protein','ERBB2_CN'])
if len(rpc)>10:
    Xm=rpc[['ERBB2_mRNA','ERBB2_CN']].values; ym=rpc.ERBB2_protein.values
    yhm=cross_val_predict(LinearRegression(),Xm,ym,cv=LeaveOneOut())
    p(f'    C5 protein~mRNA+CN: n={len(rpc)} R2_LOO={r2_score(ym,yhm):.3f}')

# ===================================================================
# PART D — SURVIVAL (HR-positive luminal layer)
# ===================================================================
p('\n##### D. Survival DMFS (HR-positive layer) #####')
try:
    from lifelines import CoxPHFitter
    sd=hr.dropna(subset=['DMFS_time','DMFS_status'])
    sub=sd[sd.HER2_low_status_RE.isin(['HER2_0','HER2_low'])].copy()
    sub['is_low']=(sub.HER2_low_status_RE=='HER2_low').astype(int)
    cph=CoxPHFitter().fit(sub[['DMFS_time','DMFS_status','is_low']],'DMFS_time','DMFS_status')
    p(f'  DMFS HER2-low vs HER2-0 (HR+): HR={np.exp(cph.params_.is_low):.2f} p={cph.summary.loc["is_low","p"]:.3f} n={len(sub)} events={int(sub.DMFS_status.sum())}')
    sa=sd.dropna(subset=['Amp_17q12_cat']).copy(); sa['amp']=(sa.Amp_17q12_cat=='Ga').astype(int)
    cph2=CoxPHFitter().fit(sa[['DMFS_time','DMFS_status','amp']],'DMFS_time','DMFS_status')
    p(f'  DMFS 17q12-gain vs not (HR+): HR={np.exp(cph2.params_.amp):.2f} p={cph2.summary.loc["amp","p"]:.3f} n={len(sa)}')
except Exception as e:
    p('  survival skipped:',e)

with open('results_fuscc_v2.txt','w',encoding='utf-8') as f: f.write('\n'.join(LOG))
p('\nSaved results_fuscc_v2.txt')
