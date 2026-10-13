"""External validation of the ERBB2-mRNA / HER2-low thesis in the FUSCC cohort.
Outputs results_fuscc.txt. Rank-based where possible (platform-invariant)."""
import pandas as pd, numpy as np, sys, io
from scipy import stats
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import warnings; warnings.filterwarnings('ignore')

m = pd.read_csv('master_fuscc.csv', index_col=0)
LOG = []
def p(*a):
    s = ' '.join(str(x) for x in a); print(s); LOG.append(s)

p('='*72); p('FUSCC EXTERNAL VALIDATION  (n=%d patients)' % len(m)); p('='*72)

ihc_order = ['HER2_0', 'HER2_1', 'HER2_2', 'HER2_positive']
m['ihc_ord'] = m['HER2_low_status_long_RE'].map({k:i for i,k in enumerate(ihc_order)})
neg = m[m['HER2_low_status_RE'].isin(['HER2_0','HER2_low'])].copy()  # IHC HER2-negative

# ============ 1. ERBB2 MULTI-OMIC CONTINUUM ACROSS IHC ============
p('\n##### 1. ERBB2 multi-omic continuum across IHC strata #####')
for omic in ['ERBB2_mRNA','ERBB2_protein','ERBB2_CN','chr17q12']:
    sub = m.dropna(subset=[omic,'ihc_ord'])
    if len(sub) < 10: continue
    rho,pv = stats.spearmanr(sub['ihc_ord'], sub[omic])
    meds = sub.groupby('HER2_low_status_long_RE')[omic].median().reindex(ihc_order)
    p(f'  {omic:14s} n={len(sub):4d}  Spearman(IHC ordinal) rho={rho:+.3f} p={pv:.2e}')
    p('       medians ' + ' '.join(f'{k.split("_")[-1]}={v:.2f}' for k,v in meds.dropna().items()))

# ============ 2. ERBB2 mRNA-PROTEIN-CN CONCORDANCE ============
p('\n##### 2. ERBB2 cross-omic concordance #####')
for a,b in [('ERBB2_mRNA','ERBB2_protein'),('ERBB2_mRNA','ERBB2_CN'),
            ('ERBB2_protein','ERBB2_CN'),('ERBB2_mRNA','chr17q12')]:
    sub = m.dropna(subset=[a,b])
    if len(sub) < 8: continue
    rho,pv = stats.spearmanr(sub[a],sub[b])
    p(f'  {a} vs {b}: n={len(sub)} Spearman rho={rho:+.3f} p={pv:.2e}')
# within IHC-negative only (the key compartment)
sub = neg.dropna(subset=['ERBB2_mRNA','ERBB2_protein'])
if len(sub)>=8:
    rho,pv = stats.spearmanr(sub['ERBB2_mRNA'],sub['ERBB2_protein'])
    p(f'  [within IHC-neg] mRNA vs protein: n={len(sub)} rho={rho:+.3f} p={pv:.2e}')

# ============ 3. G1/G2 RECONSTRUCTION (ERBB2 mRNA median split within IHC-neg) ============
p('\n##### 3. G1/G2 reconstruction: ERBB2 mRNA median split within IHC-negative #####')
negm = neg.dropna(subset=['ERBB2_mRNA']).copy()
med = negm['ERBB2_mRNA'].median()
negm['G'] = np.where(negm['ERBB2_mRNA'] >= med, 'G2', 'G1')
p(f'  IHC-neg with ERBB2 mRNA: n={len(negm)}  median split at {med:.3f}  (G1 n={sum(negm.G=="G1")}, G2 n={sum(negm.G=="G2")})')

def cat_test(df, col, target_vals, label):
    sub = df.dropna(subset=[col])
    g1 = sub[sub.G=='G1'][col]; g2 = sub[sub.G=='G2'][col]
    def frac(s): return np.mean(s.isin(target_vals)) if hasattr(target_vals,'__iter__') and not isinstance(target_vals,str) else np.mean(s==target_vals)
    f1,f2 = frac(g1),frac(g2)
    tv = target_vals if isinstance(target_vals,(list,set,tuple)) else [target_vals]
    tab = [[sum(g2.isin(tv)),sum(~g2.isin(tv))],[sum(g1.isin(tv)),sum(~g1.isin(tv))]]
    try: orr,pv = stats.fisher_exact(tab)
    except: orr,pv = np.nan,np.nan
    p(f'  {label:28s} G1={f1*100:.1f}%  G2={f2*100:.1f}%  OR={orr:.2f} p={pv:.2e} (n1={len(g1)},n2={len(g2)})')

cat_test(negm,'HR_status','Positive','HR+ %')
cat_test(negm,'PAM50','LumA','PAM50 LumA %')
cat_test(negm,'PAM50',['LumA','LumB'],'PAM50 luminal %')
cat_test(negm,'PAM50','Basal','PAM50 Basal %')
# luminal/ER continuous markers G1 vs G2
for col in ['ESR1','FOXA1','PGR','Endocrine_sens','SETep','chr17q12','HRD_score','LST']:
    sub = negm.dropna(subset=[col])
    if len(sub)<10: continue
    g1=sub[sub.G=='G1'][col]; g2=sub[sub.G=='G2'][col]
    u,pv = stats.mannwhitneyu(g2,g1,alternative='two-sided')
    p(f'  {col:16s} G1 med={g1.median():.3f}  G2 med={g2.median():.3f}  MWU p={pv:.2e} (n={len(sub)})')

# ============ 4. 17q12 AMPLICON: FISH-BLIND COMPARTMENT ============
p('\n##### 4. 17q12 amplicon (FISH-blind compartment) #####')
p('  Amp_17q12_cat: Ga=gain/amplification, Others=neutral/loss')
for grp,name in [('HER2_0','IHC HER2-0'),('HER2_low','IHC HER2-low'),('HER2_positive','IHC HER2-positive')]:
    sub = m[(m['HER2_low_status_RE']==grp) | (m['HER2_low_status_long_RE']==grp)]
    sub = sub.dropna(subset=['Amp_17q12_cat'])
    if len(sub)==0: continue
    ga = np.mean(sub['Amp_17q12_cat']=='Ga')
    p(f'  {name:20s} n={len(sub):3d}  17q12 gain/amp (Ga) = {ga*100:.1f}%')
# within reconstructed G1/G2
sub = negm.dropna(subset=['Amp_17q12_cat'])
if len(sub)>5:
    for g in ['G1','G2']:
        s=sub[sub.G==g]; p(f'  G-split {g}: n={len(s)} 17q12 Ga = {np.mean(s.Amp_17q12_cat=="Ga")*100:.1f}%')

# ============ 5. SURVIVAL (DMFS) ============
p('\n##### 5. Survival (DMFS) #####')
try:
    from lifelines import CoxPHFitter
    from lifelines.statistics import logrank_test
    sd = m.dropna(subset=['DMFS_time','DMFS_status']).copy()
    sd['is_low'] = (sd['HER2_low_status_RE']=='HER2_low').astype(int)
    sub = sd[sd['HER2_low_status_RE'].isin(['HER2_0','HER2_low'])]
    lr = logrank_test(sub[sub.is_low==1]['DMFS_time'],sub[sub.is_low==0]['DMFS_time'],
                      sub[sub.is_low==1]['DMFS_status'],sub[sub.is_low==0]['DMFS_status'])
    cph=CoxPHFitter().fit(sub[['DMFS_time','DMFS_status','is_low']],'DMFS_time','DMFS_status')
    hr=np.exp(cph.params_['is_low'])
    p(f'  DMFS HER2-low vs HER2-0: HR={hr:.2f} p={cph.summary.loc["is_low","p"]:.3f} logrank p={lr.p_value:.3f} (n={len(sub)})')
    # 17q12 amp
    sa=sd.dropna(subset=['Amp_17q12_cat']).copy(); sa['amp']=(sa.Amp_17q12_cat=='Ga').astype(int)
    cph2=CoxPHFitter().fit(sa[['DMFS_time','DMFS_status','amp']],'DMFS_time','DMFS_status')
    p(f'  DMFS 17q12 gain vs not: HR={np.exp(cph2.params_["amp"]):.2f} p={cph2.summary.loc["amp","p"]:.3f} (n={len(sa)})')
except Exception as e:
    p('  survival skipped:', e)

# ============ 6. HER2 PREDICTION ============
p('\n##### 6. HER2 PREDICTION MODELS #####')
from sklearn.linear_model import LinearRegression, LogisticRegression
from sklearn.metrics import roc_auc_score, r2_score
from sklearn.model_selection import cross_val_predict, LeaveOneOut

# 6a. Regress protein from mRNA
rp = m.dropna(subset=['ERBB2_mRNA','ERBB2_protein'])
X=rp[['ERBB2_mRNA']].values; y=rp['ERBB2_protein'].values
lr=LinearRegression().fit(X,y); r2=r2_score(y,lr.predict(X))
rho,pv=stats.pearsonr(rp['ERBB2_mRNA'],rp['ERBB2_protein'])
# LOO cross-validated
yhat=cross_val_predict(LinearRegression(),X,y,cv=LeaveOneOut())
p(f'  6a. Protein ~ mRNA (n={len(rp)}): slope={lr.coef_[0]:.3f} Pearson r={rho:.3f} R2(in)={r2:.3f} R2(LOO)={r2_score(y,yhat):.3f}')

# 6b. Predict 17q12 amplification (FISH-like) from ERBB2 mRNA
ca = m.dropna(subset=['ERBB2_mRNA','Amp_17q12_cat'])
if ca['Amp_17q12_cat'].nunique()>1 and len(ca)>20:
    yb=(ca['Amp_17q12_cat']=='Ga').astype(int).values; Xb=ca[['ERBB2_mRNA']].values
    auc=roc_auc_score(yb, ca['ERBB2_mRNA'].values)  # univariate
    pr=cross_val_predict(LogisticRegression(),Xb,yb,cv=LeaveOneOut(),method='predict_proba')[:,1]
    p(f'  6b. Predict 17q12 gain from mRNA (n={len(ca)}, {yb.sum()} pos): univ AUC={auc:.3f} LOO-CV AUC={roc_auc_score(yb,pr):.3f}')

# 6c. Predict IHC HER2-positive vs negative from mRNA
cp = m.dropna(subset=['ERBB2_mRNA','HER2_low_status_RE'])
yp=(cp['HER2_low_status_RE']=='HER2_positive').astype(int).values
if yp.sum()>5:
    p(f'  6c. Predict IHC HER2-pos from mRNA (n={len(cp)}, {yp.sum()} pos): AUC={roc_auc_score(yp,cp["ERBB2_mRNA"].values):.3f}')
# 6d. within IHC-neg: predict 17q12 gain from mRNA (the clinically relevant FISH-blind call)
cn = neg.dropna(subset=['ERBB2_mRNA','Amp_17q12_cat'])
if cn['Amp_17q12_cat'].nunique()>1 and len(cn)>15:
    yn=(cn['Amp_17q12_cat']=='Ga').astype(int).values
    p(f'  6d. [IHC-neg only] predict 17q12 gain from mRNA (n={len(cn)}, {yn.sum()} pos): AUC={roc_auc_score(yn,cn["ERBB2_mRNA"].values):.3f}')

with open('results_fuscc.txt','w',encoding='utf-8') as f: f.write('\n'.join(LOG))
p('\nSaved results_fuscc.txt')
