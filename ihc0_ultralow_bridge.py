"""
OPTION B core test: does ERBB2 mRNA identify IHC-0 tumours carrying HER2-low-
equivalent HER2 protein (i.e. plausible T-DXd / ultralow-eligible candidates)?

Make-or-break numbers before committing to the pathologist/ultralow reframe.
"""
import warnings; warnings.filterwarnings('ignore')
import sys; sys.path.insert(0,'tcga_pipeline')
import numpy as np, pandas as pd
from common import load_data, DATA_DIR
from sklearn.metrics import roc_auc_score, roc_curve

ds = load_data()['ds']
ds = ds[ds.her2_class.notna()].copy()

# HER2-low reference = IHC 1+ (HER2-negative); also report 2+/ISH-
def ihc_detail(r):
    s=str(r.get('her2_ihc_score','')).strip(); f=str(r.get('her2_fish_status','')).strip()
    if s=='2+': return '2+/ISH+' if f=='Positive' else ('2+/ISH-' if f=='Negative' else None)
    return s if s in ['0','1+','3+'] else None
ds['ihc_d']=ds.apply(ihc_detail,axis=1)

prot='HER2'  # RPPA total HER2
print('=== n with HER2 protein (RPPA) by IHC ===')
for s in ['0','1+','2+/ISH-','2+/ISH+','3+']:
    sub=ds[(ds.ihc_d==s)&ds[prot].notna()]
    print(f'  IHC {s}: n_protein={len(sub)} (mRNA also: {sub.ERBB2_log2.notna().sum()})')

low = ds[(ds.ihc_d=='1+')&ds[prot].notna()][prot]
med_low, q1_low = low.median(), low.quantile(0.25)
print(f'\nHER2-low (IHC 1+) protein reference: median={med_low:.3f}, Q1={q1_low:.3f} (n={len(low)})')

# also include 2+/ISH- in an alternative HER2-low ref
low2 = ds[ds.ihc_d.isin(['1+','2+/ISH-'])&ds[prot].notna()][prot]
print(f'HER2-low (1+ & 2+/ISH-) protein: median={low2.median():.3f}, Q1={low2.quantile(0.25):.3f} (n={len(low2)})')

# ---- IHC-0: how many reach HER2-low protein, by mRNA split ----
ihc0 = ds[(ds.ihc_d=='0')&ds[prot].notna()&ds.ERBB2_log2.notna()].copy()
m0 = ihc0.ERBB2_log2.median()
ihc0['mrna']=np.where(ihc0.ERBB2_log2>=m0,'high','low')
print(f'\n=== IHC-0 protein bridge (n={len(ihc0)}; mRNA split at {m0:.2f}) ===')
for grp,d in [('all IHC-0',ihc0),('IHC-0 mRNA-high',ihc0[ihc0.mrna=="high"]),
              ('IHC-0 mRNA-low',ihc0[ihc0.mrna=="low"])]:
    pc_med=100*(d[prot]>=med_low).mean(); pc_q1=100*(d[prot]>=q1_low).mean()
    print(f'  {grp:18s} (n={len(d)}): >=HER2-low median {pc_med:.0f}% | >=HER2-low Q1 {pc_q1:.0f}%')

# ---- ROC: within IHC-0, does ERBB2 mRNA flag protein>=HER2-low median? ----
y=(ihc0[prot]>=med_low).astype(int)
if y.nunique()==2:
    auc=roc_auc_score(y, ihc0.ERBB2_log2)
    fpr,tpr,thr=roc_curve(y, ihc0.ERBB2_log2)
    j=np.argmax(tpr-fpr); youden_thr=thr[j]
    print(f'\nROC (IHC-0): ERBB2 mRNA -> protein>=HER2-low median: AUC={auc:.3f} (n={len(y)}, pos={y.sum()})')
    print(f'  Youden threshold ERBB2={youden_thr:.2f}: sens={tpr[j]:.2f}, spec={1-fpr[j]:.2f}')
    # where does that threshold sit as a percentile of the HER2-neg cohort?
    neg=ds[ds.her2_class=="Negative"].ERBB2_log2.dropna()
    print(f'  threshold percentile within HER2-neg cohort: {100*(neg<youden_thr).mean():.0f}th')

# ---- discordance map: IHC score x ERBB2 mRNA quartile (HER2-neg) ----
neg=ds[(ds.her2_class=='Negative')&ds.ERBB2_log2.notna()&ds.ihc_d.isin(['0','1+','2+/ISH-'])].copy()
neg['q']=pd.qcut(neg.ERBB2_log2,4,labels=['Q1','Q2','Q3','Q4'])
print('\n=== Discordance map: IHC score x ERBB2 mRNA quartile (HER2-neg, counts) ===')
print(pd.crosstab(neg.ihc_d, neg.q).to_string())
print('\nRow % (within each IHC score):')
print((pd.crosstab(neg.ihc_d, neg.q, normalize='index')*100).round(0).to_string())

# ---- CPTAC orthogonal: continuous mRNA->protein in the low range ----
cp=pd.read_csv(DATA_DIR+'Supplementary_Data_1_CPTAC.csv').dropna(subset=['ERBB2_mRNA','ERBB2_Protein'])
print(f'\n=== CPTAC (n={len(cp)}): low-mRNA tertile protein vs high ===')
cp['t']=pd.qcut(cp.ERBB2_mRNA,3,labels=['low','mid','high'])
print(cp.groupby('t')['ERBB2_Protein'].median().round(2).to_string())
