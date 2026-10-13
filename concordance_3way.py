"""
Three-way concordance: IHC x copy-number (GISTIC, FISH-surrogate) x protein (RPPA),
with mRNA. Separates the TRUE algorithm blind spot (IHC-neg + diploid/FISH-neg +
protein-high) from the known IHC-false-negative-but-AMPLIFIED discordance.
"""
import warnings; warnings.filterwarnings('ignore')
import sys; sys.path.insert(0,'tcga_pipeline')
import numpy as np, pandas as pd
from common import load_data

ctx=load_data(); ds=ctx['ds']; MED=ctx['MEDIAN_ERBB2']
g=pd.read_csv('erbb2_gistic_cna.csv'); g.columns=['pid','gistic']
ds=ds.merge(g,on='pid',how='left')

pos=ds[(ds.her2_class=='Positive')&ds.HER2.notna()]['HER2']
THR=pos.quantile(0.25)
mc=ds[ds.HER2.notna()&ds.ERBB2_log2.notna()&ds.gistic.notna()].copy()
mc['prot_high']=mc.HER2>=THR
# FISH-surrogate: GISTIC>=2 = amplified (~FISH+); GISTIC<=1 = not amplified (~FISH-neg)
mc['amplified']=mc.gistic>=2
print(f'Cohort IHC+protein+mRNA+CNA: n={len(mc)}')
print(f'HER2-positive protein threshold (Q1)={THR:.2f}')

neg=mc[mc.her2_class=='Negative']
print(f'\\nIHC-NEGATIVE n={len(neg)}')
dh=neg[neg.prot_high]   # IHC-neg but protein-high (the discordant group)
print(f'  IHC-neg & protein-high (discordant): n={len(dh)} ({100*len(dh)/len(neg):.0f}%)')
print(f'\\n  -- copy-number of these discordant cases --')
print(f'    diploid/neutral-loss (GISTIC<=0): {100*(dh.gistic<=0).mean():.0f}% ({(dh.gistic<=0).sum()})')
print(f'    low-level gain (GISTIC=1):        {100*(dh.gistic==1).mean():.0f}% ({(dh.gistic==1).sum()})')
print(f'    HIGH-amplification (GISTIC=2):    {100*(dh.gistic==2).mean():.0f}% ({(dh.gistic==2).sum()})')

# TRUE blind spot: IHC-neg + NOT amplified (FISH-neg) + protein-high + mRNA-high
blind = neg[(~neg.amplified) & neg.prot_high]
blind_mh = neg[(~neg.amplified) & neg.prot_high & (neg.ERBB2_log2>=MED)]
print(f'\\n=== TRUE BLIND SPOT (IHC-neg + NOT high-amplified + protein-high) ===')
print(f'  n={len(blind)} = {100*len(blind)/len(neg):.0f}% of IHC-negative; FISH would be NEGATIVE in these')
print(f'  also mRNA-high: n={len(blind_mh)} = {100*len(blind_mh)/len(neg):.0f}% of IHC-negative')
_er=100*(blind.er_ihc_status=='Positive').mean(); _la=100*(blind.Subtype=='BRCA_LumA').mean()
print(f'  their ER+: {_er:.0f}%, LumA: {_la:.0f}%')

# Known discordance the other way: IHC-neg + AMPLIFIED (FISH+ that IHC missed)
amp_missed = neg[neg.amplified]
print(f'\\n=== Known IHC-false-neg (IHC-neg but HIGH-amplified, FISH+) ===')
print(f'  n={len(amp_missed)} = {100*len(amp_missed)/len(neg):.1f}% of IHC-negative (rescued by FISH if tested)')

# how many of protein-high discordant are explained by amplification vs not
print(f'\\n=== Decomposition of the {len(dh)} IHC-neg/protein-high discordant cases ===')
print(f'  amplification-driven (GISTIC=2): {(dh.amplified).sum()} ({100*dh.amplified.mean():.0f}%)')
print(f'  NON-amplified (thesis):          {(~dh.amplified).sum()} ({100*(~dh.amplified).mean():.0f}%)')
