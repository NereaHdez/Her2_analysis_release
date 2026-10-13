"""
Cross-platform diagnosis: is the ILC/survival non-replication in METABRIC a
PLATFORM artefact (microarray vs RNA-seq) or a genuine cohort difference?

Strategy: recompute the IDENTICAL rank-based analyses in TCGA (RNA-seq) and put
effect sizes side-by-side with METABRIC (microarray).

Logical anchor: median split, Mann-Whitney and Spearman are invariant to any
monotonic rescaling, so a pure microarray<->RNA-seq scale difference cannot
abolish a rank-based association. Platform can only matter via (i) probe
saturation or (ii) noise attenuation. Both are testable by comparing the
LUMINAL-axis effect sizes (which DO replicate) across platforms: if microarray
noise were swamping ERBB2 signal, the ER+/LumA gradient would be attenuated too.
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, fisher_exact, spearmanr
from generate_npj_figures import load_data  # reuse exact TCGA loading logic

out=[]
def log(*a):
    s=' '.join(str(x) for x in a); print(s); out.append(s)

# ── TCGA (RNA-seq) ─────────────────────────────────────────────────────────────
df, ds, MED = load_data()
ds['is_ILC'] = ds['histologic_type'] == 'Infiltrating Lobular Carcinoma'
ds['is_ERpos'] = ds['er_ihc_status'] == 'Positive'
ds['is_LumA'] = ds['Subtype'] == 'BRCA_LumA'
neg = ds[ds['her2_class']=='Negative'].copy()

log('='*70); log('TCGA-BRCA (RNA-seq, STAR counts -> log2 CPM)'); log('='*70)
log(f'HER2-neg n={len(neg)}; ILC overall={100*neg.is_ILC.mean():.1f}%')

log('\n[1] ERBB2 mRNA: ILC vs IDC (continuous, rank-based MWU):')
def ilc_vs_idc(d, lab):
    ilc=d[d.is_ILC]['ERBB2_log2'].dropna() if 'ERBB2_log2' in d else d[d.is_ILC]['ERBB2'].dropna()
    idc=d[~d.is_ILC]['ERBB2_log2'].dropna() if 'ERBB2_log2' in d else d[~d.is_ILC]['ERBB2'].dropna()
    if len(ilc)>5 and len(idc)>5:
        U,p=mannwhitneyu(ilc,idc)
        # rank-biserial effect size
        rbc = 1 - 2*U/(len(ilc)*len(idc))
        log(f'  {lab}: ILC med={ilc.median():.3f}(n={len(ilc)}) vs nonILC={idc.median():.3f}(n={len(idc)}); '
            f'MWU p={p:.2e}, rank-biserial r={rbc:+.3f}')
ilc_vs_idc(neg,'all HER2-neg')
ilc_vs_idc(neg[neg.is_ERpos],'ER+ HER2-neg')
ilc_vs_idc(neg[neg.is_LumA],'LumA HER2-neg')

log('\n[2] Decile-ILC trend (HER2-neg):')
ne=neg.dropna(subset=['ERBB2_log2']).copy(); ne['dec']=pd.qcut(ne['ERBB2_log2'],10,labels=False,duplicates='drop')
tab=ne.groupby('dec')['is_ILC'].mean()*100
rho,p=spearmanr(tab.index,tab.values)
log(f'  decile ILC% = {[round(x,1) for x in tab.values]}')
log(f'  Spearman rho={rho:.3f}, p={p:.2e}')

log('\n[3] LUMINAL-AXIS effect sizes G1 vs G2 (the controls that DO replicate):')
def gradient(d, col, lab):
    g1=d[d.group=='G1'][col]; g2=d[d.group=='G2'][col]
    OR,p=fisher_exact([[g2.sum(),(~g2).sum()],[g1.sum(),(~g1).sum()]])
    log(f'  {lab}: G1={100*g1.mean():.1f}% G2={100*g2.mean():.1f}%; OR={OR:.2f}, p={p:.1e}')
gradient(neg,'is_ERpos','ER+ ')
gradient(neg,'is_LumA','LumA')
gradient(neg,'is_ILC','ILC ')

log('\n'+'='*70)
log('SIDE-BY-SIDE SUMMARY (METABRIC numbers from prior run)')
log('='*70)
log("""
                          TCGA (RNA-seq)        METABRIC (microarray)
LumA gradient G1->G2      [see [3] above]       28.2%->53.8%  OR 2.97  p3e-27
ER+ gradient  G1->G2      [see [3] above]       72.7%->91.3%  OR 3.91  p2e-23
ILC enrichment G1->G2     [see [3] above]       7.4%->8.6%    OR 1.18  p0.37
ILC vs IDC ERBB2 (cont.)  [see [1] above]       ns (p0.11; ER+ p0.94)
decile-ILC rho            [see [2] above]       0.49 (ns)
""")
log('INTERPRETATION KEY:')
log(' - If LumA/ER+ ORs are SIMILAR magnitude on both platforms => microarray is')
log('   NOT attenuating ERBB2 signal => ILC non-replication is biological/cohort.')
log(' - If TCGA ILC effect is large but METABRIC null while LumA matches => ILC is')
log('   either cohort-specific or RNA-seq-specific (probe issue) - flag for caution.')

with open('cross_platform_compare_results.txt','w',encoding='utf-8') as f: f.write('\n'.join(out))
print('\nWritten cross_platform_compare_results.txt')
