"""Triangulation of FUSCC source data against our TCGA analyses.
 #1 DEG signature concordance (FUSCC HER2-low vs HER2-0  vs  our TCGA G2 vs G1)
 #4 17q12 amplicon in TCGA: FUSCC's TCGA analysis (Fig S10e-g) vs ours (erbb2_gistic_cna)
 #5 Driver-mutation frequencies HER2-0 vs HER2-low (FUSCC oncoprint Fig S10d) vs our TCGA G1/G2
"""
import pandas as pd, numpy as np, sys, io, os
from scipy import stats
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import warnings; warnings.filterwarnings('ignore')

HER2 = '../../'                      # her2/ root (relative to fuscc_analysis)
XL = pd.ExcelFile('../Minimum dataset.xlsx')
LOG=[]
def p(*a):
    s=' '.join(str(x) for x in a); print(s); LOG.append(s)

# ============================================================
# #1  DEG SIGNATURE CONCORDANCE
# ============================================================
p('='*72); p('#1  DEG SIGNATURE CONCORDANCE (FUSCC HER2-low vs HER2-0  ~  TCGA G2 vs G1)'); p('='*72)

def load_fuscc_deg(sheet):
    r = XL.parse(sheet, header=None)
    d = pd.DataFrame({'symbol': r.iloc[1:,0].astype(str),
                      'lfc': pd.to_numeric(r.iloc[1:,1],errors='coerce'),
                      'padj': pd.to_numeric(r.iloc[1:,3],errors='coerce')}).dropna(subset=['lfc'])
    return d.drop_duplicates('symbol').set_index('symbol')
f3d = load_fuscc_deg('Fig 3d')   # tentatively HR-positive
f3e = load_fuscc_deg('Fig 3e')   # tentatively HR-negative
p(f'FUSCC DEG sheets: 3d n={len(f3d)} (sig padj<0.05: {(f3d.padj<0.05).sum()}),  3e n={len(f3e)} (sig: {(f3e.padj<0.05).sum()})')

# our TCGA G2 vs G1
tcga = pd.read_csv(HER2+'deseq2_G2vsG1_results.csv')
tcga = tcga.rename(columns={tcga.columns[0]:'ensembl'})
tcga['ensembl'] = tcga['ensembl'].str.split('.').str[0]

# map TCGA ensembl -> symbol (mygene), restricted to genes significant in either FUSCC sheet to limit query
sig_syms = sorted(set(f3d[f3d.padj<0.05].index) | set(f3e[f3e.padj<0.05].index))
try:
    import mygene
    mg = mygene.MyGeneInfo()
    res = mg.querymany(sig_syms, scopes='symbol', fields='ensembl.gene', species='human', verbose=False)
    sym2ens={}
    for r in res:
        if 'ensembl' in r:
            e=r['ensembl']; g=e[0]['gene'] if isinstance(e,list) else e['gene']
            sym2ens[r['query']]=g
    p(f'mapped {len(sym2ens)}/{len(sig_syms)} FUSCC-significant symbols to Ensembl')
    online=True
except Exception as e:
    p('mygene mapping failed (offline?):',e); sym2ens={}; online=False

if sym2ens:
    ens2lfc = dict(zip(tcga['ensembl'], tcga['log2FoldChange']))
    ens2padj = dict(zip(tcga['ensembl'], tcga['padj']))
    for name,fd in [('3d (HR+? )',f3d),('3e (HR-? )',f3e)]:
        rows=[]
        for sym,row in fd[fd.padj<0.05].iterrows():
            e=sym2ens.get(sym)
            if e and e in ens2lfc and not np.isnan(ens2lfc[e]):
                rows.append((row['lfc'], ens2lfc[e], ens2padj.get(e,np.nan)))
        if len(rows)<10: p(f'  sheet {name}: too few mapped ({len(rows)})'); continue
        a=np.array(rows)
        rho,pv=stats.spearmanr(a[:,0],a[:,1]); pr,_=stats.pearsonr(a[:,0],a[:,1])
        signagree=np.mean(np.sign(a[:,0])==np.sign(a[:,1]))
        both_sig=np.mean((a[:,2]<0.05))
        p(f'  FUSCC {name} sig genes mapped to TCGA: n={len(rows)}')
        p(f'    log2FC Spearman rho={rho:+.3f} (p={pv:.1e}), Pearson r={pr:+.3f}, sign-agreement={signagree*100:.0f}%')
        p(f'    of these, also padj<0.05 in TCGA G2vsG1: {both_sig*100:.0f}%')
        if name.startswith('3d'):
            pd.DataFrame(a[:,:2],columns=['fuscc_lfc','tcga_lfc']).to_csv('deg_pairs_3d.csv',index=False)

# ============================================================
# #4  17q12 AMPLICON IN TCGA: FUSCC vs OURS
# ============================================================
p('\n'+'='*72); p('#4  17q12 AMPLICON IN TCGA (FUSCC Fig S10e-g  vs  our erbb2_gistic_cna)'); p('='*72)
r = XL.parse('Fig S10e-g', header=None)
fa = pd.DataFrame({'pid':r.iloc[1:,0],'amp':r.iloc[1:,2],'her2':r.iloc[1:,4]}).dropna()
p('FUSCC re-analysis of TCGA:')
for g in ['HER2_0','HER2_low']:
    s=fa[fa.her2==g]; p(f'   {g:9s} n={len(s):3d}  17q12 Ga(gain/amp) = {np.mean(s.amp=="Ga")*100:.1f}%')
# ours
gis = pd.read_csv(HER2+'erbb2_gistic_cna.csv'); gis.columns=['pid','gistic']
clin = pd.read_csv(HER2+'clinical_master_con_pam50.csv')
# IHC score: 0 = HER2-0 ; 1+/2+ (and HER2-negative) = HER2-low-ish. Use her2_ihc_score_num
clin['pid']=clin['patient_id']
mg2 = clin.merge(gis,on='pid',how='inner')
p(f'Ours (TCGA, n with GISTIC+IHC={len(mg2.dropna(subset=["her2_ihc_score_num"]))}):')
sc = mg2.dropna(subset=['her2_ihc_score_num'])
for lab,mask in [('IHC 0 (HER2-0)',sc.her2_ihc_score_num==0),
                 ('IHC 1+/2+ (HER2-low)',sc.her2_ihc_score_num.isin([1,2]))]:
    s=sc[mask]
    p(f'   {lab:22s} n={len(s):3d}  GISTIC gain/amp(>=1) = {np.mean(s.gistic>=1)*100:.1f}%  high-amp(==2) = {np.mean(s.gistic>=2)*100:.1f}%')

# ============================================================
# #5  DRIVER MUTATIONS HER2-0 vs HER2-low  (FUSCC oncoprint)
# ============================================================
p('\n'+'='*72); p('#5  DRIVER-MUTATION FREQUENCIES HER2-0 vs HER2-low'); p('='*72)
r = XL.parse('Fig S10d', header=None)
genes = [g for g in r.iloc[2:,0].tolist() if isinstance(g,str)]
grp_raw = r.iloc[1,1:].astype(str)
def mapg(x):
    if x.startswith('HER2-0'): return 'HER2_0'
    if x.startswith('HER2-low'): return 'HER2_low'
    if 'posi' in x: return 'HER2_positive'
    return None
grp = grp_raw.map(mapg)
mat = r.iloc[2:2+len(genes), 1:].copy(); mat.index=genes
mat.columns = grp.values
def freq(gene, group):
    cells = mat.loc[gene, mat.columns==group]
    return np.mean(cells.notna() & (cells.astype(str)!='nan') & (cells.astype(str)!='None'))
n0=np.sum(grp=='HER2_0'); nlow=np.sum(grp=='HER2_low')
p(f'FUSCC oncoprint: HER2-0 n={n0}, HER2-low n={nlow}')
p(f'  {"gene":8s} {"HER2-0%":>8s} {"HER2-low%":>10s}   (our TCGA G1 / G2 for reference)')
ref={'PIK3CA':(30.1,44.4),'TP53':(43.8,15.0),'GATA3':(8.4,16.9),'CDH1':(9.6,19.4)}
mrows=[]
for g in ['PIK3CA','TP53','GATA3','MAP3K1','PTEN','NF1','AKT1','CBFB']:
    if g in mat.index:
        f0,fl=freq(g,'HER2_0')*100, freq(g,'HER2_low')*100
        p(f'  {g:8s} {f0:8.1f} {fl:10.1f}   {ref.get(g,("",""))}')
        mrows.append({'gene':g,'fuscc_h0':f0,'fuscc_low':fl,
                      'tcga_g1':ref.get(g,(np.nan,np.nan))[0],'tcga_g2':ref.get(g,(np.nan,np.nan))[1]})
pd.DataFrame(mrows).to_csv('mut_freqs.csv',index=False)

with open('results_triangulation.txt','w',encoding='utf-8') as f: f.write('\n'.join(LOG))
p('\nSaved results_triangulation.txt')
