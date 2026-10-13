"""
Fig 3 (GSEA) in Nature style. Reuses the exact seed=0 prerank logic from
regen_gsea_figure.py (NES locked) and redraws with nature_style.
Reads the locked NES table from cache if present to avoid re-querying mygene.
"""
import warnings; warnings.filterwarnings('ignore')
import os, sys
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import nature_style as NS; NS.apply()
FIG = os.path.join('her2_lnbi_paper','figures','')
CACHE = 'gsea_nes_cache.csv'

def compute_nes():
    import gseapy as gp, mygene
    mg = mygene.MyGeneInfo()
    def ranked(path):
        d = pd.read_csv(path, index_col=0); d.index = d.index.str.split('.').str[0]
        d = d.dropna(subset=['stat'])
        sym = mg.querymany(d.index.tolist(), scopes='ensembl.gene', fields='symbol',
                           species='human', as_dataframe=True, verbose=False)['symbol'].dropna()
        d = d.join(sym).dropna(subset=['symbol']); d = d[d['symbol']!='ERBB2']
        return d.groupby('symbol')['stat'].mean().sort_values(ascending=False)
    def gsea(rnk):
        r = gp.prerank(rnk=rnk.reset_index(), gene_sets='MSigDB_Hallmark_2020',
                       permutation_num=1000, seed=0, min_size=5, max_size=2000,
                       outdir=None, no_plot=True, verbose=False).res2d
        r['NES']=pd.to_numeric(r['NES'],errors='coerce'); r['FDR']=pd.to_numeric(r['FDR q-val'],errors='coerce')
        return r.set_index('Term')[['NES','FDR']]
    g21 = gsea(ranked('deseq2_G2vsG1_results.csv'))
    g24 = gsea(ranked('deseq2_G2vsG4_results.csv'))
    m = g21.join(g24, lsuffix='_21', rsuffix='_24', how='outer')
    m.to_csv(CACHE)
    return m

if os.path.exists(CACHE):
    print('[gsea] using cached NES table'); m = pd.read_csv(CACHE, index_col=0)
else:
    print('[gsea] computing NES (seed=0, requires network for mygene)...'); m = compute_nes()

sig = m[(m['FDR_21']<0.05)|(m['FDR_24']<0.05)].copy().sort_values('NES_21')
def stars(f): return '***' if f<1e-3 else '**' if f<1e-2 else '*' if f<0.05 else ''

fig, ax = plt.subplots(figsize=NS.figsize_double(max(70, 4.6*len(sig))))
y = np.arange(len(sig)); h=0.4
for i,(term,row) in enumerate(sig.iterrows()):
    n21,n24 = row['NES_21'], row['NES_24']
    c21 = NS.PALETTE['G2'] if n21>0 else NS.PALETTE['G1']
    c24 = NS.PALETTE['G2'] if n24>0 else NS.PALETTE['G4']
    if not np.isnan(n21):
        ax.barh(i+h/2, n21, height=h, color=c21, edgecolor='black', lw=0.3)
        ax.text(n21+0.05*np.sign(n21), i+h/2, stars(row['FDR_21']), va='center',
                ha='left' if n21>0 else 'right', fontsize=6)
    if not np.isnan(n24):
        ax.barh(i-h/2, n24, height=h, color=c24, edgecolor='black', lw=0.3, hatch='////')
ax.set_yticks(y); ax.set_yticklabels([t.replace('_',' ') for t in sig.index], fontsize=6)
ax.axvline(0, color='black', lw=0.6)
ax.set_xlabel('Normalised enrichment score (NES)')
leg = [mpatches.Patch(color=NS.PALETTE['G2'], label='Enriched in N-High'),
       mpatches.Patch(color=NS.PALETTE['G1'], label='Enriched in N-Low (solid)'),
       mpatches.Patch(facecolor=NS.PALETTE['G4'], hatch='////', label='N-High vs P-High (hatched)')]
ax.legend(handles=leg, fontsize=6, loc='lower right')
NS.save_figure(fig, 'Fig_GSEA_comparison_panel', figures_dir=FIG, formats=('pdf','png'))
plt.close(fig)
# key values
for t in ['Estrogen Response Early','Estrogen Response Late']:
    if t in m.index: print(f'  {t}: G2vG1 NES={m.loc[t,"NES_21"]:+.2f} (FDR {m.loc[t,"FDR_21"]:.2g})')
print('done')
