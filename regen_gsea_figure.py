"""
regen_gsea_figure.py — regenera Fig_GSEA_comparison_panel con NES fijado (seed=0)
================================================================================
Calcula DESeq2 G2-vs-G4 (pydeseq2, faltaba en disco), corre prerank GSEA Hallmark
con semilla fija en ambos contrastes (G2vG1 desde csv existente; G2vG4 nuevo),
ERBB2 excluido del ranking, y dibuja barras pareadas (solido=G2vG1, rayado=G2vG4).
"""
import sys, os, warnings
warnings.filterwarnings('ignore')
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import gseapy as gp, mygene
sys.path.insert(0, 'tcga_pipeline'); from common import load_data, FIGURES_DIR, DATA_DIR, COL
ds = load_data()['ds']

# ---------- 1. DESeq2 G2 vs G4 (si no existe) ----------
G2G4 = 'deseq2_G2vsG4_results.csv'
if not os.path.exists(G2G4):
    print('[deseq2] calculando G2 vs G4 con pydeseq2...')
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    counts = pd.read_parquet(DATA_DIR + 'TCGA_BRCA_star_counts_matrix.parquet')
    counts.columns = [str(c)[:12] for c in counts.columns]
    pids = ds[ds.group.isin(['G2','G4'])][['pid','group']].drop_duplicates('pid')
    pids = pids[pids.pid.isin(counts.columns)]
    X = counts[pids.pid.tolist()].T            # samples x genes
    X = X.loc[:, (X.sum(0) > 0)]
    X = X.round().astype(int)
    meta = pids.set_index('pid').loc[X.index]
    meta.columns = ['condition']
    dds = DeseqDataSet(counts=X, metadata=meta, design_factors='condition', quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=['condition','G2','G4'], quiet=True)
    st.summary()
    res = st.results_df
    res.to_csv(G2G4)
    print(f'[deseq2] guardado {G2G4} ({len(res)} genes)')

# ---------- 2. ranking + GSEA prerank (seed=0) ----------
mg = mygene.MyGeneInfo()
def ranked(path):
    d = pd.read_csv(path, index_col=0); d.index = d.index.str.split('.').str[0]
    d = d.dropna(subset=['stat'])
    sym = mg.querymany(d.index.tolist(), scopes='ensembl.gene', fields='symbol',
                       species='human', as_dataframe=True, verbose=False)['symbol'].dropna()
    d = d.join(sym).dropna(subset=['symbol'])
    d = d[d['symbol'] != 'ERBB2']
    return d.groupby('symbol')['stat'].mean().sort_values(ascending=False)

def gsea(rnk):
    r = gp.prerank(rnk=rnk.reset_index(), gene_sets='MSigDB_Hallmark_2020',
                   permutation_num=1000, seed=0, min_size=5, max_size=2000,
                   outdir=None, no_plot=True, verbose=False).res2d
    r['NES'] = pd.to_numeric(r['NES'], errors='coerce')
    r['FDR'] = pd.to_numeric(r['FDR q-val'], errors='coerce')
    return r.set_index('Term')[['NES','FDR']]

print('[gsea] G2 vs G1...'); g21 = gsea(ranked('deseq2_G2vsG1_results.csv'))
print('[gsea] G2 vs G4...'); g24 = gsea(ranked(G2G4))

# ---------- 3. figura barras pareadas ----------
m = g21.join(g24, lsuffix='_21', rsuffix='_24', how='outer')
sig = m[(m['FDR_21'] < 0.05) | (m['FDR_24'] < 0.05)].copy()
sig = sig.sort_values('NES_21')
def stars(f):
    return '***' if f < 0.001 else '**' if f < 0.01 else '*' if f < 0.05 else ''
y = np.arange(len(sig)); h = 0.4
fig, ax = plt.subplots(figsize=(8.5, max(5, 0.34*len(sig))))
for i,(term,row) in enumerate(sig.iterrows()):
    n21, n24 = row['NES_21'], row['NES_24']
    c21 = COL['G2'] if n21 > 0 else COL['G1']
    c24 = COL['G2'] if n24 > 0 else COL['G4']
    if not np.isnan(n21):
        ax.barh(i+h/2, n21, height=h, color=c21, edgecolor='black', lw=0.4)
        ax.text(n21+0.05*np.sign(n21), i+h/2, stars(row['FDR_21']), va='center',
                ha='left' if n21>0 else 'right', fontsize=7)
    if not np.isnan(n24):
        ax.barh(i-h/2, n24, height=h, color=c24, edgecolor='black', lw=0.4, hatch='////')
ax.set_yticks(y); ax.set_yticklabels([t.replace('_',' ') for t in sig.index], fontsize=7.5)
ax.axvline(0, color='black', lw=0.8)
ax.set_xlabel('Normalised Enrichment Score (NES)')
ax.set_title('Hallmark GSEA: G2 vs G1 (solid) and G2 vs G4 (hatched)\nERBB2 excluded; seed=0', fontsize=10)
leg = [mpatches.Patch(color=COL['G2'], label='Enriched in G2'),
       mpatches.Patch(color=COL['G1'], label='Enriched in G1'),
       mpatches.Patch(color=COL['G4'], label='Enriched in G4')]
ax.legend(handles=leg, fontsize=8, loc='lower right')
fig.tight_layout()
fig.savefig(FIGURES_DIR + 'Fig_GSEA_comparison_panel.png', dpi=200, bbox_inches='tight')
fig.savefig(FIGURES_DIR + 'Fig_GSEA_comparison_panel.pdf', bbox_inches='tight')
plt.close(fig)

# ---------- 4. valores clave para el texto ----------
print('\n=== NES clave (LOCK) ===')
for term in ['Estrogen Response Early','Estrogen Response Late','Allograft Rejection',
             'Interferon Gamma Response','MYC Targets V1','E2F Targets','mTORC1 Signaling',
             'G2-M Checkpoint']:
    if term in m.index:
        r = m.loc[term]
        print(f'  {term:28s} G2vG1 NES={r["NES_21"]:+.2f} (FDR {r["FDR_21"]:.3g}) | '
              f'G2vG4 NES={r["NES_24"]:+.2f} (FDR {r["FDR_24"]:.3g})')
print(f'\nFigura -> {FIGURES_DIR}Fig_GSEA_comparison_panel.pdf  ({len(sig)} gene sets)')
