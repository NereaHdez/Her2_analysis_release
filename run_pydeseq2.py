import pandas as pd, numpy as np, sys, io, os, warnings
import os, sys
DATA_ROOT = os.environ.get('HER2_DATA_DIR', os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)))))

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
warnings.filterwarnings('ignore')

DATA_DIR = DATA_ROOT + os.sep
FIGURES_DIR = DATA_DIR + os.path.join('her2_lnbi_paper', 'figures', '')

# ── 1. Cargar count matrix y metadatos ───────────────────────────────
print("Loading count matrix...")
counts = pd.read_parquet(DATA_DIR + 'TCGA_BRCA_star_counts_matrix.parquet')
print(f"  Matrix: {counts.shape}  (genes x samples)")

# Cargar metadatos clínicos para reconstruir G1/G2
clin = pd.read_csv(DATA_DIR + 'clinical_master.csv', low_memory=False)
pancan = pd.read_csv(DATA_DIR + r'brca_tcga_pan_can_atlas_2018_clinical_data (2).tsv', sep='\t', low_memory=False)
erbb2 = pd.read_csv(DATA_DIR + 'erbb2_fpkm.csv', header=None, names=['barcode','ERBB2_log2'], skiprows=1)
erbb2['pid'] = erbb2['barcode'].str[:12]
erbb2 = erbb2.sort_values('barcode').groupby('pid').first().reset_index()

clin['pid'] = clin['patient_id'].str[:12]
pancan['pid'] = pancan['Patient ID'].str[:12]
df = clin.merge(erbb2[['pid','ERBB2_log2']], on='pid', how='inner')
df = df.merge(pancan[['pid','Subtype','Disease Free (Months)','Disease Free Status']], on='pid', how='left')

# Clasificar HER2 y grupos G1/G2
def classify_ihc(row):
    s = str(row.get('her2_ihc_score','')).strip()
    f = str(row.get('her2_fish_status','')).strip()
    if s == '2+':
        if f == 'Positive': return 'Positive'
        elif f == 'Negative': return 'Negative'
        return None
    if s in ['3+']: return 'Positive'
    if s in ['0','1+']: return 'Negative'
    return None

df['her2_class'] = df.apply(classify_ihc, axis=1)
ds = df[df['her2_class'].notna()].copy()
MEDIAN_ERBB2 = ds['ERBB2_log2'].median()
ds['group'] = np.where(
    (ds['her2_class']=='Negative') & (ds['ERBB2_log2'] < MEDIAN_ERBB2), 'G1',
    np.where((ds['her2_class']=='Negative') & (ds['ERBB2_log2'] >= MEDIAN_ERBB2), 'G2',
    np.where((ds['her2_class']=='Positive') & (ds['ERBB2_log2'] < MEDIAN_ERBB2), 'G3', 'G4')))

hn = ds[ds['her2_class']=='Negative'][['pid','group','er_ihc_status']].dropna(subset=['group'])
g1g2 = hn[hn['group'].isin(['G1','G2'])].drop_duplicates('pid').set_index('pid')
print(f"G1/G2 samples: {len(g1g2)} (G1={sum(g1g2['group']=='G1')}, G2={sum(g1g2['group']=='G2')})")

# ── 2. Alinear samples con count matrix ──────────────────────────────
shared = [p for p in g1g2.index if p in counts.columns]
print(f"Samples with counts: {len(shared)}")

count_sub = counts[shared].T.astype(int)   # samples x genes
meta = g1g2.loc[shared].copy()
meta['er_status'] = meta['er_ihc_status'].fillna('Unknown')
meta['group'] = pd.Categorical(meta['group'], categories=['G1','G2'])

# ── 3. Filtro de genes ────────────────────────────────────────────────
gene_sums = count_sub.sum(axis=0)
keep = gene_sums[gene_sums >= 10].index
count_filt = count_sub[keep]
print(f"Genes after filter (sum>=10): {len(keep):,}")

# ── 4. PyDESeq2 ──────────────────────────────────────────────────────
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

print("\nRunning PyDESeq2 (this takes ~10-20 min)...")
dds = DeseqDataSet(
    counts=count_filt,
    metadata=meta[['group','er_status']],
    design_factors=['er_status','group'],
    ref_level=[['group','G1']],
    quiet=False
)
dds.deseq2()

print("Running Wald test: G2 vs G1...")
stat_res = DeseqStats(dds, contrast=['group','G2','G1'], quiet=False)
stat_res.summary()

results = stat_res.results_df.copy().sort_values('padj')
results.to_csv(DATA_DIR + 'deseq2_G2vsG1_results.csv')

sig = results[(results['padj']<0.05) & (results['log2FoldChange'].abs()>0.5)]
print(f"\n=== RESULTS ===")
print(f"Total genes tested: {len(results):,}")
print(f"Significant (padj<0.05, |LFC|>0.5): {len(sig):,}")
print(f"  Up in G2: {(sig['log2FoldChange']>0).sum()}")
print(f"  Up in G1: {(sig['log2FoldChange']<0).sum()}")

print("\nTop 20 UP in G2 (mRNA-high/ILC-enriched):")
up = results[results['log2FoldChange']>0].head(20)[['log2FoldChange','padj']]
print(up.to_string())

print("\nTop 20 UP in G1 (mRNA-low/Basal-enriched):")
dn = results[results['log2FoldChange']<0].head(20)[['log2FoldChange','padj']]
print(dn.to_string())

# ── 5. Volcano plot ───────────────────────────────────────────────────
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

fig, axes = plt.subplots(1, 2, figsize=(15, 6))
fig.subplots_adjust(wspace=0.35)

ax = axes[0]
res_plot = results.dropna(subset=['padj','log2FoldChange']).copy()
res_plot['neglog10p'] = -np.log10(res_plot['padj'].clip(lower=1e-300))

colors = np.where(
    (res_plot['padj']<0.05)&(res_plot['log2FoldChange']>0.5), '#D6604D',
    np.where((res_plot['padj']<0.05)&(res_plot['log2FoldChange']<-0.5),'#4393C3','#CCCCCC'))
ax.scatter(res_plot['log2FoldChange'], res_plot['neglog10p'],
           c=colors, alpha=0.4, s=6, linewidths=0)
ax.axhline(-np.log10(0.05), color='grey', lw=0.8, ls='--', alpha=0.6)
ax.axvline(0.5, color='grey', lw=0.8, ls='--', alpha=0.6)
ax.axvline(-0.5, color='grey', lw=0.8, ls='--', alpha=0.6)

# Label top genes
for idx in list(results[results['log2FoldChange']>0].head(10).index) + \
           list(results[results['log2FoldChange']<0].head(10).index):
    row = res_plot.loc[idx] if idx in res_plot.index else None
    if row is None: continue
    lfc = row['log2FoldChange']; logp = row['neglog10p']
    ax.annotate(idx.split('.')[0], (lfc, logp), fontsize=5.5, ha='center',
                xytext=(lfc+0.08*np.sign(lfc), logp+1.5))

patches = [mpatches.Patch(color='#D6604D', label=f"G2-up ({(sig['log2FoldChange']>0).sum()})"),
           mpatches.Patch(color='#4393C3', label=f"G1-up ({(sig['log2FoldChange']<0).sum()})"),
           mpatches.Patch(color='#CCCCCC', label='NS')]
ax.legend(handles=patches, fontsize=8.5)
ax.set_xlabel('Log2 Fold Change (G2 vs G1)')
ax.set_ylabel('-log10(padj)')
ax.set_title('A. Volcano Plot: G2 vs G1 (HER2-neg)\nPyDESeq2, covariate ER status', fontsize=10)

# MA plot
ax2 = axes[1]
bm = np.log10(res_plot['baseMean'].clip(lower=0.01)+1)
lfc = res_plot['log2FoldChange']
sig_mask = (res_plot['padj']<0.05)&(lfc.abs()>0.5)
ax2.scatter(bm[~sig_mask], lfc[~sig_mask], c='#CCCCCC', alpha=0.25, s=4)
ax2.scatter(bm[sig_mask&(lfc>0)], lfc[sig_mask&(lfc>0)], c='#D6604D', alpha=0.6, s=6, label='G2-high')
ax2.scatter(bm[sig_mask&(lfc<0)], lfc[sig_mask&(lfc<0)], c='#4393C3', alpha=0.6, s=6, label='G1-high')
ax2.axhline(0, color='black', lw=0.8)
ax2.set_xlabel('log10(Mean Expression + 1)')
ax2.set_ylabel('Log2 Fold Change')
ax2.set_title('B. MA Plot', fontsize=10)
ax2.legend(fontsize=8.5)

plt.suptitle('Differential Gene Expression: G2 vs G1 (HER2-neg)\nPyDESeq2 — TCGA-BRCA raw counts',
             fontsize=12, y=1.01, fontweight='bold')
plt.tight_layout()
plt.savefig(FIGURES_DIR + 'fig_deseq2_volcano.pdf', bbox_inches='tight', dpi=300)
print(f"\nFigure saved: {FIGURES_DIR}fig_deseq2_volcano.pdf")
print("DONE")
