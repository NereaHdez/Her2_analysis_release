import pandas as pd, numpy as np, sys, io, warnings
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
warnings.filterwarnings('ignore')
import gget
import os, sys
DATA_ROOT = os.environ.get('HER2_DATA_DIR', os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)))))


DATA_DIR = DATA_ROOT + os.sep

results = pd.read_csv(DATA_DIR + 'deseq2_G2vsG1_results.csv', index_col=0)
results.index = results.index.str.split('.').str[0]

sig_up_g2 = results[(results['padj']<0.05) & (results['log2FoldChange']>0.5)].index.tolist()
sig_up_g1 = results[(results['padj']<0.05) & (results['log2FoldChange']<-0.5)].index.tolist()
print(f"G2-up: {len(sig_up_g2)} genes  |  G1-up: {len(sig_up_g1)} genes")

# ── Convertir top 60 Ensembl IDs a gene symbols ──────────────────────
print("\nConverting Ensembl IDs to gene symbols...")
top60_up = sig_up_g2[:60]
top60_dn = sig_up_g1[:60]

try:
    info_up = gget.info(top60_up, verbose=False)
    syms_up = info_up['primary_gene_name'].dropna().tolist() if info_up is not None else []
    print(f"G2-up symbols (top 20): {syms_up[:20]}")
except Exception as e:
    print(f"gget.info G2: {e}")
    syms_up = []

try:
    info_dn = gget.info(top60_dn, verbose=False)
    syms_dn = info_dn['primary_gene_name'].dropna().tolist() if info_dn is not None else []
    print(f"G1-up symbols (top 20): {syms_dn[:20]}")
except Exception as e:
    print(f"gget.info G1: {e}")
    syms_dn = []

# ── Pathway enrichment: genes G2-up ─────────────────────────────────
print("\n\n=== ENRICHR: G2-upregulated genes ===")
for db in ['MSigDB_Hallmark_2020', 'KEGG_2021_Human', 'Reactome_2022']:
    try:
        genes = syms_up[:50] if syms_up else top60_up[:50]
        df = gget.enrichr(genes, database=db)
        if df is not None and len(df) > 0:
            print(f"\n--- {db} ---")
            cols = [c for c in ['path_name','adj_p_val','overlap_genes'] if c in df.columns]
            print(df[cols].head(8).to_string(index=False))
    except Exception as e:
        print(f"{db}: {e}")

# ── Pathway enrichment: genes G1-up ─────────────────────────────────
print("\n\n=== ENRICHR: G1-upregulated genes (Basal/TNBC) ===")
for db in ['MSigDB_Hallmark_2020', 'KEGG_2021_Human']:
    try:
        genes = syms_dn[:50] if syms_dn else top60_dn[:50]
        df = gget.enrichr(genes, database=db)
        if df is not None and len(df) > 0:
            print(f"\n--- {db} ---")
            cols = [c for c in ['path_name','adj_p_val','overlap_genes'] if c in df.columns]
            print(df[cols].head(6).to_string(index=False))
    except Exception as e:
        print(f"{db}: {e}")

# ── Separacion G2: transcripcional vs CNA-driven ────────────────────
print("\n\n=== G2 DECOMPOSITION: transcriptional vs CNA-driven ===")
# Genes del amplicon 17q12 en los top DE
chr17_amplicon = ['ENSG00000141736','ENSG00000141738','ENSG00000161395',
                  'ENSG00000141744','ENSG00000174343','ENSG00000108576',
                  'ENSG00000091947','ENSG00000156096']
amplicon_in_top = [g for g in sig_up_g2[:100] if g in chr17_amplicon]
print(f"17q12 amplicon genes in top 100 G2-up: {len(amplicon_in_top)}")
print(f"  {amplicon_in_top}")

# % de genes G2-up que estan en el amplicon ERBB2 vs LumA transcriptional
# Genes clasicos LumA (ESR1, PGR, FOXA1, GATA3, XBP1, TFF1, MLPH):
luma_ensembl = {
    'ESR1':'ENSG00000091831', 'PGR':'ENSG00000082175',
    'FOXA1':'ENSG00000129514', 'GATA3':'ENSG00000107485',
    'XBP1':'ENSG00000100219', 'TFF1':'ENSG00000160182',
    'MLPH':'ENSG00000115648', 'BCL2':'ENSG00000171791',
    'CCND1':'ENSG00000110092',
}
luma_in_g2 = [(sym, eid) for sym, eid in luma_ensembl.items() if eid in sig_up_g2]
print(f"\nClassic LumA genes UP in G2: {len(luma_in_g2)}")
for sym, eid in luma_in_g2:
    row = results.loc[eid] if eid in results.index else None
    if row is not None:
        print(f"  {sym} ({eid}): LFC={row['log2FoldChange']:.3f}, padj={row['padj']:.2e}")

# Basal markers in G1-up
basal_ensembl = {
    'KRT5':'ENSG00000197386', 'KRT14':'ENSG00000186081',
    'CDH3':'ENSG00000062038', 'TP63':'ENSG00000073282',
    'EGFR':'ENSG00000146648',
}
basal_in_g1 = [(sym, eid) for sym, eid in basal_ensembl.items() if eid in sig_up_g1]
print(f"\nClassic Basal genes UP in G1: {len(basal_in_g1)}")
for sym, eid in basal_in_g1:
    row = results.loc[eid] if eid in results.index else None
    if row is not None:
        print(f"  {sym} ({eid}): LFC={row['log2FoldChange']:.3f}, padj={row['padj']:.2e}")

print("\nDone.")
