"""C1 (adenda C): expresión diferencial (PyDESeq2) y GSEA preordenada Hallmark.
Contrastes: GH− frente a GL− (TCGA y SCAN-B) y GH− frente a GH+ (TCGA). Ranking = estadístico de Wald sin ERBB2
(sensibilidad: sin todo el amplicón 17q12). Necesita pydeseq2 y gseapy. Escribe resultados/capas/C1_*.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import gseapy as gp
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

R = Path(__file__).resolve().parents[1]
D, OUT = R / 'datos', R / 'resultados' / 'capas'
OUT.mkdir(parents=True, exist_ok=True)
AMPLICON = ['ERBB2', 'GRB7', 'STARD3', 'MIEN1', 'PGAP3', 'PNMT', 'TCAP']
GMT = D / 'capas' / 'hallmark_2020.gmt'
NCPU = 4
lineas = []


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    lineas.append(s)


def conteos_tcga(pacientes):
    """Conteos enteros por símbolo para los pacientes pedidos (misma muestra 01 que construye_tcga_xena.py)."""
    mu = pd.read_csv(D / 'tcga_muestras.csv').set_index('paciente').loc[pacientes, 'muestra']
    mapa = pd.read_csv(D / 'mapa_ensembl_simbolo.csv').set_index('gene_id')['gene_name']
    partes = []
    for trozo in pd.read_csv(D / 'TCGA-BRCA.star_counts.tsv.gz', sep='\t', index_col=0, chunksize=5000, usecols=lambda c: c == 'Ensembl_ID' or c in set(mu.values) or c == 'xena_sample'):
        c = np.round(np.power(2.0, trozo) - 1).clip(lower=0)
        c['gen'] = mapa.reindex(c.index).values
        partes.append(c.dropna(subset=['gen']))
    c = pd.concat(partes).groupby('gen').sum()
    c = c[mu.values]
    c.columns = mu.index
    return c.T.astype(int)


def conteos_scanb(muestras):
    c = pd.read_csv(D / 'scanb' / 'GSE202203_RawCounts_gene_3207.tsv.gz', sep='\t', index_col=0)
    c = c.groupby(level=0).sum()[muestras]
    return np.round(c).clip(lower=0).T.astype(int)


def deseq(cont, grupo, ref, nombre):
    cont = cont.loc[:, cont.sum(0) >= 10]
    meta = pd.DataFrame({'grupo': grupo.loc[cont.index].values}, index=cont.index)
    dds = DeseqDataSet(counts=cont, metadata=meta, design='~grupo', refit_cooks=True, inference=DefaultInference(n_cpus=NCPU), quiet=True)
    dds.deseq2()
    otro = [g for g in meta.grupo.unique() if g != ref][0]
    st = DeseqStats(dds, contrast=['grupo', otro, ref], inference=DefaultInference(n_cpus=NCPU), quiet=True)
    st.summary()
    res = st.results_df
    res.to_csv(OUT / f'C1_deseq_{nombre}.tsv', sep='\t')
    sig = res[(res.padj < 0.05) & (res.log2FoldChange.abs() > 1)]
    log(f'  {nombre}: {len(cont)} muestras, {cont.shape[1]} genes; |log2FC| > 1 y FDR < 0,05: {len(sig)} '
        f'({(sig.log2FoldChange > 0).sum()} más altos en {otro}, {(sig.log2FoldChange < 0).sum()} más altos en {ref})')
    return res


def gsea(res, nombre, quitar):
    rk = res['stat'].dropna()
    rk = rk[~rk.index.isin(quitar)].sort_values(ascending=False)
    pre = gp.prerank(rnk=rk, gene_sets=str(GMT), permutation_num=1000, seed=0, threads=NCPU, min_size=15, max_size=500, outdir=None, verbose=False)
    t = pre.res2d[['Term', 'NES', 'NOM p-val', 'FDR q-val']].copy()
    t['NES'] = t.NES.astype(float)
    t['FDR q-val'] = t['FDR q-val'].astype(float)
    t = t.sort_values('NES', ascending=False)
    t.to_csv(OUT / f'C1_gsea_{nombre}.tsv', sep='\t', index=False)
    sig = t[t['FDR q-val'] < 0.05]
    log(f'    GSEA {nombre}: FDR < 0,05 arriba: ' + '; '.join(f'{r.Term} {r.NES:+.2f}' for r in sig[sig.NES > 0].head(6).itertuples()))
    log(f'    GSEA {nombre}: FDR < 0,05 abajo: ' + '; '.join(f'{r.Term} {r.NES:+.2f}' for r in sig[sig.NES < 0].tail(6).itertuples()))
    e = t[t.Term.str.contains('Estrogen Response Early')].iloc[0]
    return e.NES, e['FDR q-val']


if __name__ == '__main__':
    res_t = pd.read_csv(R / 'resultados' / 'fig_tcga.csv', index_col=0)
    res_s = pd.read_csv(R / 'resultados' / 'fig_scanb.csv', index_col=0)
    criterio = {}
    log('## C1. DESeq2 + GSEA Hallmark')
    # TCGA
    gr = res_t.grupo
    ct = conteos_tcga(list(gr[gr.isin(['GL-', 'GH-', 'GH+'])].index))
    for nombre, (a, b) in {'tcga_GHneg_vs_GLneg': ('GH-', 'GL-'), 'tcga_GHneg_vs_GHpos': ('GH-', 'GH+')}.items():
        sel = gr[gr.isin([a, b])].index
        r = deseq(ct.loc[sel], gr, b, nombre)
        nes, fdr = gsea(r, nombre, ['ERBB2'])
        log(f'    Estrogen Response Early: NES {nes:+.2f}, FDR {fdr:.3g}')
        if nombre == 'tcga_GHneg_vs_GLneg':
            criterio['TCGA'] = (nes, fdr)
            nes2, fdr2 = gsea(r, nombre + '_sin_amplicon', AMPLICON)
            log(f'    sin el amplicón: Estrogen Response Early NES {nes2:+.2f}, FDR {fdr2:.3g}')
    # SCAN-B
    gs = res_s.grupo
    sel = gs[gs.isin(['GL-', 'GH-'])].index
    cs = conteos_scanb(list(sel))
    r = deseq(cs, gs, 'GL-', 'scanb_GHneg_vs_GLneg')
    nes, fdr = gsea(r, 'scanb_GHneg_vs_GLneg', ['ERBB2'])
    log(f'    Estrogen Response Early: NES {nes:+.2f}, FDR {fdr:.3g}')
    criterio['SCAN-B'] = (nes, fdr)
    ok = all(n > 0 and f < 0.05 for n, f in criterio.values())
    log(f'  CRITERIO C1 («programa estrogénico replicado»): {"SE CUMPLE" if ok else "NO se cumple"}')
    (R / 'resultados' / 'RESUMEN_C1.md').write_text('# C1: salida de analisis_deseq_gsea.py\n\n```\n' + '\n'.join(lineas) + '\n```\n')
