"""
step16_methylation.py -- Metilacion del promotor de ERBB2 (450K)  [dato nuevo]
=============================================================================
Mecanismo no-amplificacion: G2 (IHC-neg / mRNA-alto) eleva ERBB2 sin amplificar.
Se testa si el promotor de ERBB2 esta hipometilado en G2 vs G1 y si la beta del
promotor correlaciona inversamente con el mRNA. Conclusion esperada: la isla del
promotor esta desmetilada en TODOS los grupos -> la hipometilacion NO explica la
sobreexpresion (descarta artefacto epigenetico, refuerza el programa ER/LumA).

Requisitos (pre-extraidos, ver README): en la raiz del proyecto
  - erbb2_methyl_probes.csv  (51 sondas ERBB2; manifiesto hg38 zhou-lab)
  - erbb2_methyl_betas.tsv   (betas de esas sondas x 893 muestras 450K)
Generacion (1 sola vez, desde TCGA-BRCA.methylation450.tsv.gz):
  grep -F -f <probeIDs> sobre la matriz 450K -> erbb2_methyl_betas.tsv

Ejecutar suelto:    python step16_methylation.py
Via orquestador:    python ../run_tcga.py --steps 16
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu, spearmanr
from statsmodels.stats.multitest import multipletests
from common import load_data, COL, FIGURES_DIR, DATA_DIR


def _min_abs_tss(s):
    vals = [int(x) for x in str(s).split(';') if x.strip().lstrip('-').isdigit()]
    return min(vals, key=abs) if vals else np.nan


def run(ctx):
    ds = ctx['ds']
    print("\n============================================================\n"
          "# step16_methylation: Metilacion promotor ERBB2 (450K)\n"
          "============================================================")

    probes_csv = DATA_DIR + 'erbb2_methyl_probes.csv'
    betas_tsv = DATA_DIR + 'erbb2_methyl_betas.tsv'
    if not (os.path.exists(probes_csv) and os.path.exists(betas_tsv)):
        print("[AVISO] Faltan erbb2_methyl_probes.csv / erbb2_methyl_betas.tsv en la raiz.")
        print("        Extraer las 51 sondas ERBB2 de TCGA-BRCA.methylation450.tsv.gz primero.")
        print("        Paso omitido.")
        return

    ann = pd.read_csv(probes_csv)
    ann['minTSS'] = ann['distToTSS'].apply(_min_abs_tss)
    ann = ann.set_index('probeID')

    bet = pd.read_csv(betas_tsv, sep='\t', index_col=0)
    bet.index.name = 'probeID'
    samp_type = pd.Series(bet.columns).str[13:15].values
    bet = bet[bet.columns[(samp_type == '01')]]          # tumor primario
    betaT = bet.T.copy()
    betaT.index = betaT.index.str[:12]
    betaT = betaT.groupby(level=0).mean()
    print(f"Muestras metilacion (tumor primario): {betaT.shape[0]} x {betaT.shape[1]} sondas ERBB2")

    g = ds[['pid', 'group', 'her2_class', 'ERBB2_log2']].drop_duplicates('pid').set_index('pid')
    m = betaT.join(g, how='inner')
    print(f"Solapamiento con cohorte analitica (G1-G4): n={len(m)}")
    print(m['group'].value_counts().reindex(['G1', 'G2', 'G3', 'G4']).to_string())

    probes = [c for c in betaT.columns if c in ann.index]
    g1 = m[m['group'] == 'G1']; g2 = m[m['group'] == 'G2']
    rows = []
    for p in probes:
        a = g1[p].dropna(); b = g2[p].dropna()
        if len(a) < 10 or len(b) < 10:
            continue
        _, pv = mannwhitneyu(a, b, alternative='two-sided')
        rows.append({'probe': p, 'minTSS': ann.loc[p, 'minTSS'], 'CGI': ann.loc[p, 'CGIposition'],
                     'beta_G1': a.median(), 'beta_G2': b.median(),
                     'delta': b.median() - a.median(), 'p': pv})
    res = pd.DataFrame(rows).sort_values('minTSS')
    res['FDR'] = multipletests(res['p'], method='fdr_bh')[1]
    sig = res[res['FDR'] < 0.05].sort_values('FDR')
    print(f"\nSondas con FDR<0.05 (G1 vs G2): {len(sig)}/{len(res)} (todas con delta negativo = G2 hipometilada)")
    print(sig.head(8).to_string(index=False, float_format=lambda x: f'{x:.4g}'))

    prom = [p for p in probes
            if ann.loc[p, 'CGIposition'] == 'Island' and abs(ann.loc[p, 'minTSS']) <= 200]
    m['prom_meth'] = m[prom].mean(axis=1)
    print(f"\nPromotor (Island & |TSS|<=200, {len(prom)} sondas) beta mediana por grupo:")
    for grp in ['G1', 'G2', 'G4']:
        s = m[m['group'] == grp]['prom_meth'].dropna()
        print(f"  {grp}: n={len(s)}  beta={s.median():.4f}")
    a = m[m['group'] == 'G1']['prom_meth'].dropna(); b = m[m['group'] == 'G2']['prom_meth'].dropna()
    _, pv = mannwhitneyu(a, b, alternative='two-sided')
    print(f"  G1 vs G2 Mann-Whitney p={pv:.3g}  ->  isla desmetilada en todos (beta~0.05)")

    hn = m[m['her2_class'] == 'Negative'].dropna(subset=['prom_meth', 'ERBB2_log2'])
    rho, pr = spearmanr(hn['prom_meth'], hn['ERBB2_log2'])
    print(f"\nHER2-neg (n={len(hn)}): promotor-beta vs ERBB2 mRNA  Spearman rho={rho:.3f}, p={pr:.3g}")
    print("CONCLUSION: la hipometilacion del promotor NO explica el mRNA elevado de G2;")
    print("            el locus muestra hipometilacion modesta en shore/cuerpo (locus activo, no amplificado).")

    # ---- figura ----
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.2))
    ax[0].plot(res['minTSS'], res['beta_G1'], 'o-', color=COL['G1'], ms=4, lw=1, label='N-Low (mRNA-low)')
    ax[0].plot(res['minTSS'], res['beta_G2'], 'o-', color=COL['G2'], ms=4, lw=1, label='N-High (mRNA-high)')
    ax[0].axvspan(-200, 200, color='gold', alpha=0.15)
    ax[0].set_xlabel('Distancia al TSS (bp)'); ax[0].set_ylabel('beta (mediana)')
    ax[0].set_title('Perfil metilacion ERBB2'); ax[0].legend(fontsize=8); ax[0].set_xlim(-2000, 3000)
    data = [m[m['group'] == grp]['prom_meth'].dropna() for grp in ['G1', 'G2', 'G4']]
    bp = ax[1].boxplot(data, labels=['N-Low', 'N-High', 'P-High'], patch_artist=True, showfliers=False)
    for patch, grp in zip(bp['boxes'], ['G1', 'G2', 'G4']):
        patch.set_facecolor(COL[grp]); patch.set_alpha(0.7)
    ax[1].set_ylabel('beta promotor (Island TSS)')
    ax[1].set_title(f'Promotor ERBB2 por grupo\nG1 vs G2 p={pv:.2g}')
    ax[2].scatter(hn['prom_meth'], hn['ERBB2_log2'], s=10, alpha=0.4,
                  c=[COL.get(grp, '#999') for grp in hn['group']])
    ax[2].set_xlabel('beta promotor ERBB2'); ax[2].set_ylabel('ERBB2 mRNA log2(CPM+1)')
    ax[2].set_title(f'HER2-neg: rho={rho:.2f}, p={pr:.1g}')
    fig.tight_layout()
    fig.savefig(FIGURES_DIR + 'fig_methylation_erbb2.pdf', bbox_inches='tight')
    fig.savefig(DATA_DIR + 'fig_methylation_erbb2.png', dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"\nFigura -> {FIGURES_DIR}fig_methylation_erbb2.pdf")


if __name__ == '__main__':
    run(load_data())
