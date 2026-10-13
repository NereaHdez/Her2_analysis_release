"""
step09_mechanism.py -- Mecanismo: correlacion ESR1/FOXA1 -> ERBB2
Extraido de her2_study_clean_v5.ipynb (celda(s) 35).

Ejecutar suelto:    python step09_mechanism.py
Via orquestador:    python ../run_tcga.py --steps 09
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
try:
    import seaborn as sns
except Exception:
    sns = None
from itertools import combinations
from scipy.stats import kruskal, mannwhitneyu, chi2_contingency, spearmanr, fisher_exact
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_curve, auc, roc_auc_score
import statsmodels.api as sm
from common import load_data, COL, FIGURES_DIR, DATA_DIR
import os, sys
DATA_ROOT = os.environ.get('HER2_DATA_DIR', os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')))



def run(ctx):
    df = ctx['df']; ds = ctx['ds']; rppa_d = ctx['rppa_d']
    MEDIAN_ERBB2 = ctx['MEDIAN_ERBB2']; PROT_COLS = ctx['PROT_COLS']; pct = ctx['pct']
    print("\n============================================================\n# step09_mechanism: Mecanismo: correlacion ESR1/FOXA1 -> ERBB2\n============================================================")
    # ----- celda 35 del notebook -----
    # ══════════════════════════════════════════════════════════════════════════════
    # M5: Correlación ESR1 / FOXA1 → ERBB2  (evidencia directa del mecanismo)
    # ══════════════════════════════════════════════════════════════════════════════

    TF_ENSEMBL = {
        'ESR1':  'ENSG00000091831',
        'FOXA1': 'ENSG00000129514',
        'GATA3': 'ENSG00000107485',
        'PGR':   'ENSG00000082175',
    }

    try:
        import pyarrow.parquet as pq
        counts = pq.read_table(
            os.path.join(DATA_ROOT, 'TCGA_BRCA_star_counts_matrix.parquet')
        ).to_pandas()
        print(f"Counts matrix: {counts.shape}")

        tf_expr = {}
        for sym, ens in TF_ENSEMBL.items():
            rows = [r for r in counts.index if ens in str(r)]
            if rows:
                lib_sizes = counts.sum(axis=0)
                cpm = counts.loc[rows[0]] / lib_sizes * 1e6
                tf_expr[f'{sym}_log2'] = np.log2(cpm + 1)
                print(f"  {sym}: OK ({rows[0]})")
            else:
                print(f"  {sym}: NO ENCONTRADO")

        if tf_expr:
            tf_df = pd.DataFrame(tf_expr)
            tf_df.index = counts.columns.str[:15]
            tf_df.index.name = 'pid'
            tf_df = tf_df.reset_index()

            ds_tf      = ds.merge(tf_df, on='pid', how='inner')
            her2neg_tf = ds_tf[ds_tf['her2_class'] == 'Negative']
            g2_tf      = ds_tf[ds_tf['group'] == 'G2']
            print(f"\nN: total={len(ds_tf)}, HER2-neg={len(her2neg_tf)}, G2={len(g2_tf)}")

            print(f"\n{'Gene':8s}  {'N_neg':>5s}  {'rho_neg':>8s}  {'p_neg':>10s}  "
                  f"{'N_G2':>5s}  {'rho_G2':>7s}  {'p_G2':>10s}")
            print("-" * 60)
            for sym in TF_ENSEMBL:
                col = f'{sym}_log2'
                if col not in ds_tf.columns:
                    continue
                sn = her2neg_tf[['ERBB2_log2', col]].dropna()
                rn, pn = spearmanr(sn['ERBB2_log2'], sn[col])
                sg = g2_tf[['ERBB2_log2', col]].dropna()
                rg, pg = spearmanr(sg['ERBB2_log2'], sg[col]) if len(sg) > 5 else (float('nan'), float('nan'))
                print(f"{sym:8s}  {len(sn):>5d}  {rn:>8.3f}  {pn:>10.2e}  "
                      f"{len(sg):>5d}  {rg:>7.3f}  {pg:>10.2e}")
            print("\n→ Sustituir placeholders [ESR1_RHO], [FOXA1_RHO] etc. en main.tex")

    except Exception as e:
        print(f"Error: {e}")



if __name__ == '__main__':
    run(load_data())
