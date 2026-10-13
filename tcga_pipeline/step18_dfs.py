"""
step18_dfs.py -- Supervivencia libre de enfermedad TCGA (DFI) G1 vs G2  [dato nuevo]
===================================================================================
TCGA tiene DFI (PanCancer Atlas) y new-tumor-event nunca usados en el paper
(la supervivencia descansa en la OS de SCAN-B). Comprobacion honesta de potencia:
se espera un null (TCGA infrapotenciado), complementario y NO contradictorio con
SCAN-B (HR OS=0.64 con 282 eventos).

Ejecutar suelto:    python step18_dfs.py
Via orquestador:    python ../run_tcga.py --steps 18
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import chi2_contingency
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test
from common import load_data, COL, FIGURES_DIR, DATA_DIR


def run(ctx):
    ds = ctx['ds']
    print("\n============================================================\n"
          "# step18_dfs: Supervivencia libre de enfermedad TCGA (DFI) G1 vs G2\n"
          "============================================================")

    sub = ds[ds['group'].isin(['G1', 'G2'])].dropna(subset=['dfs_months', 'dfs_event']).copy()
    sub = sub[sub['dfs_months'] >= 0]
    n_ev = int(sub['dfs_event'].sum())
    print(f"n={len(sub)} (G1={sum(sub.group=='G1')}, G2={sum(sub.group=='G2')}); eventos DFI={n_ev}")

    g1, g2 = sub[sub.group == 'G1'], sub[sub.group == 'G2']
    lr = logrank_test(g1['dfs_months'], g2['dfs_months'], g1['dfs_event'], g2['dfs_event'])
    cph = CoxPHFitter()
    cx = sub[['dfs_months', 'dfs_event']].copy(); cx['is_G2'] = (sub.group == 'G2').astype(int)
    cph.fit(cx, 'dfs_months', 'dfs_event')
    hr = np.exp(cph.params_['is_G2']); ci = np.exp(cph.confidence_intervals_.loc['is_G2'].values)
    print(f"Log-rank G1 vs G2: p={lr.p_value:.3g}")
    print(f"Cox univariable HR(G2)={hr:.2f}  95%CI {ci[0]:.2f}-{ci[1]:.2f}  p={cph.summary.loc['is_G2','p']:.3g}")
    print(f"NOTA: solo {n_ev} eventos -> infrapotenciado; la senal de supervivencia se")
    print("      establece en SCAN-B (282 eventos OS, HR=0.64). DFI TCGA es complementario.")

    rec = ds[ds['group'].isin(['G1', 'G2'])].dropna(subset=['new_tumor_event'])
    ct = pd.crosstab(rec['group'], rec['new_tumor_event'])
    if 'YES' in ct.columns and 'NO' in ct.columns:
        p_rec = chi2_contingency(ct[['NO', 'YES']])[1]
        print(f"\nNew-tumor-event: G1={ct.loc['G1','YES']/ct.loc['G1'].sum()*100:.1f}%  "
              f"G2={ct.loc['G2','YES']/ct.loc['G2'].sum()*100:.1f}%  chi2 p={p_rec:.2g} (direccional, ns)")

    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    kmf = KaplanMeierFitter()
    for grp in ['G1', 'G2']:
        s = sub[sub.group == grp]
        kmf.fit(s['dfs_months'], s['dfs_event'], label=f'{grp} (n={len(s)})')
        kmf.plot_survival_function(ax=ax, color=COL[grp], ci_show=True)
    ax.set_xlabel('Meses'); ax.set_ylabel('Libre de enfermedad'); ax.set_ylim(0.5, 1.0)
    ax.set_title(f'TCGA DFI G1 vs G2\nlog-rank p={lr.p_value:.2g} ({n_ev} eventos)')
    fig.tight_layout()
    fig.savefig(FIGURES_DIR + 'fig_tcga_dfs.pdf', bbox_inches='tight')
    fig.savefig(DATA_DIR + 'fig_tcga_dfs.png', dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"\nFigura -> {FIGURES_DIR}fig_tcga_dfs.pdf")


if __name__ == '__main__':
    run(load_data())
