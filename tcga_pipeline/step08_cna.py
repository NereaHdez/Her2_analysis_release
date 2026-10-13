"""
step08_cna.py -- Analisis CNA ERBB2 (GISTIC2)
Extraido de her2_study_clean_v5.ipynb (celda(s) 40).

Ejecutar suelto:    python step08_cna.py
Via orquestador:    python ../run_tcga.py --steps 08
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


def run(ctx):
    df = ctx['df']; ds = ctx['ds']; rppa_d = ctx['rppa_d']
    MEDIAN_ERBB2 = ctx['MEDIAN_ERBB2']; PROT_COLS = ctx['PROT_COLS']; pct = ctx['pct']
    print("\n============================================================\n# step08_cna: Analisis CNA ERBB2 (GISTIC2)\n============================================================")
    # ----- celda 40 del notebook -----
    # =============================================================================
    # M4 — Análisis CNA ERBB2 (GISTIC2 thresholded)
    # Subsana: sección 3.3 de main.tex referencia Fig_CNA_distribution pero
    # el código y la figura no existían en el notebook.
    #
    # Salida: her2_lnbi_paper/figures/Fig_CNA_distribution.pdf/.png
    # Estadísticos requeridos en main.tex:
    #   - Fisher exact  gain+amp  G1 vs G2   (texto: p<0.05)
    #   - Mann-Whitney  mRNA diploides G1 vs G2  (texto: p<0.001)
    #   - LumA/ER+ enrichment preserved in diploid-only subgroup
    # =============================================================================
    import os, warnings

    warnings.filterwarnings('ignore')

    # ── 1. Cargar GISTIC2 thresholded ────────────────────────────────────────
    CNA_CANDIDATES = [
        DATA_DIR + 'data_cna.txt',
        DATA_DIR + 'brca_tcga_pan_can_atlas_2018/data_cna.txt',
        DATA_DIR + 'brca_tcga/data_cna.txt',
        DATA_DIR + 'TCGA_BRCA_GISTIC2_thresholded.txt',
        DATA_DIR + 'TCGA_BRCA_GISTIC2_thresholded.csv',
    ]

    cna_erbb2 = None   # Series pid -> GISTIC2 call (-2/-1/0/+1/+2)
    USE_PROXY = False

    for p in CNA_CANDIDATES:
        if not os.path.exists(p):
            continue
        print(f"CNA file: {p}")
        sep = ',' if p.endswith('.csv') else '\t'
        cna_raw = pd.read_csv(p, sep=sep, index_col=0, low_memory=False)
        if 'Entrez_Gene_Id' in cna_raw.columns:
            cna_raw = cna_raw.drop(columns=['Entrez_Gene_Id'])
        row_idx = [i for i in cna_raw.index if str(i).upper().startswith('ERBB2')]
        if not row_idx:
            print("  ERBB2 row not found, skipping")
            continue
        row = cna_raw.loc[row_idx[0]]
        row.index = row.index.str[:12]
        row = row[~row.index.duplicated(keep='first')]
        cna_erbb2 = pd.to_numeric(row, errors='coerce').dropna().astype(int)
        print(f"  ERBB2 CNA: {len(cna_erbb2)} patients")
        print(f"  Distribution: {dict(cna_erbb2.value_counts().sort_index())}")
        break

    if cna_erbb2 is None:
        print("AVISO: No GISTIC2 file found. Paths tried:")
        for p in CNA_CANDIDATES:
            print(f"  {p}")
        print("")
        print("Using FGA (Fraction Genome Altered) as proxy.")
        print("For final submission: download data_cna.txt from")
        print("https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018")
        USE_PROXY = True

    # ── 2. Merge con ds ───────────────────────────────────────────────────────
    ds_cna = ds.copy()
    FGA_COL = 'Fraction Genome Altered'

    if not USE_PROXY:
        ds_cna['erbb2_cna'] = ds_cna['pid'].map(cna_erbb2)
    else:
        if FGA_COL in ds_cna.columns:
            q75 = ds_cna[FGA_COL].quantile(0.75)
            q10 = ds_cna[FGA_COL].quantile(0.10)
            cna_proxy = np.where(
                ds_cna[FGA_COL].isna(), np.nan,
                np.where(ds_cna[FGA_COL] > q75,  1,
                np.where(ds_cna[FGA_COL] < q10, -1, 0)))
            ds_cna['erbb2_cna'] = pd.to_numeric(cna_proxy, errors='coerce')
        else:
            raise RuntimeError("Cannot run M4: no GISTIC2 file and no FGA column available.")

    n_cna = ds_cna['erbb2_cna'].notna().sum()
    print(f"\nPatients with CNA call: {n_cna}/{len(ds_cna)}")
    print(f"CNA distribution:\n{ds_cna['erbb2_cna'].value_counts().sort_index().to_string()}")

    CNA_LABELS = {-2: 'Deep del', -1: 'Shallow del', 0: 'Diploid', 1: 'Gain', 2: 'Amplification'}
    CNA_COLORS = {-2: '#2166AC', -1: '#92C5DE', 0: '#F7F7F7', 1: '#F4A582', 2: '#D6604D'}

    # ── 3. Estadísticos ──────────────────────────────────────────────────────
    print("\n=== Estadísticos CNA (main.tex §3.3) ===")
    for ga, gb in [('G1', 'G2'), ('G2', 'G4'), ('G1', 'G4')]:
        sub_a = ds_cna[ds_cna['group'] == ga]['erbb2_cna'].dropna()
        sub_b = ds_cna[ds_cna['group'] == gb]['erbb2_cna'].dropna()
        if len(sub_a) == 0 or len(sub_b) == 0:
            continue
        a_hi = (sub_a >= 1).sum(); a_lo = (sub_a < 1).sum()
        b_hi = (sub_b >= 1).sum(); b_lo = (sub_b < 1).sum()
        _, p_f = fisher_exact([[a_hi, a_lo], [b_hi, b_lo]])
        sig_f = '***' if p_f < 0.001 else ('**' if p_f < 0.01 else ('*' if p_f < 0.05 else 'ns'))
        print(f"\n{ga} vs {gb}:")
        print(f"  Gain+Amp:  {ga}={a_hi/len(sub_a)*100:.1f}%  {gb}={b_hi/len(sub_b)*100:.1f}%  "
              f"Fisher p={p_f:.4f} {sig_f}")
        dip_a = ds_cna[(ds_cna['group'] == ga) & (ds_cna['erbb2_cna'] == 0)]['ERBB2_log2'].dropna()
        dip_b = ds_cna[(ds_cna['group'] == gb) & (ds_cna['erbb2_cna'] == 0)]['ERBB2_log2'].dropna()
        if len(dip_a) > 3 and len(dip_b) > 3:
            _, p_mw = mannwhitneyu(dip_a, dip_b, alternative='two-sided')
            sig_m = '***' if p_mw < 0.001 else ('**' if p_mw < 0.01 else ('*' if p_mw < 0.05 else 'ns'))
            print(f"  Diploid mRNA: {ga} med={dip_a.median():.3f} (n={len(dip_a)})  "
                  f"{gb} med={dip_b.median():.3f} (n={len(dip_b)})  MWU p={p_mw:.4e} {sig_m}")

    dip_g2 = ds_cna[(ds_cna['group'] == 'G2') & (ds_cna['erbb2_cna'] == 0)]
    dip_g1 = ds_cna[(ds_cna['group'] == 'G1') & (ds_cna['erbb2_cna'] == 0)]
    print(f"\nDiploid G2 (n={len(dip_g2)}): "
          f"ER+={dip_g2['er_ihc_status'].eq('Positive').mean()*100:.1f}%  "
          f"ILC={dip_g2['histologic_type'].eq('Infiltrating Lobular Carcinoma').mean()*100:.1f}%  "
          f"LumA={dip_g2['Subtype'].eq('BRCA_LumA').mean()*100:.1f}%")
    print(f"Diploid G1 (n={len(dip_g1)}): "
          f"ER+={dip_g1['er_ihc_status'].eq('Positive').mean()*100:.1f}%  "
          f"ILC={dip_g1['histologic_type'].eq('Infiltrating Lobular Carcinoma').mean()*100:.1f}%  "
          f"LumA={dip_g1['Subtype'].eq('BRCA_LumA').mean()*100:.1f}%")
    if 'HER2' in ds_cna.columns:
        rp1 = ds_cna[(ds_cna['group'] == 'G1') & (ds_cna['erbb2_cna'] == 0)]['HER2'].dropna()
        rp2 = ds_cna[(ds_cna['group'] == 'G2') & (ds_cna['erbb2_cna'] == 0)]['HER2'].dropna()
        if len(rp1) > 2 and len(rp2) > 2:
            _, p_rp = mannwhitneyu(rp1, rp2, alternative='two-sided')
            sig_rp = '***' if p_rp < 0.001 else ('**' if p_rp < 0.01 else ('*' if p_rp < 0.05 else 'ns'))
            print(f"Diploid RPPA HER2: G1={rp1.median():.3f}  G2={rp2.median():.3f}  "
                  f"p={p_rp:.4e} {sig_rp}")

    # ── 4. Figura ─────────────────────────────────────────────────────────────
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))

    ax = axes[0]
    groups_order = ['G1', 'G2', 'G3', 'G4']
    cna_cats = [-2, -1, 0, 1, 2]
    bar_data = {}
    for g in groups_order:
        sub = ds_cna[ds_cna['group'] == g]['erbb2_cna'].dropna()
        total = len(sub)
        bar_data[g] = {c: (sub == c).sum() / total * 100 if total > 0 else 0
                       for c in cna_cats}

    bottoms = np.zeros(len(groups_order))
    for cat in cna_cats:
        vals = np.array([bar_data[g][cat] for g in groups_order])
        ax.bar(groups_order, vals, bottom=bottoms,
               color=CNA_COLORS[cat], edgecolor='white', linewidth=0.5,
               label=CNA_LABELS[cat])
        if cat == 0:
            for xi, (g, v, b) in enumerate(zip(groups_order, vals, bottoms)):
                if v > 8:
                    ax.text(xi, b + v / 2, f'{v:.0f}%',
                            ha='center', va='center',
                            fontsize=9, fontweight='bold', color='#333333')
        bottoms += vals

    ax.set_ylim(0, 108)
    ax.set_ylabel('Proportion (%)', fontsize=11)
    ax.set_title('A   ERBB2 GISTIC2 copy-number state',
                 fontsize=12, fontweight='bold', loc='left')
    handles = [mpatches.Patch(color=CNA_COLORS[c], label=CNA_LABELS[c])
               for c in cna_cats]
    ax.legend(handles=handles, fontsize=8, frameon=False, loc='upper right')
    for xi, g in enumerate(groups_order):
        n = int(ds_cna[ds_cna['group'] == g]['erbb2_cna'].notna().sum())
        ax.text(xi, -8, f'n={n}', ha='center', fontsize=8, color='#555555')
    if USE_PROXY:
        ax.text(0.02, 0.99, '* FGA proxy — replace with per-gene GISTIC2 before submission',
                transform=ax.transAxes, fontsize=7, color='#CC0000', va='top', style='italic')

    ax2 = axes[1]
    groups_b = ['G1', 'G2', 'G4']
    colors_b = [COL['G1'], COL['G2'], COL['G4']]
    dip = {g: ds_cna[(ds_cna['group'] == g) & (ds_cna['erbb2_cna'] == 0)]['ERBB2_log2'].dropna().values
           for g in groups_b}

    positions = [1, 2, 3]
    parts = ax2.violinplot([dip[g] for g in groups_b], positions=positions,
                           showmedians=True, showextrema=False)
    for pc, col in zip(parts['bodies'], colors_b):
        pc.set_facecolor(col)
        pc.set_alpha(0.70)
    parts['cmedians'].set_color('black')
    parts['cmedians'].set_linewidth(1.5)

    np.random.seed(42)
    for pos, g, col in zip(positions, groups_b, colors_b):
        jitter = np.random.uniform(-0.13, 0.13, len(dip[g]))
        ax2.scatter(pos + jitter, dip[g], alpha=0.22, s=7, color=col, zorder=3)

    if len(dip['G1']) > 2 and len(dip['G2']) > 2:
        _, p_mw = mannwhitneyu(dip['G1'], dip['G2'], alternative='two-sided')
        sig_str = 'p<0.001' if p_mw < 0.001 else (f'p={p_mw:.3f}' if p_mw < 0.05 else 'ns')
        all_vals = np.concatenate([dip[g] for g in groups_b if len(dip[g]) > 0])
        ymax = np.percentile(all_vals, 99) + 0.4
        ax2.annotate('', xy=(2, ymax), xytext=(1, ymax),
                     arrowprops=dict(arrowstyle='-', color='black', lw=1.0))
        ax2.text(1.5, ymax + 0.1, sig_str, ha='center', fontsize=9)

    labels_b = [f'{g}\ndiploid\n(n={len(dip[g])})' for g in groups_b]
    ax2.set_xticks(positions)
    ax2.set_xticklabels(labels_b, fontsize=9)
    ax2.set_ylabel('ERBB2 mRNA  [log2(FPKM-UQ+1)]', fontsize=11)
    ax2.set_title('B   ERBB2 mRNA in diploid tumours only',
                  fontsize=12, fontweight='bold', loc='left')

    plt.tight_layout()
    for ext in ('pdf', 'png'):
        fp = os.path.join(FIGURES_DIR, f'Fig_CNA_distribution.{ext}')
        fig.savefig(fp, dpi=300, bbox_inches='tight')
        print(f"Saved: {fp}")
    plt.show()
    print("\n-> Copiar p-values exactos de arriba a main.tex §3.3.")



if __name__ == '__main__':
    run(load_data())
