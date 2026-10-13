"""
Generate publication-quality figures (Figure 1 and Supplementary Figure S1).
Style: Nature Portfolio guidelines.

Usage:
    cd <repository root>
    python generate_npj_figures.py

Output:
    her2_lnbi_paper/figures/fig1_distribution.pdf
    her2_lnbi_paper/figures/fig_sensitivity_threshold.pdf
    (additional figures as needed)
"""

import warnings
warnings.filterwarnings('ignore')

import os
import sys
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from scipy.stats import (kruskal, mannwhitneyu, chi2_contingency,
                          spearmanr, fisher_exact)
from itertools import combinations

# ─── Import Nature style ──────────────────────────────────────────────────────
import nature_style
nature_style.apply()
NS = nature_style  # shorthand

# ─── Configuration ────────────────────────────────────────────────────────────
DATA_DIR  = './'
FIG_DIR   = os.path.join('her2_lnbi_paper', 'figures', '')
os.makedirs(FIG_DIR, exist_ok=True)

EXPORT_FORMATS = ('pdf',)  # Add 'tiff' or 'png' if needed for submission


# =============================================================================
#  DATA LOADING (replicates notebook logic)
# =============================================================================
def load_data():
    """Load and prepare the analytic dataset."""
    print('Loading data...')

    # Clinical + pancan
    clin   = pd.read_csv(DATA_DIR + 'clinical_master.csv', low_memory=False)
    pancan = pd.read_csv(DATA_DIR + 'brca_tcga_pan_can_atlas_2018_clinical_data (2).tsv',
                         sep='\t', low_memory=False)

    # ERBB2 and CDH1 from raw counts -> log2(CPM+1)
    PARQUET = DATA_DIR + 'TCGA_BRCA_star_counts_matrix.parquet'
    GENE_IDS = {
        'ENSG00000141736': 'ERBB2_log2',
        'ENSG00000039068': 'CDH1_log2',
    }
    counts    = pd.read_parquet(PARQUET)
    lib_sizes = counts.sum(axis=0)

    expr_dfs = {}
    for gene_id, col_name in GENE_IDS.items():
        cpm     = counts.loc[gene_id] / lib_sizes * 1_000_000
        log2cpm = np.log2(cpm + 1)
        tmp = log2cpm.reset_index()
        tmp.columns = ['pid', col_name]
        expr_dfs[col_name] = tmp

    erbb2_d = expr_dfs['ERBB2_log2']
    cdh1_d  = expr_dfs['CDH1_log2']

    # Merge
    clin['pid']   = clin['patient_id'].str[:12]
    pancan['pid'] = pancan['Patient ID'].str[:12]

    df = (clin
          .merge(erbb2_d, on='pid', how='inner')
          .merge(cdh1_d,  on='pid', how='inner')
          .merge(pancan[['pid', 'Subtype',
                         'Disease Free (Months)', 'Disease Free Status',
                         'Fraction Genome Altered']], on='pid', how='left'))

    # IHC score numeric
    score_map = {'0': 0, '1+': 1, '2+': 2, '3+': 3}
    df['her2_ihc_score_num'] = df['her2_ihc_score'].map(score_map)

    # Survival
    df['os_years']   = pd.to_numeric(df['os_days'],  errors='coerce') / 365.25
    df['os_event']   = pd.to_numeric(df['os_event'], errors='coerce')
    df['dfs_months'] = pd.to_numeric(df['Disease Free (Months)'], errors='coerce')
    df['dfs_event']  = df['Disease Free Status'].apply(
        lambda x: 1 if '1:' in str(x) else (0 if '0:' in str(x) else np.nan))

    # Classify HER2
    def classify_her2_ihc(row):
        score = str(row.get('her2_ihc_score', '')).strip()
        fish  = str(row.get('her2_fish_status', '')).strip()
        if score in ['0', '1+']:
            return 'Negative'
        elif score == '2+':
            if fish == 'Positive': return 'Positive'
            elif fish == 'Negative': return 'Negative'
            else: return None
        elif score == '3+':
            return 'Positive'
        return None

    df['her2_class'] = df.apply(classify_her2_ihc, axis=1)
    ds = df[df['her2_class'].notna()].copy()

    # G1-G4 groups
    MEDIAN_ERBB2 = ds['ERBB2_log2'].median()
    ds['group'] = np.where(
        (ds['her2_class'] == 'Negative') & (ds['ERBB2_log2'] <  MEDIAN_ERBB2), 'G1',
        np.where((ds['her2_class'] == 'Negative') & (ds['ERBB2_log2'] >= MEDIAN_ERBB2), 'G2',
        np.where((ds['her2_class'] == 'Positive') & (ds['ERBB2_log2'] <  MEDIAN_ERBB2), 'G3', 'G4')))

    # RPPA
    rppa_raw = pd.read_csv(DATA_DIR + 'RPPA_expression_matrix (1).csv', index_col=0)
    rppa = rppa_raw.T.copy()
    rppa.index.name = 'barcode'
    rppa.reset_index(inplace=True)
    rppa['pid'] = rppa['barcode'].str[:12]
    PROT_COLS = ['HER2', 'HER2_pY1248', 'HER3', 'HER3_pY1289',
                 'ECADHERIN', 'NCADHERIN', 'HEREGULIN']
    for c in PROT_COLS:
        rppa[c] = pd.to_numeric(rppa[c], errors='coerce')
    rppa_d = rppa.sort_values('barcode').groupby('pid').first().reset_index()
    ds = ds.merge(rppa_d[['pid'] + PROT_COLS], on='pid', how='left')

    print(f'  Analytic cohort: {len(ds)} patients')
    print(f'  ERBB2 median: {MEDIAN_ERBB2:.3f} log2(CPM+1)')
    for g in ['G1', 'G2', 'G3', 'G4']:
        print(f'    {g}: N={len(ds[ds["group"]==g])}')

    return df, ds, MEDIAN_ERBB2


# =============================================================================
#  FIGURE 1 — ERBB2 mRNA distribution
# =============================================================================
def generate_fig1(df, ds, MEDIAN_ERBB2):
    """
    Fig. 1: ERBB2 mRNA is a continuum across and within IHC categories.
    Panel a: Violin plots by IHC score
    Panel b: Violin plots by G1-G4 groups
    """
    print('\nGenerating Fig. 1...')

    fig, axes = plt.subplots(1, 2, figsize=NS.figsize_double(80))
    fig.subplots_adjust(wspace=0.35)

    # ── Panel a: ERBB2 by IHC score ──────────────────────────────────────────
    ax = axes[0]
    NS.add_panel_label(ax, 'a')

    ihc_order  = ['0', '1+', '2+/ISH\u2212', '2+/ISH+', '3+']

    def ihc_score_detailed(row):
        s = str(row.get('her2_ihc_score', '')).strip()
        f = str(row.get('her2_fish_status', '')).strip()
        if s == '2+':
            return '2+/ISH+' if f == 'Positive' else ('2+/ISH\u2212' if f == 'Negative' else None)
        return s if s in ['0', '1+', '3+'] else None

    df_plot = df.copy()
    df_plot['ihc_detailed'] = df_plot.apply(ihc_score_detailed, axis=1)
    df_ihc = df_plot[df_plot['ihc_detailed'].isin(ihc_order)].dropna(subset=['ERBB2_log2', 'ihc_detailed'])

    ihc_groups = {s: df_ihc[df_ihc['ihc_detailed'] == s]['ERBB2_log2'].values for s in ihc_order}
    kw_stat, kw_p = kruskal(*[v for v in ihc_groups.values() if len(v) > 5])

    # Violin plot
    parts = ax.violinplot(
        [ihc_groups[s] for s in ihc_order],
        positions=range(len(ihc_order)),
        showmedians=True, showextrema=False
    )
    for pc, col in zip(parts['bodies'], NS.IHC_COLORS):
        pc.set_facecolor(col)
        pc.set_alpha(0.7)
        pc.set_edgecolor('none')
    parts['cmedians'].set_color('black')
    parts['cmedians'].set_linewidth(1.2)

    # Sample sizes
    for i, s in enumerate(ihc_order):
        n = len(ihc_groups[s])
        ax.text(i, ax.get_ylim()[0] if ax.get_ylim()[0] < 0 else -0.5,
                f'n={n}', ha='center', fontsize=5.5, color=NS.PALETTE['annotation'])

    ax.set_xticks(range(len(ihc_order)))
    ax.set_xticklabels(ihc_order)
    ax.set_xlabel('IHC HER2 score')
    ax.set_ylabel('ERBB2 mRNA [log$_2$(CPM+1)]')
    # Kruskal-Wallis annotation
    ax.text(0.98, 0.98, f'Kruskal\u2013Wallis\n{NS.format_pvalue(kw_p)}',
            transform=ax.transAxes, ha='right', va='top', fontsize=5.5,
            color=NS.PALETTE['annotation'])

    # ── Panel b: G1-G4 groups ────────────────────────────────────────────────
    ax = axes[1]
    NS.add_panel_label(ax, 'b')

    g4_order = ['G1', 'G2', 'G3', 'G4']
    df_g4 = ds[ds['group'].isin(g4_order)].dropna(subset=['ERBB2_log2'])

    parts = ax.violinplot(
        [df_g4[df_g4['group'] == g]['ERBB2_log2'].values for g in g4_order],
        positions=range(len(g4_order)),
        showmedians=True, showextrema=False
    )
    for pc, col in zip(parts['bodies'], NS.GROUP_COLORS):
        pc.set_facecolor(col)
        pc.set_alpha(0.7)
        pc.set_edgecolor('none')
    parts['cmedians'].set_color('black')
    parts['cmedians'].set_linewidth(1.2)

    # Strip plot overlay
    np.random.seed(42)
    for i, g in enumerate(g4_order):
        vals = df_g4[df_g4['group'] == g]['ERBB2_log2'].values
        jitter = np.random.uniform(-0.15, 0.15, len(vals))
        ax.scatter(i + jitter, vals, s=2, alpha=0.25,
                   color=NS.PALETTE[g], zorder=3, rasterized=True)

    # Median line
    ax.axhline(MEDIAN_ERBB2, color=NS.PALETTE['median_line'], lw=0.8,
               ls='--', alpha=0.5, zorder=1)
    ax.text(len(g4_order) - 0.5, MEDIAN_ERBB2 + 0.15,
            f'Median = {MEDIAN_ERBB2:.2f}',
            fontsize=5.5, color=NS.PALETTE['annotation'], ha='right')

    # Sample sizes
    for i, g in enumerate(g4_order):
        n = len(ds[ds['group'] == g])
        ax.text(i, ax.get_ylim()[0] if ax.get_ylim()[0] < 0 else -0.5,
                f'n={n}', ha='center', fontsize=5.5, color=NS.PALETTE['annotation'])

    ax.set_xticks(range(len(g4_order)))
    ax.set_xticklabels(g4_order)
    ax.set_xlabel('Group')
    ax.set_ylabel('ERBB2 mRNA [log$_2$(CPM+1)]')

    NS.save_figure(fig, 'fig1_distribution', formats=EXPORT_FORMATS)
    plt.close(fig)
    print('  Fig. 1 done.')


# =============================================================================
#  SUPPLEMENTARY FIGURE 1 — Sensitivity analysis
# =============================================================================
def generate_supp_fig1(ds):
    """
    Supplementary Fig. 1: Threshold sensitivity analysis.
    """
    print('\nGenerating Supp. Fig. 1...')

    her2neg = ds[ds['her2_class'] == 'Negative'].copy().reset_index(drop=True)
    MEDIAN_COHORT = ds['ERBB2_log2'].median()

    thresholds = {
        'Q25': her2neg['ERBB2_log2'].quantile(0.25),
        'Q33': her2neg['ERBB2_log2'].quantile(1/3),
        'Q50*': MEDIAN_COHORT,
        'Q67': her2neg['ERBB2_log2'].quantile(2/3),
        'Q75': her2neg['ERBB2_log2'].quantile(0.75),
    }

    tests = [
        ('ILC',  'histologic_type', 'Infiltrating Lobular Carcinoma'),
        ('ER+',  'er_ihc_status',   'Positive'),
        ('LumA', 'Subtype',         'BRCA_LumA'),
    ]

    rows = []
    for thr_name, thr_val in thresholds.items():
        lo = her2neg[her2neg['ERBB2_log2'] <  thr_val].reset_index(drop=True)
        hi = her2neg[her2neg['ERBB2_log2'] >= thr_val].reset_index(drop=True)
        row = {'Threshold': thr_name, 'Value': round(thr_val, 3),
               'N_low': len(lo), 'N_high': len(hi)}
        for label, col, cat in tests:
            if col not in her2neg.columns:
                row[f'{label}_low%']  = np.nan
                row[f'{label}_high%'] = np.nan
                row[f'{label}_p']     = np.nan
                continue
            p_lo = lo[col].eq(cat).mean() * 100
            p_hi = hi[col].eq(cat).mean() * 100
            ct = pd.crosstab(
                np.concatenate([lo[col].eq(cat).values, hi[col].eq(cat).values]),
                np.array(['low'] * len(lo) + ['high'] * len(hi)))
            try:
                _, p, _, _ = chi2_contingency(ct)
            except Exception:
                p = np.nan
            row[f'{label}_low%']  = round(p_lo, 1)
            row[f'{label}_high%'] = round(p_hi, 1)
            row[f'{label}_p']     = p
        rows.append(row)

    sens = pd.DataFrame(rows)

    fig, axes = plt.subplots(1, 3, figsize=NS.figsize_double(65))
    fig.subplots_adjust(wspace=0.35)

    x = np.arange(len(sens))
    w = 0.32
    panel_labels = ['a', 'b', 'c']
    titles = ['ILC prevalence', 'ER+ prevalence', 'PAM50 Luminal A']
    var_names = ['ILC', 'ER+', 'LumA']

    for idx, (ax, var, title) in enumerate(zip(axes, var_names, titles)):
        NS.add_panel_label(ax, panel_labels[idx])

        lo_v = sens[f'{var}_low%'].values.astype(float)
        hi_v = sens[f'{var}_high%'].values.astype(float)
        p_v  = sens[f'{var}_p'].values.astype(float)

        ax.bar(x - w/2, lo_v, w, color=NS.PALETTE['mRNA_low'],
               label='mRNA-low', edgecolor='white', lw=0.3, zorder=3)
        ax.bar(x + w/2, hi_v, w, color=NS.PALETTE['mRNA_high'],
               label='mRNA-high', edgecolor='white', lw=0.3, zorder=3)

        # Significance stars
        for i, (pl, ph, p) in enumerate(zip(lo_v, hi_v, p_v)):
            sym = '***' if p < 0.001 else ('**' if p < 0.01 else ('*' if p < 0.05 else 'ns'))
            color = '#222' if sym != 'ns' else '#aaa'
            ax.text(i, max(pl, ph) + 1.2, sym, ha='center', fontsize=7,
                    color=color, fontweight='bold')

        # Highlight current threshold
        act = [i for i, k in enumerate(thresholds.keys()) if '*' in k]
        if act:
            ax.axvspan(act[0] - 0.5, act[0] + 0.5, color='#fff8dc',
                       alpha=0.6, zorder=0)

        ax.set_xticks(x)
        ax.set_xticklabels(list(thresholds.keys()), fontsize=6)
        ax.set_ylabel(f'{title} (%)')
        ax.set_ylim(0, max(hi_v.max(), lo_v.max()) * 1.35)
        ax.legend(fontsize=5.5, loc='upper left')
        NS.clean_axes(ax)

    NS.save_figure(fig, 'fig_sensitivity_threshold', formats=EXPORT_FORMATS)
    plt.close(fig)
    print('  Supp. Fig. 1 done.')


# =============================================================================
#  MAIN
# =============================================================================
if __name__ == '__main__':
    print('=' * 60)
    print('  npj Breast Cancer — Figure Generation')
    print('  Style: Nature Portfolio')
    print('=' * 60)

    df, ds, MEDIAN_ERBB2 = load_data()

    # Generate figures
    generate_fig1(df, ds, MEDIAN_ERBB2)
    generate_supp_fig1(ds)

    print('\n' + '=' * 60)
    print('  All figures generated successfully.')
    print(f'  Output: {os.path.abspath(FIG_DIR)}')
    print('=' * 60)
