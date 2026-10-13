"""
step19_protein_regressor.py — Predict HER2 protein from transcriptome + clinics
================================================================================
Train a Ridge regressor on TCGA-RPPA to predict HER2 protein (log2-ratio)
from ERBB2 mRNA and a small set of interpretable clinical/transcriptomic features.

Rationale: if IHC and FISH miss the G2 compartment, can we estimate protein
from accessible RNA-seq + clinical data?

Models:
  M0  ERBB2 mRNA only (baseline)
  M1  ERBB2 + ESR1 + FOXA1 + GATA3 + MKI67 + PAM50_LumA + ER_status + IHC_score
  M2  Top features selected via LASSO-path

Validation:
  - Internal: 10-fold CV on TCGA (Spearman rho, R2, MAE)
  - External: train-all-TCGA → predict CPTAC-BRCA (n=119)
  - Application: predict protein in full HER2-negative TCGA, show G2 > G1

Output: figure + text results
"""

import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, mannwhitneyu
from sklearn.linear_model import Ridge, LassoCV
from sklearn.model_selection import KFold, cross_val_predict
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import r2_score, mean_absolute_error
from sklearn.pipeline import Pipeline

# ── Load shared context ───────────────────────────────────────────────────
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_data, ROOT, DATA_DIR, FIGURES_DIR, COL

ctx = load_data()
df, ds, rppa_d = ctx['df'], ctx['ds'], ctx['rppa_d']
MEDIAN = ctx['MEDIAN_ERBB2']

# ── Helper: load additional gene expression from parquet ─────────────────
PARQUET = DATA_DIR + 'TCGA_BRCA_star_counts_matrix.parquet'
EXTRA_GENES = {
    'ENSG00000091831': 'ESR1_log2',
    'ENSG00000089250': 'FOXA1_log2',
    'ENSG00000107485': 'GATA3_log2',
    'ENSG00000148773': 'MKI67_log2',
    'ENSG00000171862': 'PTEN_log2',
    'ENSG00000141736': 'ERBB2_log2_check',  # sanity check
}

print("[step19] Loading extra genes from counts matrix...")
counts = pd.read_parquet(PARQUET)
lib = counts.sum(axis=0)

gene_dfs = {}
for ens, name in EXTRA_GENES.items():
    if ens in counts.index:
        log2cpm = np.log2(counts.loc[ens] / lib * 1e6 + 1).reset_index()
        log2cpm.columns = ['pid', name]
        gene_dfs[name] = log2cpm
        print(f"  {name}: loaded (n={len(log2cpm)})")
    else:
        print(f"  WARNING: {ens} ({name}) not in counts matrix")

# Merge extra genes into ds
for name, gdf in gene_dfs.items():
    if name == 'ERBB2_log2_check':
        continue  # skip sanity check column
    ds = ds.merge(gdf, on='pid', how='left')

print(f"[step19] ds has {len(ds)} rows, {ds.columns.tolist()[-6:]}")

# ── Build feature matrix ──────────────────────────────────────────────────
# Target: HER2 protein (RPPA)
# Features: ERBB2 mRNA + clinical + transcriptomic

# Clinical features
ds['ER_pos'] = (ds['er_ihc_status'] == 'Positive').astype(int)
ds['IHC_score_num'] = ds['her2_ihc_score_num'].fillna(1)
ds['PAM50_LumA'] = (ds['Subtype'] == 'BRCA_LumA').astype(int)
ds['PAM50_Basal'] = (ds['Subtype'] == 'BRCA_Basal').astype(int)
ds['is_ILC'] = (ds['histologic_type'] == 'Infiltrating Lobular Carcinoma').astype(int)

FEATURES_M1 = ['ERBB2_log2', 'ESR1_log2', 'FOXA1_log2', 'GATA3_log2',
               'MKI67_log2', 'ER_pos', 'PAM50_LumA', 'IHC_score_num']

FEATURES_M0 = ['ERBB2_log2']  # baseline: mRNA alone

TARGET = 'HER2'

# ── Analytic subset: patients with all features + RPPA HER2 ──────────────
cols_needed = FEATURES_M1 + [TARGET, 'pid', 'group', 'her2_class']
analytic = ds[cols_needed].dropna().copy()
print(f"\n[step19] Analytic subset for regression: n={len(analytic)}")
print(f"  Groups: {analytic['group'].value_counts().to_dict()}")

X_m1 = analytic[FEATURES_M1].values
X_m0 = analytic[FEATURES_M0].values
y = analytic[TARGET].values

# ══════════════════════════════════════════════════════════════════════════
# MODEL TRAINING AND CV
# ══════════════════════════════════════════════════════════════════════════

def cv_evaluate(X, y, model_name, n_splits=10, alpha=1.0):
    """10-fold CV with Ridge, return predictions + metrics."""
    pipe = Pipeline([
        ('scaler', StandardScaler()),
        ('ridge', Ridge(alpha=alpha))
    ])
    kf = KFold(n_splits=n_splits, shuffle=True, random_state=42)
    y_pred = cross_val_predict(pipe, X, y, cv=kf)

    rho, p_rho = spearmanr(y, y_pred)
    r2 = r2_score(y, y_pred)
    mae = mean_absolute_error(y, y_pred)

    print(f"\n{'='*60}")
    print(f"  {model_name}: {n_splits}-fold CV")
    print(f"  Spearman rho = {rho:.3f} (p={p_rho:.2e})")
    print(f"  R²           = {r2:.3f}")
    print(f"  MAE          = {mae:.3f}")
    print(f"{'='*60}")

    return y_pred, {'rho': rho, 'p': p_rho, 'r2': r2, 'mae': mae}


# M0: ERBB2 mRNA only
y_pred_m0, metrics_m0 = cv_evaluate(X_m0, y, "M0: ERBB2 mRNA only")

# M1: full feature set
y_pred_m1, metrics_m1 = cv_evaluate(X_m1, y, "M1: ERBB2 + clinical/transcriptomic")

# ── Feature importance from full-data Ridge ──────────────────────────────
pipe_full = Pipeline([
    ('scaler', StandardScaler()),
    ('ridge', Ridge(alpha=1.0))
])
pipe_full.fit(X_m1, y)
coefs = pipe_full.named_steps['ridge'].coef_
feat_imp = pd.DataFrame({
    'feature': FEATURES_M1,
    'coef_standardised': coefs
}).sort_values('coef_standardised', key=abs, ascending=False)
print("\nFeature importances (standardised Ridge coefficients):")
print(feat_imp.to_string(index=False))

# ══════════════════════════════════════════════════════════════════════════
# CPTAC EXTERNAL VALIDATION
# ══════════════════════════════════════════════════════════════════════════
print("\n[step19] Loading CPTAC for external validation...")
cptac_path = DATA_DIR + 'Supplementary_Data_1_CPTAC.csv'
if os.path.exists(cptac_path):
    cptac = pd.read_csv(cptac_path)
    print(f"  CPTAC loaded: {len(cptac)} samples, columns: {list(cptac.columns[:10])}")

    # Identify ERBB2 mRNA and protein columns
    erbb2_mrna_col = None
    erbb2_prot_col = None
    for c in cptac.columns:
        cl = c.lower()
        if 'erbb2' in cl and 'mrna' in cl:
            erbb2_mrna_col = c
        elif 'erbb2' in cl and ('prot' in cl or 'ms' in cl):
            erbb2_prot_col = c
        elif c == 'ERBB2_mRNA':
            erbb2_mrna_col = c
        elif c == 'ERBB2_protein':
            erbb2_prot_col = c

    if erbb2_mrna_col and erbb2_prot_col:
        cptac_valid = cptac[[erbb2_mrna_col, erbb2_prot_col]].dropna()
        cptac_valid.columns = ['erbb2_mrna', 'erbb2_prot']
        rho_cptac, p_cptac = spearmanr(cptac_valid['erbb2_mrna'],
                                        cptac_valid['erbb2_prot'])
        print(f"  CPTAC mRNA-protein correlation: rho={rho_cptac:.3f}, p={p_cptac:.4f}")
    else:
        print(f"  Could not identify mRNA/protein columns. Available: {list(cptac.columns)}")
        cptac_valid = None
else:
    print("  CPTAC file not found, skipping external validation")
    cptac_valid = None

# ══════════════════════════════════════════════════════════════════════════
# APPLICATION: PREDICT PROTEIN IN HER2-NEGATIVE TUMOURS
# ══════════════════════════════════════════════════════════════════════════

# Train final model on ALL analytic patients with RPPA
pipe_final = Pipeline([
    ('scaler', StandardScaler()),
    ('ridge', Ridge(alpha=1.0))
])
pipe_final.fit(X_m1, y)

# Predict for all HER2-negative patients (including those WITHOUT RPPA)
her2neg = ds[ds['her2_class'] == 'Negative'].copy()
her2neg_complete = her2neg[FEATURES_M1].dropna()
if len(her2neg_complete) > 0:
    her2neg.loc[her2neg_complete.index, 'HER2_predicted'] = \
        pipe_final.predict(her2neg_complete.values)
    
    # Compare G1 vs G2 on predicted protein
    g1_pred = her2neg.loc[(her2neg['group'] == 'G1') &
                          her2neg['HER2_predicted'].notna(), 'HER2_predicted']
    g2_pred = her2neg.loc[(her2neg['group'] == 'G2') &
                          her2neg['HER2_predicted'].notna(), 'HER2_predicted']
    
    if len(g1_pred) > 0 and len(g2_pred) > 0:
        u_pred, p_pred = mannwhitneyu(g2_pred, g1_pred, alternative='greater')
        print(f"\n[step19] Predicted HER2 protein in HER2-negative:")
        print(f"  G1: median={g1_pred.median():.3f} (n={len(g1_pred)})")
        print(f"  G2: median={g2_pred.median():.3f} (n={len(g2_pred)})")
        print(f"  G2 > G1: U={u_pred:.0f}, p={p_pred:.2e}")

# Also: among those WITH measured RPPA, how does predicted vs measured compare?
her2neg_rppa = her2neg[her2neg['HER2'].notna() & her2neg['HER2_predicted'].notna()]
if len(her2neg_rppa) > 0:
    rho_val, p_val = spearmanr(her2neg_rppa['HER2'], her2neg_rppa['HER2_predicted'])
    print(f"\n  Predicted vs measured RPPA in HER2-neg (n={len(her2neg_rppa)}):")
    print(f"  Spearman rho={rho_val:.3f}, p={p_val:.2e}")

# ══════════════════════════════════════════════════════════════════════════
# FIGURE: 3-panel
# ══════════════════════════════════════════════════════════════════════════
fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))
fig.subplots_adjust(wspace=0.38)

# ── Panel A: CV predicted vs measured (M1), coloured by group ────────────
for g, color in [('G1', COL['G1']), ('G2', COL['G2']),
                 ('G3', COL['G3']), ('G4', COL['G4'])]:
    mask = analytic['group'].values == g
    axes[0].scatter(y[mask], y_pred_m1[mask], c=color, alpha=0.5, s=18,
                    label=f'{g} (n={mask.sum()})', edgecolors='none')

# diagonal
lim = [min(y.min(), y_pred_m1.min()) - 0.1,
       max(y.max(), y_pred_m1.max()) + 0.1]
axes[0].plot(lim, lim, 'k--', lw=1, alpha=0.4)
axes[0].set_xlabel('Measured HER2 protein (RPPA)')
axes[0].set_ylabel('Predicted HER2 protein (10-fold CV)')
axes[0].set_title(f'A. Model M1: 10-fold CV\n'
                  f'ρ={metrics_m1["rho"]:.3f}  R²={metrics_m1["r2"]:.3f}  '
                  f'MAE={metrics_m1["mae"]:.3f}', fontsize=10)
axes[0].legend(fontsize=8, markerscale=1.5)

# ── Panel B: Feature importances (horizontal bar) ────────────────────────
feat_sorted = feat_imp.sort_values('coef_standardised')
colors_bar = ['#D6604D' if c > 0 else '#4393C3'
              for c in feat_sorted['coef_standardised']]
axes[1].barh(feat_sorted['feature'], feat_sorted['coef_standardised'],
             color=colors_bar, edgecolor='white', height=0.6)
axes[1].axvline(0, color='black', lw=0.8)
axes[1].set_xlabel('Standardised Ridge coefficient')
axes[1].set_title('B. Feature importances\n(positive → more HER2 protein)', fontsize=10)

# ── Panel C: Predicted protein G1 vs G2 (violin) ────────────────────────
if len(g1_pred) > 0 and len(g2_pred) > 0:
    parts = axes[2].violinplot([g1_pred.values, g2_pred.values],
                                positions=[0, 1], showmedians=True, widths=0.65)
    for i, (pc, color) in enumerate(zip(parts['bodies'], [COL['G1'], COL['G2']])):
        pc.set_facecolor(color)
        pc.set_alpha(0.8)
    parts['cmedians'].set_color('black')
    parts['cmedians'].set_linewidth(2)
    for comp in ['cbars', 'cmins', 'cmaxes']:
        parts[comp].set_color('#555')

    axes[2].set_xticks([0, 1])
    axes[2].set_xticklabels([f'G1\n(n={len(g1_pred)})', f'G2\n(n={len(g2_pred)})'])
    axes[2].set_ylabel('Predicted HER2 protein')
    
    sig = '***' if p_pred < 0.001 else ('**' if p_pred < 0.01 else
          ('*' if p_pred < 0.05 else 'NS'))
    axes[2].set_title(f'C. Predicted HER2 protein: G1 vs G2\n'
                      f'(HER2-negative, all patients)\n'
                      f'p={p_pred:.2e} {sig}', fontsize=10)
    
    # Bracket
    y_top = max(g1_pred.max(), g2_pred.max()) + 0.05
    axes[2].plot([0, 0, 1, 1], [y_top, y_top+0.03, y_top+0.03, y_top], 'k-', lw=1)
    axes[2].text(0.5, y_top+0.04, sig, ha='center', fontsize=11, fontweight='bold')

plt.suptitle('HER2 Protein Prediction from Transcriptome + Clinical Features',
             fontsize=12, y=1.02, fontweight='bold')
plt.tight_layout()
fig_path = FIGURES_DIR + 'fig_protein_regressor.png'
plt.savefig(fig_path, bbox_inches='tight', dpi=300)
plt.close()
print(f"\n[step19] Figure saved: {fig_path}")

# ══════════════════════════════════════════════════════════════════════════
# COMPARISON: M0 vs M1
# ══════════════════════════════════════════════════════════════════════════
print("\n" + "="*60)
print("  MODEL COMPARISON")
print("="*60)
print(f"  M0 (ERBB2 only):  rho={metrics_m0['rho']:.3f}  R²={metrics_m0['r2']:.3f}  MAE={metrics_m0['mae']:.3f}")
print(f"  M1 (full model):  rho={metrics_m1['rho']:.3f}  R²={metrics_m1['r2']:.3f}  MAE={metrics_m1['mae']:.3f}")
delta_r2 = metrics_m1['r2'] - metrics_m0['r2']
print(f"  ΔR² = {delta_r2:+.3f}")
if delta_r2 > 0.02:
    print(f"  → Multi-feature model improves meaningfully over mRNA alone")
else:
    print(f"  → Marginal improvement; ERBB2 mRNA dominates the prediction")

# ── WITHIN HER2-NEGATIVE ONLY ────────────────────────────────────────────
print("\n--- Within HER2-negative only ---")
neg_mask = analytic['her2_class'] == 'Negative'
if neg_mask.sum() > 30:
    X_neg_m0 = analytic.loc[neg_mask, FEATURES_M0].values
    X_neg_m1 = analytic.loc[neg_mask, FEATURES_M1].values
    y_neg = analytic.loc[neg_mask, TARGET].values

    _, metrics_neg_m0 = cv_evaluate(X_neg_m0, y_neg,
                                     "M0-neg: ERBB2 only (HER2-neg)", n_splits=5)
    _, metrics_neg_m1 = cv_evaluate(X_neg_m1, y_neg,
                                     "M1-neg: full model (HER2-neg)", n_splits=5)
    delta_neg = metrics_neg_m1['r2'] - metrics_neg_m0['r2']
    print(f"\n  ΔR² within HER2-neg = {delta_neg:+.3f}")

print("\n[step19] Done.")
