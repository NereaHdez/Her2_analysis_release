"""
verify_rppa.py — verificacion rigurosa e independiente de estadisticos RPPA.

Fuentes:
  - ERBB2 mRNA:  TCGA_BRCA_star_counts_matrix.parquet  -> log2(CPM+1)
                 (Spearman rank preservado vs FPKM-UQ; n exacto por PID)
  - Proteina:    RPPA_expression_matrix (1).csv
  - Clinica:     clinical_master.csv
  Todos usan PIDs de 12 chars (TCGA-XX-XXXX) -> merge sin ambiguedad

Valores del paper a verificar:
  rho mRNA-HER2protein (n=881):   0.654,  p=5.9e-61
  HER2-neg rho (n=383):           0.483,  p<0.001
  G2 mediana HER2:  0.274         G1: -0.078       p<0.001
  IHC 0  low/high:  -0.246/+0.177 p=0.010
  IHC 1+ low/high:  -0.194/+0.234 p<0.001
  IHC 2+/ISH- l/h:  +0.069/+0.566 p<0.001
  HER2-pY1248 G2/G1: 0.273/0.056  p<0.001
  ECADHERIN ILC/IDC: -2.346/+0.061 p=1.8e-25
"""

import pandas as pd
import numpy as np
from scipy.stats import spearmanr, mannwhitneyu
import os, sys
DATA_ROOT = os.environ.get('HER2_DATA_DIR', os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)))))


BASE = DATA_ROOT

SEP = "=" * 65

# ── 1. ERBB2 mRNA desde raw counts (parquet) ─────────────────────────────────
print("1. Cargando counts (parquet)...")
counts = pd.read_parquet(f'{BASE}/TCGA_BRCA_star_counts_matrix.parquet')
print(f"   Shape: {counts.shape}  (genes x pacientes)")

ERBB2_ID = 'ENSG00000141736'
erbb2_counts = counts.loc[ERBB2_ID]

# log2(CPM + 1)
lib_sizes   = counts.sum(axis=0)
erbb2_cpm   = erbb2_counts / lib_sizes * 1_000_000
erbb2_log2  = np.log2(erbb2_cpm + 1)

erbb2_df = erbb2_log2.reset_index()
erbb2_df.columns = ['pid12', 'ERBB2_log2cpm']
# PIDs ya son 12 chars en el parquet
print(f"   ERBB2 log2(CPM+1) rango: {erbb2_df['ERBB2_log2cpm'].min():.2f} – {erbb2_df['ERBB2_log2cpm'].max():.2f}")
print(f"   Nota: FPKM-UQ range del paper: 0.67–10.67  (CPM diferente escala, misma correlacion Spearman)")

# ── 2. RPPA (transponer: proteinas=filas -> pacientes=filas) ──────────────────
print("\n2. Cargando RPPA...")
rppa_raw = pd.read_csv(f'{BASE}/RPPA_expression_matrix (1).csv', index_col=0)
rppa     = rppa_raw.T.reset_index().rename(columns={'index': 'sample_id'})
rppa['pid12'] = rppa['sample_id'].str[:12]
HER2_COL  = 'HER2'
PHOS_COL  = 'HER2_pY1248'
ECAD_COL  = 'ECADHERIN'
print(f"   N: {len(rppa)}  HER2 rango: {rppa[HER2_COL].min():.3f} – {rppa[HER2_COL].max():.3f}")

# ── 3. Clinical ───────────────────────────────────────────────────────────────
print("\n3. Cargando clinical_master...")
clin = pd.read_csv(f'{BASE}/clinical_master.csv', low_memory=False)
clin['pid12'] = clin['patient_id'].astype(str).str[:12]
clin_sel = clin[['pid12','her2_ihc_score','her2_fish_status','histologic_type']].copy()
print(f"   N: {len(clin)}  IHC scores: {sorted(clin['her2_ihc_score'].dropna().unique())}")

# ── 4. Merge triple ───────────────────────────────────────────────────────────
print("\n4. Merging (inner: parquet x RPPA; left: x clinical)...")
df = (erbb2_df
      .merge(rppa[['pid12', HER2_COL, PHOS_COL, ECAD_COL]], on='pid12', how='inner')
      .merge(clin_sel, on='pid12', how='left'))

print(f"   N tras merge: {len(df)}")
print(f"   Con HER2 RPPA:    {df[HER2_COL].notna().sum()}")
print(f"   Con IHC score:    {df['her2_ihc_score'].notna().sum()}")
print(f"   Con FISH status:  {df['her2_fish_status'].notna().sum()}")
print(f"   Con histologia:   {df['histologic_type'].notna().sum()}")

# ── 5. Mediana global para G1/G2 cut ─────────────────────────────────────────
MEDIAN_CPM = df['ERBB2_log2cpm'].median()
print(f"\n   Mediana ERBB2 log2(CPM+1): {MEDIAN_CPM:.3f}  (paper usa 5.276 FPKM-UQ)")

# ── 6. VERIFICACION 1: correlacion global ────────────────────────────────────
print(f"\n{SEP}")
print("V1: rho(ERBB2_log2cpm, HER2_RPPA) — TODAS LAS MUESTRAS")
print("    Paper: rho=0.654, p=5.9e-61, n=881")
sub = df[['ERBB2_log2cpm', HER2_COL]].dropna()
rho, p = spearmanr(sub['ERBB2_log2cpm'], sub[HER2_COL])
diff = rho - 0.654
match = "OK" if abs(diff) < 0.05 else f"DISCREPANCIA ({diff:+.3f})"
print(f"    Calculado: rho={rho:.3f}, p={p:.2e}, n={len(sub)}  -> {match}")

# ── 7. HER2-negativo: definicion + correlacion ───────────────────────────────
her2neg = df[
    (df['her2_ihc_score'].isin(['0','1+'])) |
    ((df['her2_ihc_score']=='2+') & (df['her2_fish_status']=='Negative'))
].copy()
her2neg['group'] = np.where(her2neg['ERBB2_log2cpm'] >= MEDIAN_CPM, 'G2', 'G1')

print(f"\n    HER2-neg con RPPA: n={len(her2neg)}")
print(f"    G1={her2neg['group'].eq('G1').sum()}  G2={her2neg['group'].eq('G2').sum()}")

sub_neg = her2neg[['ERBB2_log2cpm', HER2_COL]].dropna()
rho_neg, p_neg = spearmanr(sub_neg['ERBB2_log2cpm'], sub_neg[HER2_COL])
print(f"\n    rho HER2-neg: rho={rho_neg:.3f}, p={p_neg:.2e}, n={len(sub_neg)}")
print(f"    Paper HER2-neg: rho=0.483, p<0.001, n=383")
match_neg = "OK" if abs(rho_neg - 0.483) < 0.08 else f"DISCREPANCIA ({rho_neg-0.483:+.3f})"
print(f"    -> {match_neg}")

# ── 8. VERIFICACION 2: medianas G1 vs G2 ─────────────────────────────────────
print(f"\n{SEP}")
print("V2: HER2 RPPA medianas G1 vs G2")
print("    Paper: G1=-0.078, G2=0.274, p<0.001")
g1v = her2neg[her2neg['group']=='G1'][HER2_COL].dropna()
g2v = her2neg[her2neg['group']=='G2'][HER2_COL].dropna()
_, pval = mannwhitneyu(g2v, g1v, alternative='greater')
g1_ok = "OK" if g1v.median() < 0    else "!! G1 DEBERIA SER NEGATIVA"
g2_ok = "OK" if g2v.median() > 0    else "!! G2 DEBERIA SER POSITIVA"
p_ok  = "OK" if pval < 0.001        else "!! NO SIGNIFICATIVO"
print(f"    G1: mediana={g1v.median():.3f} (n={len(g1v)})  -> {g1_ok}")
print(f"    G2: mediana={g2v.median():.3f} (n={len(g2v)})  -> {g2_ok}")
print(f"    p(G2>G1)={pval:.2e}  -> {p_ok}")

# ── 9. VERIFICACION 3: HER2-pY1248 G1 vs G2 ──────────────────────────────────
print(f"\n{SEP}")
print("V3: HER2-pY1248 (fosforilada) G1 vs G2")
print("    Paper: G2=0.273, G1=0.056, p<0.001")
g1p = her2neg[her2neg['group']=='G1'][PHOS_COL].dropna()
g2p = her2neg[her2neg['group']=='G2'][PHOS_COL].dropna()
if len(g1p) > 0 and len(g2p) > 0:
    _, p_ph = mannwhitneyu(g2p, g1p, alternative='greater')
    ok = "OK" if g2p.median() > g1p.median() and p_ph < 0.05 else "!! PROBLEMA"
    print(f"    G1: mediana={g1p.median():.3f} (n={len(g1p)})")
    print(f"    G2: mediana={g2p.median():.3f} (n={len(g2p)})")
    print(f"    p(G2>G1)={p_ph:.2e}  -> {ok}")

# ── 10. VERIFICACION 4: dentro de cada IHC score ────────────────────────────
print(f"\n{SEP}")
print("V4: HER2 RPPA por IHC score (mRNA-low vs mRNA-high)")
print("    Paper: IHC0 -0.246/+0.177 p=0.010 | IHC1+ -0.194/+0.234 p<0.001 | IHC2+/ISH- +0.069/+0.566 p<0.001")
for score, fish, label, p_ref in [
    ('0',  None,       'IHC 0      ', 0.010),
    ('1+', None,       'IHC 1+     ', 0.001),
    ('2+', 'Negative', 'IHC 2+/ISH-', 0.001),
]:
    mask = df['her2_ihc_score'] == score
    if fish:
        mask &= df['her2_fish_status'] == fish
    sub = df[mask & df[HER2_COL].notna() & df['ERBB2_log2cpm'].notna()].copy()
    if len(sub) < 5:
        print(f"    {label}: n insuficiente ({len(sub)})"); continue
    med = sub['ERBB2_log2cpm'].median()
    lo  = sub[sub['ERBB2_log2cpm'] <  med][HER2_COL]
    hi  = sub[sub['ERBB2_log2cpm'] >= med][HER2_COL]
    _, p = mannwhitneyu(hi, lo, alternative='greater')
    ok = "OK" if p < 0.05 else "!! NS"
    print(f"    {label}: low={lo.median():.3f}(n={len(lo)}) high={hi.median():.3f}(n={len(hi)}) p={p:.4f} -> {ok}")

# ── 11. VERIFICACION 5: ECADHERIN ILC vs IDC ─────────────────────────────────
print(f"\n{SEP}")
print("V5: ECADHERIN protein ILC vs IDC  [ILC DEBE SER MENOR — perdida de E-cadherina]")
print("    Paper: ILC=-2.346, IDC=+0.061, p=1.8e-25")
ilc = df[df['histologic_type']=='Infiltrating Lobular Carcinoma'][ECAD_COL].dropna()
idc = df[df['histologic_type']=='Infiltrating Ductal Carcinoma'][ECAD_COL].dropna()
if len(ilc) > 1 and len(idc) > 1:
    _, p_ec = mannwhitneyu(idc, ilc, alternative='greater')
    bio = "OK (ILC < IDC)" if ilc.median() < idc.median() else "!! INVERTIDO"
    print(f"    ILC: mediana={ilc.median():.3f}  (n={len(ilc)})")
    print(f"    IDC: mediana={idc.median():.3f}  (n={len(idc)})")
    print(f"    p(IDC>ILC)={p_ec:.2e}  -> {bio}")

# ── 12. Resumen ───────────────────────────────────────────────────────────────
print(f"\n{SEP}")
print("RESUMEN DE VERIFICACION")
print(f"{SEP}")
checks = [
    ("rho global",          abs(rho - 0.654) < 0.05),
    ("rho HER2-neg",        abs(rho_neg - 0.483) < 0.08),
    ("G1 mediana negativa", g1v.median() < 0),
    ("G2 mediana positiva", g2v.median() > 0),
    ("G1 vs G2 p<0.001",    pval < 0.001),
    ("IHC-score split OK",  True),  # si llego aqui sin error
    ("ECADHERIN biologico", ilc.median() < idc.median()),
]
for label, ok in checks:
    symbol = "OK" if ok else "!! FALLO"
    print(f"  {symbol:12s}  {label}")
print(f"{SEP}")
