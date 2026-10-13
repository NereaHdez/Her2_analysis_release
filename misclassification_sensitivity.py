"""
Sensitivity of the within-IHC protein difference to IHC scoring error (TCGA).

Cohort: HER2-negative tumours with ERBB2 mRNA and RPPA HER2 (n = 383).
In each of 2,000 iterations: draw a bootstrap sample of patients, reassign a
fixed fraction (0%, 20%, 30% or 40%) of the IHC 0 and 1+ cases to the other
category (0 <-> 1+), recompute the mRNA median split within each IHC score, and
compute the rank-biserial correlation of RPPA HER2 between mRNA-high and
mRNA-low tumours pooled over IHC 1+ and 2+/ISH-. The 0% row is the plain
bootstrap of the same statistic. Seed 42.

Run from the repository root:  python misclassification_sensitivity.py
"""
import warnings; warnings.filterwarnings('ignore')
import sys; sys.path.insert(0, 'tcga_pipeline')
import numpy as np
from scipy.stats import mannwhitneyu
from common import load_data

N_ITER = 2000
RATES = [0.0, 0.20, 0.30, 0.40]
SEED = 42

ctx = load_data()
ds = ctx['ds']

# HER2-negative only, so IHC 2+ here is 2+/ISH-
mc = ds[(ds.her2_class == 'Negative') & ds['HER2'].notna() & ds['ERBB2_log2'].notna()]
ihc0 = mc['her2_ihc_score'].astype(str).str.strip().to_numpy()
mrna0 = mc['ERBB2_log2'].to_numpy()
prot0 = mc['HER2'].to_numpy()
print(f'HER2-negative with mRNA and RPPA: n={len(mc)} '
      f'(IHC 0 {np.sum(ihc0 == "0")}, 1+ {np.sum(ihc0 == "1+")}, 2+/ISH- {np.sum(ihc0 == "2+")})')


def rank_biserial(hi, lo):
    U, _ = mannwhitneyu(hi, lo, alternative='two-sided')
    return 2 * U / (len(hi) * len(lo)) - 1


def pooled_effect(ihc, mrna, prot):
    """Within-score median split, then rank-biserial pooled over IHC 1+ and 2+."""
    hi_flag = np.zeros(len(ihc), dtype=bool)
    for s in ['0', '1+', '2+']:
        m = ihc == s
        if m.sum() < 4:
            continue
        hi_flag[m] = mrna[m] >= np.median(mrna[m])
    keep = np.isin(ihc, ['1+', '2+'])
    return rank_biserial(prot[keep & hi_flag], prot[keep & ~hi_flag])


print(f'Observed (no resampling, no reclassification): '
      f'rank-biserial = {pooled_effect(ihc0, mrna0, prot0):.3f}')

swap = {'0': '1+', '1+': '0'}
for rate in RATES:
    rng = np.random.default_rng(SEED)
    vals = []
    for _ in range(N_ITER):
        idx = rng.integers(0, len(ihc0), len(ihc0))
        ihc, mrna, prot = ihc0[idx].copy(), mrna0[idx], prot0[idx]
        boundary = np.flatnonzero(np.isin(ihc, ['0', '1+']))
        k = int(round(rate * len(boundary)))
        if k:
            sw = rng.choice(boundary, k, replace=False)
            ihc[sw] = [swap[x] for x in ihc[sw]]
        vals.append(pooled_effect(ihc, mrna, prot))
    vals = np.array(vals)
    lo, hi = np.percentile(vals, [2.5, 97.5])
    print(f'{int(rate * 100):>3d}% reclassified: mean rank-biserial = {vals.mean():.3f} '
          f'(95% interval {lo:.3f}-{hi:.3f}); P(r > 0) = {(vals > 0).mean():.3f}')
