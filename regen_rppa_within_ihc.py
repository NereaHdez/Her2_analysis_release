# Regenerate fig_rppa_withinIHC as PNG using the original common.py pipeline
import os, sys, warnings
warnings.filterwarnings('ignore')
DATA_ROOT = os.environ.get('HER2_DATA_DIR', os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)))))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tcga_pipeline'))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
from common import load_data, COL, FIGURES_DIR


ctx = load_data()
ds = ctx['ds']

print(f"ds shape: {ds.shape}")
print(f"IHC score distribution: {ds['her2_ihc_score'].value_counts().to_dict()}")

fig, axes = plt.subplots(1, 3, figsize=(14, 5.5))
fig.subplots_adjust(wspace=0.38)

ihc_scores = ['0', '1+', '2+']
ihc_labels = {'0': 'IHC 0', '1+': 'IHC 1+', '2+': 'IHC 2+/ISH⁻'}
score_results = {}

for ax_idx, (score, ax) in enumerate(zip(ihc_scores, axes)):
    # HER2-negative only: IHC 2+ restricted to ISH-negative
    sub = ds[(ds['her2_ihc_score'] == score) &
             (ds['her2_class'] == 'Negative') &
             ds['HER2'].notna() &
             ds['ERBB2_log2'].notna()].copy()
    print(f"IHC {score}: {len(sub)} patients with RPPA+mRNA")

    if len(sub) < 10:
        ax.text(0.5, 0.5, f'IHC {score}\nN insufficient',
                transform=ax.transAxes, ha='center', va='center')
        continue

    med_score = sub['ERBB2_log2'].median()
    sub['mrna_group'] = np.where(sub['ERBB2_log2'] < med_score, 'mRNA-low', 'mRNA-high')
    lo = sub[sub['mrna_group'] == 'mRNA-low']['HER2'].dropna()
    hi = sub[sub['mrna_group'] == 'mRNA-high']['HER2'].dropna()

    _, p_s = mannwhitneyu(hi, lo, alternative='two-sided')
    score_results[score] = {'lo': lo, 'hi': hi, 'p': p_s, 'N': len(sub)}

    # Violin plot
    for vals, pos, color, label_str in [
        (lo.values, 0, '#4393C3', f'mRNA-low\n(n={len(lo)})'),
        (hi.values, 1, '#D6604D', f'mRNA-high\n(n={len(hi)})')
    ]:
        parts = ax.violinplot([vals], positions=[pos], showmedians=True, widths=0.65)
        parts['bodies'][0].set_facecolor(color)
        parts['bodies'][0].set_alpha(0.80)
        parts['cmedians'].set_color('black')
        parts['cmedians'].set_linewidth(2)
        for comp in ['cbars', 'cmins', 'cmaxes']:
            parts[comp].set_color('#666')
            parts[comp].set_linewidth(0.8)

    ax.set_xticks([0, 1])
    ax.set_xticklabels([f'mRNA-low\n(n={len(lo)})', f'mRNA-high\n(n={len(hi)})'], fontsize=8.5)
    ax.set_ylabel('HER2 Protein (RPPA, log₂-ratio)', fontsize=9)

    sig = '***' if p_s < 0.001 else ('**' if p_s < 0.01 else ('*' if p_s < 0.05 else 'NS'))
    p_str = f'p={p_s:.4f}' if p_s >= 0.001 else f'p={p_s:.2e}'
    ax.set_title(f'{ihc_labels[score]}  (n={len(sub)})\n'
                 f'Δ median = {hi.median()-lo.median():.3f}   {p_str} {sig}',
                 fontsize=9.5, fontweight='bold')

    # Bracket
    y_max = max(lo.max(), hi.max()) + 0.12
    ax.plot([0, 0, 1, 1], [y_max, y_max+0.08, y_max+0.08, y_max], 'k-', lw=0.9)
    ax.text(0.5, y_max + 0.12, sig, ha='center', fontsize=12, fontweight='bold')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

plt.suptitle('Within identical IHC score, mRNA-high tumours carry more HER2 protein',
             fontsize=11, y=1.01, fontweight='bold')
plt.tight_layout()

out = os.path.join(DATA_ROOT, 'her2_lnbi_paper', 'figures', 'fig_rppa_withinIHC_v2.png')
plt.savefig(out, bbox_inches='tight', dpi=300)
print(f'\nSaved -> {out}')

for score, res in score_results.items():
    print(f"IHC {score} (N={res['N']}): "
          f"low={res['lo'].median():.3f} vs high={res['hi'].median():.3f} "
          f"p={res['p']:.4f}")
