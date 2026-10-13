"""
17q12 amplicon co-amplification profile by group (G1-G4) — direct DNA-level
evidence that G2's elevated ERBB2 mRNA is transcriptional, not amplicon-driven.
Uses the full gene-level GISTIC matrix (pan-can TCGA).
"""
import warnings; warnings.filterwarnings('ignore')
import sys; sys.path.insert(0,'tcga_pipeline')
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, fisher_exact
from common import load_data
import nature_style as NS; NS.apply()
FIG='her2_lnbi_paper/figures/'
CNA='brca_tcga_pan_can_atlas_2018/brca_tcga_pan_can_atlas_2018/data_cna.txt'

ds = load_data()['ds']
AMPLICON = ['STARD3','TCAP','PNMT','PGAP3','ERBB2','MIEN1','GRB7','CDK12']  # 17q12 core
CORE = ['ERBB2','GRB7','STARD3','MIEN1','PGAP3']  # canonical co-amplified unit

# load only amplicon rows
use = pd.read_csv(CNA, sep='\t', usecols=lambda c: True, nrows=0)
cna = pd.read_csv(CNA, sep='\t')
cna = cna[cna['Hugo_Symbol'].isin(AMPLICON)].set_index('Hugo_Symbol').drop(columns=['Entrez_Gene_Id'])
cna.columns = [c[:12] for c in cna.columns]
cna = cna.T  # samples x genes
cna = cna.groupby(level=0).first()
cna.index.name='pid'
d = ds[['pid','group','her2_class','ERBB2_log2']].drop_duplicates('pid').merge(
    cna.reset_index(), on='pid', how='inner')
print(f'merged n={len(d)}')

print('\n=== % amplified (GISTIC>=1) per amplicon gene by group ===')
rows=[]
for g in ['G1','G2','G3','G4']:
    sub=d[d.group==g]; r={'group':g,'n':len(sub)}
    for gene in CORE:
        r[gene]=100*(sub[gene]>=1).mean()
    rows.append(r)
prof=pd.DataFrame(rows).set_index('group')
print(prof.round(1).to_string())

# whole-amplicon co-amplification (all CORE genes gained)
d['amplicon_coamp'] = (d[CORE]>=1).all(axis=1)
d['erbb2_amp'] = d['ERBB2']>=1
print('\n=== whole 17q12 amplicon co-amplified (all 5 core genes GISTIC>=1) ===')
for g in ['G1','G2','G3','G4']:
    sub=d[d.group==g]
    print(f'  {g}: co-amplified {100*sub.amplicon_coamp.mean():.1f}%  | ERBB2 gained {100*sub.erbb2_amp.mean():.1f}% (n={len(sub)})')

# within G2: is mRNA driven by amplicon CNA? (should be weak)
g2=d[d.group=='G2']
rho,p=spearmanr(g2['ERBB2'], g2['ERBB2_log2'])
print(f'\nG2: ERBB2 CNA vs mRNA Spearman rho={rho:.2f}, p={p:.3f} (n={len(g2)})')
print(f'G2 with NEUTRAL/LOSS ERBB2 CN (GISTIC<=0): {100*(g2.ERBB2<=0).mean():.0f}% still mRNA-high')

# ---- figure: (a) ERBB2 CN category by group  (b) 17q12 high-amplification by gene ----
fig = plt.figure(figsize=NS.figsize_double(58))
gs = fig.add_gridspec(1,2,wspace=0.34, width_ratios=[1,1.25])
groups=['G1','G2','G4']; gx=np.arange(len(groups))

# (a) stacked ERBB2 CN category: neutral/loss, low-gain(=1), high-amp(=2)
ax=fig.add_subplot(gs[0,0]); NS.add_panel_label(ax,'a',x=-0.2)
cats=[('Neutral / loss', lambda s:(s<=0), '#0072B2'),
      ('Low-level gain', lambda s:(s==1), '#E69F00'),
      ('High-level amplification', lambda s:(s==2), '#D55E00')]
bottom=np.zeros(len(groups))
for lab,fn,col in cats:
    vals=[100*fn(d[d.group==g]['ERBB2']).mean() for g in groups]
    ax.bar(gx, vals, bottom=bottom, color=col, edgecolor='white', lw=0.4, label=lab, width=0.62)
    for i,v in enumerate(vals):
        if v>=5: ax.text(i, bottom[i]+v/2, f'{v:.0f}', ha='center', va='center', fontsize=5.5,
                         color='white', fontweight='bold')
    bottom+=np.array(vals)
ax.set_xticks(gx); ax.set_xticklabels(groups); ax.set_ylim(0,100)
ax.set_ylabel('ERBB2 copy-number status (%)')
ax.legend(fontsize=5.2, loc='lower center', bbox_to_anchor=(0.5,1.01), ncol=1, handlelength=0.9)
ax.set_xlabel('Group')

# (b) per-gene HIGH-level amplification (GISTIC==2) across the 17q12 amplicon
ax=fig.add_subplot(gs[0,1]); NS.add_panel_label(ax,'b',x=-0.16)
genes=CORE; bx=np.arange(len(genes)); w=0.26
gcol={'G1':NS.PALETTE['G1'],'G2':NS.PALETTE['G2'],'G4':NS.PALETTE['G4']}
for i,g in enumerate(groups):
    vals=[100*(d[d.group==g][gene]==2).mean() for gene in genes]
    ax.bar(bx+(i-1)*w, vals, w, color=gcol[g], label=g, edgecolor='white', lw=0.3)
ax.set_xticks(bx); ax.set_xticklabels(genes, fontstyle='italic', rotation=30, ha='right')
ax.set_ylabel('High-level amplification (%)'); ax.set_ylim(0,100)
ax.legend(fontsize=6, title='Group', loc='upper right')
ax.set_xlabel('17q12 amplicon co-amplifies as a unit in G4, not G2')
NS.save_figure(fig,'fig_cna_amplicon',figures_dir=FIG,formats=('pdf','png')); plt.close(fig)
print('\nsaved fig_cna_amplicon.pdf/png')
