"""Supplementary triangulation figure: FUSCC source data vs our TCGA analyses.
Run from her2/."""
import pandas as pd, numpy as np
import matplotlib.pyplot as plt
from scipy import stats
import nature_style as ns
ns.apply()
BLUE, ORANGE, GREEN, GREY = ns.PALETTE['G1'], ns.PALETTE['G2'], '#009E73', '#999999'
D = 'Validaciones extra/fuscc_analysis/'

fig, (axA,axB,axC) = plt.subplots(1,3, figsize=(ns.DOUBLE_COL, ns.DOUBLE_COL*0.32))

# (a) DEG log2FC concordance scatter
dp = pd.read_csv(D+'deg_pairs_3d.csv')
rho,_ = stats.spearmanr(dp.fuscc_lfc, dp.tcga_lfc)
sign = np.mean(np.sign(dp.fuscc_lfc)==np.sign(dp.tcga_lfc))*100
axA.scatter(dp.fuscc_lfc, dp.tcga_lfc, s=7, color=BLUE, alpha=0.5, edgecolor='none')
lim=[min(dp.fuscc_lfc.min(),dp.tcga_lfc.min())-0.5, max(dp.fuscc_lfc.max(),dp.tcga_lfc.max())+0.5]
axA.plot(lim,lim,ls='--',color=GREY,lw=0.7); axA.axhline(0,color='k',lw=0.3); axA.axvline(0,color='k',lw=0.3)
axA.set_xlabel('FUSCC log$_2$FC (HER2-low vs HER2-0)')
axA.set_ylabel('TCGA log$_2$FC (G2 vs G1)')
axA.set_title(f'DEG concordance: ρ={rho:.2f}, {sign:.0f}% sign agree (n={len(dp)})', fontsize=7)
ns.add_panel_label(axA,'a')

# (b) Mutation frequencies
mf = pd.read_csv(D+'mut_freqs.csv')
x=np.arange(len(mf)); w=0.38
axB.bar(x-w/2, mf.fuscc_h0, w, color=BLUE, label='HER2-0 (FUSCC)')
axB.bar(x+w/2, mf.fuscc_low, w, color=ORANGE, label='HER2-low (FUSCC)')
# overlay TCGA G1/G2 as markers where available
axB.scatter(x-w/2, mf.tcga_g1, s=14, color='k', marker='_', zorder=3, label='TCGA G1/G2')
axB.scatter(x+w/2, mf.tcga_g2, s=14, color='k', marker='_', zorder=3)
axB.set_xticks(x); axB.set_xticklabels(mf.gene, rotation=45, ha='right')
axB.set_ylabel('Mutated (%)'); axB.legend(fontsize=5.2, loc='upper right')
axB.set_title('Luminal driver-mutation shift', fontsize=7)
ns.add_panel_label(axB,'b')

# (c) Amplicon triangulation in TCGA
groups=['HER2-0','HER2-low']
fuscc_tcga=[16.7,25.6]   # FUSCC's TCGA Amp_17q12 Ga
our_tcga=[20.3,28.8]     # our TCGA GISTIC>=1
x=np.arange(2); w=0.38
axC.bar(x-w/2, fuscc_tcga, w, color=GREEN, label='FUSCC re-analysis')
axC.bar(x+w/2, our_tcga, w, color=ORANGE, label='Our analysis')
axC.set_xticks(x); axC.set_xticklabels(groups)
axC.set_ylabel('17q12 gain/amp in TCGA (%)'); axC.set_ylim(0,35)
axC.legend(fontsize=5.5); axC.set_title('17q12 amplicon: two TCGA analyses converge', fontsize=7)
ns.add_panel_label(axC,'c')

fig.tight_layout(w_pad=1.8)
ns.save_figure(fig,'fig_fuscc_triangulation')
print('saved. DEG rho=%.2f sign=%.0f%% n=%d'%(rho,sign,len(dp)))
