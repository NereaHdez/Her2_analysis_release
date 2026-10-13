"""
Transcriptomic ILC classifier - TCGA train -> METABRIC validate -> SCAN-B impute
=================================================================================
Objetivo: recuperar el enriquecimiento ILC-en-G2 en SCAN-B (que carece de
histologia) mediante una firma transcriptomica lobular.

SALVAGUARDA ANTI-CIRCULARIDAD: el clasificador EXCLUYE ERBB2 y el amplicon HER2
(GRB7/STARD3/MIEN1/PGAP3) y cualquier dependencia de la definicion de G2.
Asi, "ILC-imputado enriquecido en G2" NO es circular: la firma capta el
programa lobular (CDH1, etc.), independiente de ERBB2.

Pipeline:
 1. TCGA (HER2-neg): DE ILC vs IDC -> top genes -> mapear Ensembl->symbol
 2. Panel = genes presentes en TCGA  comun  METABRIC  comun  SCAN-B
 3. Entrenar L2-logistic en TCGA (z-score intra-cohorte)
 4. Validar en METABRIC (AUC, target=Lobular)
 5. Aplicar BLOQUEADO a SCAN-B -> ILC-score -> test G2 vs G1
"""
import gzip, csv
import numpy as np, pandas as pd
from pathlib import Path
import pyarrow.parquet as pq
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, roc_curve
from scipy.stats import mannwhitneyu, chi2_contingency
import matplotlib.pyplot as plt
import os, sys
DATA_ROOT = os.environ.get('HER2_DATA_DIR', os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)))))


INV=Path(DATA_ROOT); MB=INV/'brca_metabric'; SB=INV/'SCAN-B'
out=[]
def log(s=''):
    print(s); out.append(str(s))

EXCLUDE_ENS={'ENSG00000141736','ENSG00000141738','ENSG00000131748',
             'ENSG00000124299','ENSG00000161395'}  # ERBB2 + amplicon

# ============================================================
# 1. TCGA: DE ILC vs IDC (HER2-negativos)
# ============================================================
log('1. TCGA DE ILC vs IDC (HER2-negativos)...')
counts=pq.read_table(INV/'TCGA_BRCA_star_counts_matrix.parquet').to_pandas()
lib=counts.sum(axis=0); cpm=np.log2(counts/lib*1e6+1)   # genes x samples
clin=pd.read_csv(INV/'clinical_master.csv',low_memory=False)
clin['pid12']=clin['patient_id'].astype(str).str[:12]
# HER2-negativo
clin['her2neg']=((clin['her2_ihc_score'].isin(['0','1+'])) |
                 ((clin['her2_ihc_score']=='2+')&(clin['her2_fish_status']=='Negative')))
hist=clin.set_index('pid12')['histologic_type']
neg=clin.set_index('pid12')['her2neg']

cols=cpm.columns.str[:12]
ilc_mask=np.array([ (hist.get(c)=='Infiltrating Lobular Carcinoma') and bool(neg.get(c,False)) for c in cols])
idc_mask=np.array([ (hist.get(c)=='Infiltrating Ductal Carcinoma') and bool(neg.get(c,False)) for c in cols])
log(f'   TCGA HER2-neg: ILC={ilc_mask.sum()}, IDC={idc_mask.sum()}')

X=cpm.values
m1=X[:,ilc_mask].mean(1); m0=X[:,idc_mask].mean(1)
v1=X[:,ilc_mask].var(1,ddof=1); v0=X[:,idc_mask].var(1,ddof=1)
se=np.sqrt(v1/ilc_mask.sum()+v0/idc_mask.sum()); se[se==0]=np.nan
t=(m1-m0)/se
de=pd.DataFrame({'ens':cpm.index,'t':t,'lfc':m1-m0}).dropna()
de=de[~de['ens'].isin(EXCLUDE_ENS)]
# filtrar genes expresados
expr_frac=(X> -2).mean(1)  # no aplica bien a CPM; usar media
de=de[de['ens'].isin(cpm.index[cpm.mean(1)>1])]
top=pd.concat([de.nlargest(120,'t'), de.nsmallest(120,'t')])
log(f'   DE top genes (|t|): {len(top)} (excluidos ERBB2+amplicon)')

# ============================================================
# 2. Mapear Ensembl->symbol
# ============================================================
log('2. Mapeando Ensembl->symbol (mygene)...')
import mygene
mg=mygene.MyGeneInfo()
res=mg.querymany(list(top['ens']),scopes='ensembl.gene',fields='symbol',
                 species='human',verbose=False)
ens2sym={r['query']:r.get('symbol') for r in res if r.get('symbol')}
top['symbol']=top['ens'].map(ens2sym)
top=top.dropna(subset=['symbol']).drop_duplicates('symbol')
log(f'   mapeados a symbol: {len(top)}')

# ============================================================
# 3. Cargar METABRIC y SCAN-B symbols; interseccion
# ============================================================
log('3. Cargando METABRIC + SCAN-B, interseccion de panel...')
# METABRIC mrna
mb=pd.read_csv(MB/'data_mrna_illumina_microarray.txt',sep='\t',low_memory=False)
mb=mb.dropna(subset=['Hugo_Symbol']).drop_duplicates('Hugo_Symbol').set_index('Hugo_Symbol')
mb_samples=[c for c in mb.columns if c not in ('Entrez_Gene_Id',)]
mb_genes=set(mb.index)
# SCAN-B symbols (leer solo la 1a columna)
sb_genes=set()
with gzip.open(SB/'GSE96058_gene_expression_3273_samples_and_136_replicates_transformed.csv.gz','rt',errors='replace') as f:
    rd=csv.reader(f); next(rd)
    for row in rd:
        sb_genes.add(row[0].strip().strip('"'))
panel=[s for s in top['symbol'] if s in mb_genes and s in sb_genes]
log(f'   panel final (TCGA/METABRIC/SCAN-B comun): {len(panel)} genes')
log(f'   incluye CDH1: {"CDH1" in panel}')

# mapa symbol->ens para extraer de TCGA
sym2ens={s:e for e,s in zip(top['ens'],top['symbol'])}

# ============================================================
# 4. Entrenar en TCGA
# ============================================================
log('4. Entrenando en TCGA: L2 (203g) vs LASSO-CV...')
from sklearn.linear_model import LogisticRegressionCV
from sklearn.model_selection import cross_val_score, StratifiedKFold
def zscore(df): return (df-df.mean())/df.replace(0,np.nan).std()
# TCGA panel matrix (samples x genes)
tcga_X=pd.DataFrame({s: cpm.loc[sym2ens[s]].values for s in panel}, index=cols)
tr_mask=ilc_mask|idc_mask
Xtr=zscore(tcga_X[tr_mask]).fillna(0); ytr=ilc_mask[tr_mask].astype(int)
cv5=StratifiedKFold(5,shuffle=True,random_state=42)

# --- (a) L2 con 203 genes (baseline) ---
clf_l2=LogisticRegression(penalty='l2',C=0.5,max_iter=2000,class_weight='balanced').fit(Xtr.values,ytr)
cv_l2=cross_val_score(LogisticRegression(penalty='l2',C=0.5,max_iter=2000,class_weight='balanced'),
                      Xtr.values,ytr,cv=cv5,scoring='roc_auc').mean()
log(f'   L2-203g: in-sample AUC={roc_auc_score(ytr,clf_l2.predict_proba(Xtr.values)[:,1]):.3f}, '
    f'TCGA 5-fold CV AUC={cv_l2:.3f}')

# --- (b) LASSO (L1) con lambda optima por CV ---
lasso=LogisticRegressionCV(Cs=30, penalty='l1', solver='liblinear', cv=cv5,
                           scoring='roc_auc', class_weight='balanced', max_iter=5000,
                           refit=True).fit(Xtr.values, ytr)
coef=lasso.coef_[0]; nz=np.abs(coef)>1e-8
sel_genes=[g for g,k in zip(panel,nz) if k]
C_opt=lasso.C_[0]
cv_lasso=lasso.scores_[1].mean(axis=0).max()  # mean CV AUC en lambda optima
log(f'   LASSO: C_optima={C_opt:.4f} (lambda={1/C_opt:.2f}), genes seleccionados={nz.sum()}/{len(panel)}')
log(f'   LASSO: in-sample AUC={roc_auc_score(ytr,lasso.predict_proba(Xtr.values)[:,1]):.3f}, '
    f'TCGA 5-fold CV AUC={cv_lasso:.3f}')
# top genes por |coef|
order=np.argsort(-np.abs(coef))
top_sel=[(panel[i], coef[i]) for i in order if abs(coef[i])>1e-8][:15]
log('   Top genes LASSO (|coef|): ' + ', '.join(f'{g}({c:+.2f})' for g,c in top_sel))

clf=lasso  # usar LASSO como modelo principal para validacion/aplicacion

# ============================================================
# 5. Validar en METABRIC
# ============================================================
log('5. Validando en METABRIC...')
samp=pd.read_csv(MB/'data_clinical_sample.txt',sep='\t',comment='#',low_memory=False)
# histologia
samp['is_ilc']=samp['CANCER_TYPE_DETAILED'].eq('Breast Invasive Lobular Carcinoma')
samp['is_idc']=samp['CANCER_TYPE_DETAILED'].eq('Breast Invasive Ductal Carcinoma')
mb_hist=samp.set_index('SAMPLE_ID')[['is_ilc','is_idc']]
mb_panel=mb.loc[panel, mb_samples].T  # samples x genes
mb_panel.index.name='SAMPLE_ID'
mb_use=mb_panel.join(mb_hist,how='inner')
mb_use=mb_use[mb_use['is_ilc']|mb_use['is_idc']]
Xmb=zscore(mb_use[panel]).fillna(0)
ymb=mb_use['is_ilc'].astype(int).values
def boot_auc(y,p,n=2000,seed=42):
    rng=np.random.default_rng(seed); b=[]
    for _ in range(n):
        i=rng.integers(0,len(y),len(y))
        if len(np.unique(y[i]))<2: continue
        b.append(roc_auc_score(y[i],p[i]))
    return np.percentile(b,[2.5,97.5])
# L2-203g
pmb_l2=clf_l2.predict_proba(Xmb.values)[:,1]; auc_l2=roc_auc_score(ymb,pmb_l2)
lo2,hi2=boot_auc(ymb,pmb_l2)
# LASSO
pmb=clf.predict_proba(Xmb.values)[:,1]; auc_mb=roc_auc_score(ymb,pmb)
lo,hi=boot_auc(ymb,pmb)
log(f'   L2-203g     METABRIC AUC={auc_l2:.3f} [{lo2:.3f}-{hi2:.3f}]')
log(f'   >> LASSO-{int(nz.sum())}g METABRIC AUC={auc_mb:.3f} [{lo:.3f}-{hi:.3f}] '
    f'(ILC={ymb.sum()}, IDC={(ymb==0).sum()})')
# Youden threshold del modelo LASSO (bloqueado para SCAN-B)
fpr,tpr,thr=roc_curve(ymb,pmb); yj=thr[np.argmax(tpr-fpr)]
log(f'   Youden threshold (LASSO, locked): {yj:.3f}')

# ============================================================
# 6. Aplicar a SCAN-B -> ILC-score -> test G2 vs G1
# ============================================================
log('6. Aplicando a SCAN-B (imputar ILC, test G2)...')
sb_rows={}
with gzip.open(SB/'GSE96058_gene_expression_3273_samples_and_136_replicates_transformed.csv.gz','rt',errors='replace') as f:
    rd=csv.reader(f); hdr=next(rd); sids=hdr[1:]; want=set(panel)
    for row in rd:
        g=row[0].strip().strip('"')
        if g in want:
            sb_rows[g]=pd.to_numeric(row[1:],errors='coerce')
            if len(sb_rows)==len(want): break
sb_panel=pd.DataFrame(sb_rows); sb_panel['sample_title']=sids
merged=pd.read_csv(SB/'scanb_merged.csv')[['sample_title','group']]
sbm=merged.merge(sb_panel,on='sample_title',how='inner')
sbm=sbm[sbm['group'].isin(['G1','G2'])].dropna(subset=panel)
Xsb=zscore(sbm[panel]).fillna(0)
sbm['ilc_score']=clf.predict_proba(Xsb.values)[:,1]
sbm['ilc_pred']=(sbm['ilc_score']>=yj).astype(int)

g1=sbm[sbm['group']=='G1']; g2=sbm[sbm['group']=='G2']
# continuo (ILC-score)
u,p_cont=mannwhitneyu(g2['ilc_score'],g1['ilc_score'],alternative='greater')
# binario (ILC-pred enrichment)
ct=pd.crosstab(sbm['group'],sbm['ilc_pred'])
_,p_bin,_,_=chi2_contingency(ct)
log(f'   SCAN-B G1 n={len(g1)}, G2 n={len(g2)}')
log(f'   ILC-score (continuo): G1 mediana={g1["ilc_score"].median():.3f} vs '
    f'G2={g2["ilc_score"].median():.3f}, MWU p={p_cont:.2e}')
log(f'   ILC-imputado (Youden): G1={100*g1["ilc_pred"].mean():.1f}% vs '
    f'G2={100*g2["ilc_pred"].mean():.1f}%, chi2 p={p_bin:.2e}')
log(f'   -> {"RECUPERA el enriquecimiento ILC en G2" if (g2["ilc_pred"].mean()>g1["ilc_pred"].mean() and p_bin<0.05) else "no significativo"}')

# ============================================================
# Figura
# ============================================================
fig,axes=plt.subplots(1,3,figsize=(16,4.8)); fig.patch.set_facecolor('white')
# A: METABRIC ROC
axes[0].plot(fpr,tpr,color='#762a83',lw=2.5,label=f'AUC={auc_mb:.3f}')
axes[0].plot([0,1],[0,1],':',color='grey')
axes[0].set_title(f'A. ILC classifier validation\n(METABRIC, ILC={ymb.sum()}/IDC={(ymb==0).sum()})')
axes[0].set_xlabel('1 - Specificity'); axes[0].set_ylabel('Sensitivity')
axes[0].legend(loc='lower right'); axes[0].spines[['top','right']].set_visible(False)
# B: ILC-score distribution G1 vs G2 in SCAN-B
for g,c in [('G1','#4393c3'),('G2','#d6604d')]:
    axes[1].hist(sbm[sbm.group==g]['ilc_score'],bins=30,alpha=0.6,color=c,density=True,label=g)
axes[1].axvline(yj,ls='--',color='black',lw=1,label=f'Youden={yj:.2f}')
axes[1].set_title(f'B. Imputed ILC-score in SCAN-B\nMWU p={p_cont:.1e}')
axes[1].set_xlabel('Lobular score'); axes[1].set_ylabel('Density')
axes[1].legend(fontsize=8.5); axes[1].spines[['top','right']].set_visible(False)
# C: imputed ILC% bar
g1p=100*g1['ilc_pred'].mean(); g2p=100*g2['ilc_pred'].mean()
axes[2].bar(['G1','G2'],[g1p,g2p],color=['#4393c3','#d6604d'],edgecolor='white')
axes[2].set_ylabel('Imputed ILC (%)')
axes[2].set_title(f'C. Imputed ILC enrichment\nG2 {g2p:.0f}% vs G1 {g1p:.0f}% (p={p_bin:.1e})')
for i,v in enumerate([g1p,g2p]): axes[2].text(i,v+0.5,f'{v:.0f}%',ha='center')
axes[2].spines[['top','right']].set_visible(False)
plt.tight_layout()
plt.savefig(INV/'fig_ilc_classifier.pdf',bbox_inches='tight',dpi=200)
plt.savefig(INV/'fig_ilc_classifier.png',bbox_inches='tight',dpi=150)
# copiar figura al directorio del paper
import shutil
shutil.copy(INV/'fig_ilc_classifier.pdf', INV/'her2_lnbi_paper'/'figures'/'fig_ilc_classifier.pdf')
log('\nGuardado: fig_ilc_classifier.pdf (+ copiada a paper)')

# tabla de genes LASSO seleccionados con coeficientes (suplementaria)
sel=pd.DataFrame({'gene':panel,'coef':coef})
sel=sel[np.abs(sel['coef'])>1e-8].copy()
sel['abs']=sel['coef'].abs(); sel=sel.sort_values('abs',ascending=False).drop(columns='abs')
sel['direction']=np.where(sel['coef']<0,'ILC (low expr)','ILC (high expr)')
sel.to_csv(INV/'ilc_lasso_genes.csv',index=False)
log(f'Guardado: ilc_lasso_genes.csv ({len(sel)} genes LASSO con coeficientes)')
(INV/'ilc_classifier_results.txt').write_text('\n'.join(out),encoding='utf-8')
log('Guardado: ilc_classifier_results.txt')
