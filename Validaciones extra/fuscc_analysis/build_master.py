"""Reconstruct a per-patient master matrix from the FUSCC HER2-low source-data Excel.
All sheets keyed by 4-letter patient code (strip _RNA_T / _PRO_T suffixes)."""
import pandas as pd, numpy as np, sys, io, re
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

XL = pd.ExcelFile('../Minimum dataset.xlsx')

def base_id(x):
    if pd.isna(x): return None
    return re.sub(r'_(RNA|PRO)_T$', '', str(x).strip())

# ---- 1. Clinical backbone (Table 1-2): row0 is header, col0 is ID ----
raw = XL.parse('Table 1-2&S1-2', header=None)
cols = ['PID'] + list(raw.iloc[0, 1:].values)
clin = raw.iloc[1:].copy(); clin.columns = cols
clin['PID'] = clin['PID'].map(base_id)
clin = clin.dropna(subset=['PID']).set_index('PID')
print('Clinical backbone:', clin.shape, '| unique PID', clin.index.nunique())

def load_idval(sheet, valname, idcol=0, valcol=1, groupcol=None, header_row=0):
    raw = XL.parse(sheet, header=None)
    body = raw.iloc[header_row+1:].copy()
    out = pd.DataFrame({'PID': body.iloc[:, idcol].map(base_id),
                        valname: pd.to_numeric(body.iloc[:, valcol], errors='coerce')})
    if groupcol is not None:
        out['grp_'+valname] = body.iloc[:, groupcol].values
    return out.dropna(subset=['PID']).set_index('PID')

# ---- 2. ERBB2 mRNA (S8a) and protein (S8b) ----
mrna = load_idval('Fig S8a', 'ERBB2_mRNA', 0, 1, 2)
prot = load_idval('Fig S8b', 'ERBB2_protein', 0, 1, 2)
print('ERBB2 mRNA:', mrna.shape, '| protein:', prot.shape,
      '| mRNA-prot overlap:', len(set(mrna.index) & set(prot.index)))

# ---- 3. ERBB2 copy number from Fig 4e (Copy number block: cols 5=ID,6=ERBB2,7=cluster) ----
raw = XL.parse('Fig 4e', header=None)
cnb = raw.iloc[2:, [5, 6, 7]].copy(); cnb.columns = ['PID', 'ERBB2_CN', 'cn_cluster']
cnb['PID'] = cnb['PID'].map(base_id)
cnb['ERBB2_CN'] = pd.to_numeric(cnb['ERBB2_CN'], errors='coerce')
cnb = cnb.dropna(subset=['PID']).set_index('PID')
print('ERBB2 CN (Fig4e):', cnb.shape)

# ---- 4. 17q amplicon continuous (Fig 5b-d) ----
raw = XL.parse('Fig 5b-d', header=None)
amp = raw.iloc[1:, :].copy(); amp.columns = ['PID', 'chr17q12', 'chr17q11', 'chr17q21', 'grp_cnv']
amp['PID'] = amp['PID'].map(base_id)
for c in ['chr17q12', 'chr17q11', 'chr17q21']:
    amp[c] = pd.to_numeric(amp[c], errors='coerce')
amp = amp.dropna(subset=['PID']).set_index('PID')
print('17q CNV continuous (Fig5b-d):', amp.shape)

# ---- 5. Amplicon categorical + DMFS (Fig 5e-h) ----
raw = XL.parse('Fig 5e-h&S10h-i', header=None)
ampc = raw.iloc[1:, :].copy()
ampc.columns = ['PID', 'Del_17q11', 'Del_17q21', 'Amp_17q12_cat', 'HER2_low_status', 'DMFS_status', 'DMFS_time']
ampc['PID'] = ampc['PID'].map(base_id)
ampc['DMFS_status'] = pd.to_numeric(ampc['DMFS_status'], errors='coerce')
ampc['DMFS_time'] = pd.to_numeric(ampc['DMFS_time'], errors='coerce')
ampc = ampc.dropna(subset=['PID']).set_index('PID')
print('Amplicon categorical+DMFS (Fig5e-h):', ampc.shape)
print('  Amp_17q12_cat values:', ampc['Amp_17q12_cat'].value_counts().to_dict())

# ---- 6. Genomic instability (Fig 5i) ----
raw = XL.parse('Fig 5i', header=None)
gi = raw.iloc[1:, :].copy()
gi.columns = ['PID', 'HRD_score', 'LOH', 'NtAI', 'LST', 'SAiCNA', 'cn_group']
gi['PID'] = gi['PID'].map(base_id)
for c in ['HRD_score', 'LOH', 'NtAI', 'LST', 'SAiCNA']:
    gi[c] = pd.to_numeric(gi[c], errors='coerce')
gi = gi.dropna(subset=['PID']).set_index('PID')
print('Genomic instability (Fig5i):', gi.shape)

# ---- 7. Luminal/ER genes (Fig S10a) ----
raw = XL.parse('Fig S10a', header=None)
ergenes = list(raw.iloc[0, 1:8].values)  # ESR1 BCL2 PGR GPR160 FOXA1 BAG1 AR
er = raw.iloc[1:, :9].copy(); er.columns = ['PID'] + ergenes + ['grp_er']
er['PID'] = er['PID'].map(base_id)
for c in ergenes:
    er[c] = pd.to_numeric(er[c], errors='coerce')
er = er.dropna(subset=['PID']).set_index('PID')
print('ER/luminal genes (S10a):', er.shape, '| genes', ergenes)

# ---- 8. Endocrine scores (S10b, S10c) ----
endo = load_idval('Fig S10b', 'Endocrine_sens', 0, 1, 2)
setep = load_idval('Fig S10c', 'SETep', 0, 1, 2)
print('Endocrine_sens:', endo.shape, '| SETep:', setep.shape)

# ---- 9. Survival OS (Fig 2a) ----
raw = XL.parse('Fig 2a', header=None)
surv = raw.iloc[1:, :].copy(); surv.columns = ['PID', 'OS_event', 'OS_time', 'cluster_surv']
surv['PID'] = surv['PID'].map(base_id)
surv['OS_event'] = pd.to_numeric(surv['OS_event'], errors='coerce')
surv['OS_time'] = pd.to_numeric(surv['OS_time'], errors='coerce')
surv = surv.dropna(subset=['PID']).set_index('PID')
print('Survival OS (Fig2a):', surv.shape)

# ---- MERGE ----
master = clin.copy()
for df, cols_keep in [
    (mrna, ['ERBB2_mRNA']), (prot, ['ERBB2_protein']), (cnb, ['ERBB2_CN']),
    (amp, ['chr17q12', 'chr17q11', 'chr17q21']),
    (ampc, ['Amp_17q12_cat', 'DMFS_status', 'DMFS_time']),
    (gi, ['HRD_score', 'LOH', 'NtAI', 'LST']),
    (er, ergenes), (endo, ['Endocrine_sens']), (setep, ['SETep']),
    (surv, ['OS_event', 'OS_time']),
]:
    master = master.join(df[cols_keep], how='left')

print('\n===== MASTER MATRIX =====')
print('shape:', master.shape)
avail = master.notna().sum().sort_values(ascending=False)
print('\nData availability per column:')
print(avail.to_string())

master.to_csv('master_fuscc.csv')
try:
    master.astype({c: 'str' for c in master.select_dtypes('object').columns}).to_parquet('master_fuscc.parquet')
except Exception as e:
    print('parquet skipped:', e)
print('\nSaved master_fuscc.csv (+parquet)')

# IHC status summary
print('\nHER2 IHC (HER2_low_status_long_RE):')
print(master['HER2_low_status_long_RE'].value_counts(dropna=False).to_string())
print('\nHER2-neg (0+low) with ERBB2 mRNA available:',
      master.loc[master['HER2_low_status_RE'].isin(['HER2_0','HER2_low']), 'ERBB2_mRNA'].notna().sum())
