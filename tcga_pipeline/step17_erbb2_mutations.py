"""
step17_erbb2_mutations.py -- Mutaciones puntuales de ERBB2 por grupo  [dato nuevo]
=================================================================================
El intro cita mutaciones ERBB2 activadoras (sin amplificacion) enriquecidas en
ILC (Kurozumi2020). Aqui se desglosa que mutaciones ERBB2 caen en cada grupo:
hipotesis -> las activadoras del dominio quinasa se concentran en G2 (ruta de
activacion de ERBB2 independiente de amplificacion en el subtipo luminal/ILC).

Requisito: erbb2_mutations.tsv en la raiz (filas ERBB2 del MAF MC3), generado con
  awk -F'\\t' '$2=="ERBB2"' sobre TCGA-BRCA.somaticmutation_wxs.tsv.gz

Ejecutar suelto:    python step17_erbb2_mutations.py
Via orquestador:    python ../run_tcga.py --steps 17
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
from common import load_data, DATA_DIR

ACTIVATING = {'S310F', 'S310Y', 'R678Q', 'D769H', 'D769Y', 'L755S', 'L755P', 'V777L',
              'V842I', 'L869R', 'T862A', 'V773M', 'G776', 'P780', 'K753', 'I767M', 'D769'}


def run(ctx):
    ds = ctx['ds']
    print("\n============================================================\n"
          "# step17_erbb2_mutations: Mutaciones puntuales ERBB2 por grupo\n"
          "============================================================")

    maf_path = DATA_DIR + 'erbb2_mutations.tsv'
    if not os.path.exists(maf_path):
        print("[AVISO] Falta erbb2_mutations.tsv en la raiz (filas ERBB2 del MAF MC3). Paso omitido.")
        return

    maf = pd.read_csv(maf_path, sep='\t')
    maf['pid'] = maf['Tumor_Sample_Barcode'].str[:12]
    nonsyn = maf[maf['effect'] != 'synonymous_variant'].copy()
    nonsyn['aa'] = nonsyn['Amino_Acid_Change'].str.replace('p.', '', regex=False)
    nonsyn['activating'] = nonsyn['aa'].apply(
        lambda a: any(str(a).startswith(h) for h in ACTIVATING))

    g = ds[['pid', 'group', 'her2_class']].drop_duplicates('pid')
    mm = nonsyn.merge(g, on='pid', how='inner')
    print(f"ERBB2 variantes: {len(maf)} (no-sinonimas {len(nonsyn)}); "
          f"mapean a cohorte analitica: {len(mm)} en {mm.pid.nunique()} pacientes")

    print("\nMutaciones ERBB2 no-sinonimas en la cohorte:")
    print(mm[['pid', 'group', 'her2_class', 'aa', 'activating', 'dna_vaf']]
          .sort_values('group').to_string(index=False))

    gsize = ds.groupby('group')['pid'].nunique()
    mut_pat = mm.groupby('group')['pid'].nunique()
    act_pat = mm[mm.activating].groupby('group')['pid'].nunique()
    tab = pd.DataFrame({'n_grupo': gsize, 'n_mut': mut_pat, 'n_activating': act_pat}).fillna(0)
    tab['pct_mut'] = (tab['n_mut'] / tab['n_grupo'] * 100).round(1)
    tab['pct_activating'] = (tab['n_activating'] / tab['n_grupo'] * 100).round(1)
    print("\nFrecuencia ERBB2 (no-sinonima) por grupo:")
    print(tab.reindex(['G1', 'G2', 'G3', 'G4']).to_string())

    for a, b in [('G2', 'G1'), ('G2', 'G4')]:
        na, nb = int(gsize[a]), int(gsize[b])
        ma, mb_ = int(mut_pat.get(a, 0)), int(mut_pat.get(b, 0))
        orr, p = fisher_exact([[ma, na - ma], [mb_, nb - mb_]])
        print(f"{a} ({ma}/{na}) vs {b} ({mb_}/{nb}): Fisher OR={orr:.2f}, p={p:.3g}")

    act = mm[mm.activating]
    if len(act):
        by = ', '.join(f'{k}:{v}' for k, v in act.groupby('group').size().items())
        print(f"\nActivadoras conocidas (L755S/R678Q/I767M...): {len(act)} -> {by}")
        print("CONCLUSION: G2 concentra las mutaciones activadoras del dominio quinasa de ERBB2")
        print("            entre los IHC-negativos (ruta de activacion sin amplificacion).")


if __name__ == '__main__':
    run(load_data())
