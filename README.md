# High ERBB2 mRNA in HER2-negative breast cancer: reproducible analysis of TCGA-BRCA, SCAN-B and METABRIC

Code, analysis plan and results for the article *HER2-negative breast tumors with high ERBB2 mRNA are luminal and mostly non-amplified: an integrative analysis of three public cohorts*.

Every number, table and figure of the article can be regenerated from public data with the scripts in this repository.

Version 2.0.0 corresponds to this article. The code of an earlier version of the study is kept under the tag `v1.0.0`.

## Data

All data are public. `reanalisis/scripts/00_descarga_datos.sh` downloads the data of the original plan (about 400 MB), and `02_descarga_capas.sh` and `descarga_metilacion.py` download the data of the additional layers (about 40 MB).

| Cohort | Data | Source |
|---|---|---|
| TCGA-BRCA | STAR gene counts (GDC harmonized) | GDC hub of UCSC Xena |
| TCGA-BRCA | HER2 IHC/FISH, ER, PR, histology; PAM50 subtype; ERBB2 copy number (GISTIC, log2CNA) | cBioPortal (`brca_tcga`, `brca_tcga_pan_can_atlas_2018`) |
| TCGA-BRCA | HER2 and HER2 pY1248 protein (RPPA), HER2 protein by mass spectrometry (CPTAC), 17q12 amplicon copy number, MC3 mutations | cBioPortal (`brca_tcga_pan_can_atlas_2018`) |
| TCGA-BRCA | Illumina 450K methylation, 51 ERBB2 probes | GDC hub of UCSC Xena |
| SCAN-B | Raw gene counts and clinical annotation (3,207 tumors) | GEO GSE202203 |
| METABRIC | Clinical data, mRNA (microarray), copy number, RRBS promoter methylation | cBioPortal (`brca_metabric`) |
| CPTAC 2020 | mRNA and HER2 protein (mass spectrometry) | cBioPortal (`brca_cptac_2020`) |
| MBC Project | mRNA of metastatic tumors | cBioPortal (`brca_mbcproject_2022`) |
| FUSCC | Source data of Dai et al. 2023 (Nat Commun 14:5112) | Springer supplementary file |
| PAM50 | Centroids `pam50.robust` | genefu (Bioconductor) |
| Hallmark | MSigDB Hallmark 2020 gene sets | Enrichr |

## How to run

Two Python 3.10 environments are used. `requirements.txt` covers the main analysis, figures and verification, and `requirements_capas.txt` covers the methylation download, DESeq2/GSEA and the variance and prediction analyses (it needs a newer SciPy for PyDESeq2).

```bash
python3.10 -m venv env      && env/bin/pip install -r requirements.txt
python3.10 -m venv env_capas && env_capas/bin/pip install -r requirements_capas.txt
PYTHON=env/bin/python PYTHON_CAPAS=env_capas/bin/python bash ejecuta_todo.sh
```

| Step | Script | Output |
|---|---|---|
| 0 | `reanalisis/scripts/00_descarga_datos.sh` | `reanalisis/datos/` |
| 1 | `reanalisis/scripts/01_prepara_datos.py`, `construye_tcga_xena.py` | clinical tables, gene map, PAM50 centroids, TCGA log2(CPM+1) matrix |
| 2 | `reanalisis/scripts/analisis.py` | groups, PAM50 with 50 and 48 genes, logistic models, KHB mediation, SCAN-B replication, threshold sensitivity |
| 3 | `reanalisis/scripts/analisis2.py`, `datos_figuras.py`, `tabla1.py` | ERBB2 copy number, Cox models and Kaplan–Meier, AUC of IHC 0 vs 1+/2+, per-patient tables, Table 1 |
| 4 | `02_descarga_capas.sh`, `descarga_metilacion.py`, `analisis_capas.py`, `analisis_deseq_gsea.py` | METABRIC, 17q12 amplicon, methylation, mutations, HER2 protein (RPPA and CPTAC), MBC, FUSCC, SCAN-B by endocrine therapy, DESeq2 and GSEA (`reanalisis/resultados/capas/`) |
| 5 | `analisis_varianza_prediccion.py`, `d2_cptac_externo.py` | decomposition of ERBB2 mRNA variance (D1), prediction of high HER2 protein (D2) and its check in CPTAC |
| 6 | `figuras/fig1.py` … `fig4.py`, `figS1.py`, `figS2_gsea.py`, `figS3_metilacion.py`, `figS4_cohortes.py`, `figS5_pronostico.py` | Figures 1–4 and Figures S1–S5 of Online Resource 1 |
| 7 | `verificacion/verifica_independiente.py`, `verifica_independiente_capas.py` | recompute the estimates with independent code (see below) |

The expected outputs are included in `reanalisis/resultados/`. `RESUMEN.md`, `RESUMEN_ADENDA.md`, `RESUMEN_CAPAS.md`, `RESUMEN_C1.md` and `RESUMEN_D.md` summarize all results.

## Verification

- `verificacion/verifica_independiente.py` recomputes the main estimates of the plan and of amendments a and b with scikit-learn, lifelines, and χ² and AUC written by hand.
- `verificacion/verifica_independiente_capas.py` recomputes the additional layers from the downloaded files without importing any analysis script. It uses Mann–Whitney, Fisher and Benjamini–Hochberg written by hand, R² and LMG with numpy, partial correlations from the inverse correlation matrix, Cox models with lifelines, and a Newton logistic regression with its own cross-validation folds. For DESeq2 and GSEA it checks direction and ranking with a Welch t-test per gene and a mean score per Hallmark set. It reports 229 checks, all passing.
- `verificacion/verifica_cifras.py [--capas] manuscript.tex [other.tex ...]` checks every number in the manuscript files against the outputs in `reanalisis/resultados/`. With `--capas`, numbers that match only the outputs of the additional layers are accepted. Without it, they are listed separately for review.

## Analysis plan

The plan and its amendments are in `reanalisis/` (in Spanish). Each was written before the analyses it describes were run, and `reanalisis/PLAN.md5` lists their MD5 checksums (`md5sum -c PLAN.md5`).

| File | Content |
|---|---|
| `PLAN_REANALISIS.md` | definitions, analyses A–E and their criteria |
| `ADENDA_20261215_cn_supervivencia.md` | analyses F–H (copy number, prognosis, AUC) |
| `NOTA_20261215_codificacion_ganglios.md` | coding of nodal status in SCAN-B |
| `ADENDA_20261215b_correcciones_datos.md` | HER2 status from the clinical group in SCAN-B; exclusion of IHC/FISH-discordant tumors in TCGA |
| `ADENDA_20261216c_capas.md` | additional layers C1–C12 (expression programs, amplicon, methylation, mutations, protein, METABRIC, MBC, FUSCC, endocrine therapy, IHC 0/1+ only, simulated IHC reclassification) |
| `ADENDA_20261216d_varianza_y_prediccion.md` | D1 (variance decomposition of ERBB2 mRNA) and D2 (prediction of high HER2 protein) |

Folder and variable names are in Spanish: `datos` = data, `resultados` = results, `figuras` = figures, `verificacion` = verification, `capas` = layers.

## License

The code is released under the MIT License (see `LICENSE`). The data belong to their original sources and are not redistributed here.
