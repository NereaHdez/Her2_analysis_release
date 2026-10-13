# Her2_analysis

Analysis code for:

> Hernandez N\*, Garach I\*, Ortuño FM, Herrera LJ, Valenzuela O, Rojas I.
> *A non-amplified, ERBB2 mRNA-high luminal subset of HER2-negative breast cancer
> carries more HER2 protein than its IHC score indicates: a multi-cohort
> transcriptomic and proteogenomic analysis.* Submitted to NAR Genomics and
> Bioinformatics. (\*equal contribution)

The code is in Python 3, with some survival and summary tables reproduced in R
(`tcga_pipeline/r/`). It uses only public data (see **Data** below); no data are
redistributed here.

## Group naming

The code uses the original group labels. Their correspondence with the paper is:

| Code | Paper  | HER2 status | *ERBB2* mRNA (cohort median split) |
|------|--------|-------------|------------------------------------|
| G1   | N-Low  | negative    | below median                       |
| G2   | N-High | negative    | at or above median                 |
| G3   | P-Low  | positive    | below median                       |
| G4   | P-High | positive    | at or above median                 |

## Installation

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

The analyses were run with Python 3.14 and the package versions pinned in
`requirements.txt`.

## Data

All scripts read their inputs from one data directory, given by the environment
variable `HER2_DATA_DIR` (default: the repository root):

```bash
export HER2_DATA_DIR=/path/to/data      # Windows: set HER2_DATA_DIR=C:\path\to\data
```

File names below are the ones the scripts expect inside `HER2_DATA_DIR`.

| Dataset | Source | Expected file(s) |
|---|---|---|
| TCGA-BRCA STAR gene counts (hg38) | GDC Data Portal | `star_counts_raw/` (per-sample files) and the matrix built from them, `TCGA_BRCA_star_counts_matrix.parquet` |
| TCGA-BRCA clinical XML | GDC Data Portal | parsed by `01_parse_clinical_xmls.py` into `clinical_master.csv` |
| TCGA Pan-Cancer Atlas clinical data and copy number | cBioPortal study `brca_tcga_pan_can_atlas_2018` | `brca_tcga_pan_can_atlas_2018_clinical_data (2).tsv`, `brca_tcga_pan_can_atlas_2018/` |
| TCGA RPPA | TCGA Pan-Cancer Atlas | `RPPA_expression_matrix (1).csv` |
| TCGA somatic mutations (MC3) | UCSC Xena / GDC | `TCGA-BRCA.somaticmutation_wxs.tsv.gz` |
| TCGA 450K methylation | UCSC Xena / GDC | `TCGA-BRCA.methylation450.tsv.gz` (ERBB2 probes extracted to `erbb2_methyl_betas.tsv`) |
| CPTAC-BRCA proteogenomics | Krug et al., *Cell* 2020, Supplementary Data 1 | `Supplementary_Data_1_CPTAC.csv` |
| SCAN-B | GEO GSE96058 | `SCAN-B/` |
| METABRIC | cBioPortal study `brca_metabric` | `Validaciones extra/brca_metabric/` |
| MBC Project | cBioPortal study `brca_mbcproject_2022` | `Validaciones extra/brca_mbcproject_2022/` |
| FUSCC HER2-low cohort | Source data of Dai et al., *Nat Commun* 2023 | `Validaciones extra/Minimum dataset.xlsx` |

Intermediate files (`erbb2_gistic_cna.csv`, `erbb2_mutations.tsv`,
`erbb2_methyl_probes.csv`, `deseq2_G2vsG1_results.csv`, the FUSCC `master_fuscc.csv`)
are produced by the scripts listed below.

## Running the analysis

1. **Clinical table:** `python 01_parse_clinical_xmls.py --xml_dir <xml dir> --output clinical_master.csv`
2. **TCGA pipeline** (group definition, tables, logistic models, RPPA, copy number,
   methylation, mutations, METABRIC, CPTAC, sensitivity analyses):
   `python run_tcga.py --all` (single steps: `python run_tcga.py --steps 08 16`).
   `tcga_pipeline/common.py` builds the analytic cohort (n = 594) once and caches it.
3. **Differential expression and GSEA:** `python run_pydeseq2.py`, then
   `python run_enrichment.py`.
4. **FUSCC:** in `Validaciones extra/fuscc_analysis/`, run `build_master.py`, then
   `analyze.py`, `analyze2.py` and `triangulate.py`.
5. **Figures:** see the table below.

## Figures

| Paper figure | Script(s) |
|---|---|
| Figure 1 | `tcga_pipeline/step01_distribution.py`, `redesign_fig1_fig2.py` |
| Figure 2 | `generate_main_figures.py`, `assemble_figures.py` |
| Figure 3 | `fig3_gsea_styled.py`, `regen_gsea_figure.py` |
| Figure 4 | `fig_mechanism.py` |
| Figure 5 | `generate_main_figures.py` (`fig5()`) |
| Figure 6 | `protein_concordance.py` |
| Figure 7 | `generate_main_figures.py`, `assemble_figures.py` |
| Figure 8 | `metabric_validation.py`, `fig_metabric_final.py` |
| Figure 9 | `fig_fuscc_validation.py` |
| Supplementary Figure S1 | `tcga_pipeline/step13_sensitivity.py`, `generate_npj_figures.py` |
| Supplementary Figure S2 | `mbc_metastatic.py` |
| Supplementary Figure S3 | `ilc_classifier.py` |
| Supplementary Figure S4 | `fig_fuscc_triangulation.py` |

Other scripts: `misclassification_sensitivity.py` (IHC scoring-error simulation
reported in the Results), `ihc0_ultralow_bridge.py` (IHC 0 comparison with the IHC 1+
protein distribution), `regen_rppa_within_ihc.py` (stand-alone version of Figure 5A),
`concordance_3way.py`, `cross_platform_compare.py`, `amplicon_cna.py`,
`verify_rppa.py`.

## Notes

- Comments and some printed output are partly in Spanish.
- Random seeds are fixed in the scripts (GSEA: 0; bootstrap and classifiers: 42).

## License

MIT (see `LICENSE`).

## Citation

See `CITATION.cff`.
