# Pasos en R (híbrido Python → R)

Reescritura en R de los pasos donde R aporta sobre Python, **sin tocar** el
resto del pipeline. `common.py` (Python) sigue siendo la **única fuente** de la
clasificación G1–G4; R solo consume el dataset ya construido.

## Arquitectura

```
common.py ──build──> ds (594 pacientes, grupos G1–G4)
     │
     └─ export_for_r.py ──> _cache/ds.csv ──> r/*.R  (survival, gtsummary)
```

Ventaja: la lógica científica (clasificación, log2CPM, merges de cohortes) vive
en un solo sitio. No hay dos definiciones de "G1" que puedan divergir.

## Pasos portados

| Paso | Python | R | Por qué R |
|------|--------|---|-----------|
| Tabla 1 | `step02_table1.py` | `r/step02_table1.R` | `gtsummary` → Tabla 1 publicable |
| Supervivencia DFI | `step18_dfs.py` | `r/step18_dfs.R` | `survival` + `survminer`, estándar oncología |
| DEG genome-wide G2 vs G1 | `run_pydeseq2.py` | `r/step19_deg.R` | `DESeq2` (Bioconductor) — cross-valida PyDESeq2 gen a gen |
| Enriquecimiento | `run_enrichment.py` | `r/step20_enrichment.R` | `fgsea` (GSEA ranked) + `clusterProfiler` (KEGG/Reactome) |
| 2º motor DEG (robustez) | — | `r/step21_knowseq.R` | `limma-voom` / KnowSeq como chequeo independiente |

El resto de pasos siguen en Python (funcionan y son reproducibles).

### Análisis genome-wide (DEG + enriquecimiento)

Contraste central **G2 vs G1** (HER2-neg, ERBB2-high vs low, enriquecido en ILC),
con ER como covariable. Tres motores para máxima robustez:

1. `step19_deg.R` — **DESeq2** `~ er_status + group`. Cross-valida gen a gen
   contra `deseq2_G2vsG1_results.csv` (PyDESeq2) → resuelve la asimetría up/down
   que señaló la revisión (¿artefacto de software o señal real?).
2. `step20_enrichment.R` — **GSEA** (fgsea + MSigDB Hallmark, ranking sin cutoff)
   + **ORA** (clusterProfiler: KEGG, Reactome) sobre G2-up y G1-up.
3. `step21_knowseq.R` — **limma-voom** (motor que KnowSeq envuelve) como segundo
   motor; compara solapamiento de DEGs con DESeq2 (Pearson r + Jaccard).

Flujo de datos: `export_counts_for_r.py` → `_cache/counts_g1g2.parquet` +
`_cache/coldata_g1g2.csv` (counts crudos G1/G2 desde la clasificación canónica).

Orden de ejecución:
```powershell
py -3 export_counts_for_r.py
Rscript r/step19_deg.R         # DESeq2 + cross-check (primero)
Rscript r/step20_enrichment.R  # necesita el CSV de step19
Rscript r/step21_knowseq.R     # 2º motor, compara con step19
```

## Cómo ejecutar

1. **Instalar R** (Positron es solo el IDE, necesita R aparte):
   - Descargar de https://cran.r-project.org/bin/windows/base/ e instalar.
   - En Positron: reiniciar y seleccionar el intérprete de R.

2. **Exportar los datos** (cada vez que cambien `common.py` o los datos crudos):
   ```powershell
   py -3 export_for_r.py
   ```

3. **Ejecutar un paso en R** (desde la raíz `tcga_pipeline/`):
   ```powershell
   Rscript r/step02_table1.R
   Rscript r/step18_dfs.R
   ```
   O en Positron: `source("r/step18_dfs.R")`.

   La primera vez, `_common.R` instala los paquetes que falten
   (`readr`, `survival`, `survminer`, `dplyr`, `gtsummary`, `gt`).

## Salidas

- `r/step02_table1.R` → `her2_lnbi_paper/figures/table1_G1G4.html`
- `r/step18_dfs.R` → `her2_lnbi_paper/figures/fig_tcga_dfs_R.pdf`
- `r/step19_deg.R` → `_cache/deseq2_G2vsG1_results_R.csv`, `figures/fig_deseq2_volcano_R.pdf`
- `r/step20_enrichment.R` → `_cache/gsea_hallmark_G2vsG1_R.csv`, `ora_*_R.csv`, `figures/fig_gsea_hallmark_R.pdf`
- `r/step21_knowseq.R` → `_cache/limma_G2vsG1_results_R.csv`

Sufijo `_R` en las figuras para no pisar las de Python y poder compararlas.

## Nota sobre KnowSeq

KnowSeq es para **descubrimiento genome-wide** (DEG + enriquecimiento + ML),
no para este análisis dirigido por hipótesis (ERBB2/CDH1 + grupos predefinidos).
Encajaría solo si se añade un análisis nuevo de DEG G1–G4 genome-wide, como
complemento — no como sustituto de los pasos actuales.
