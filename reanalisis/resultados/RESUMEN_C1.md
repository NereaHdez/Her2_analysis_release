# C1: salida de analisis_deseq_gsea.py

```
## C1. DESeq2 + GSEA Hallmark
  tcga_GHneg_vs_GLneg: 467 muestras, 53213 genes; |log2FC| > 1 y FDR < 0,05: 2738 (140 más altos en GH-, 2598 más altos en GL-)
    GSEA tcga_GHneg_vs_GLneg: FDR < 0,05 arriba: Estrogen Response Early +2.51; Estrogen Response Late +1.92
    GSEA tcga_GHneg_vs_GLneg: FDR < 0,05 abajo: IL-6/JAK/STAT3 Signaling -1.80; Interferon Gamma Response -1.98; Myc Targets V1 -2.00; G2-M Checkpoint -2.04; E2F Targets -2.15; Allograft Rejection -2.20
    Estrogen Response Early: NES +2.51, FDR 0
    GSEA tcga_GHneg_vs_GLneg_sin_amplicon: FDR < 0,05 arriba: Estrogen Response Early +2.72; Estrogen Response Late +1.72
    GSEA tcga_GHneg_vs_GLneg_sin_amplicon: FDR < 0,05 abajo: IL-6/JAK/STAT3 Signaling -1.79; Myc Targets V1 -1.98; Interferon Gamma Response -1.99; G2-M Checkpoint -2.02; E2F Targets -2.13; Allograft Rejection -2.21
    sin el amplicón: Estrogen Response Early NES +2.72, FDR 0
  tcga_GHneg_vs_GHpos: 297 muestras, 50345 genes; |log2FC| > 1 y FDR < 0,05: 2115 (879 más altos en GH-, 1236 más altos en GH+)
    GSEA tcga_GHneg_vs_GHpos: FDR < 0,05 arriba: Estrogen Response Early +2.20; Estrogen Response Late +2.03; Myogenesis +1.66; UV Response Dn +1.60; Pancreas Beta Cells +1.55; KRAS Signaling Dn +1.52
    GSEA tcga_GHneg_vs_GHpos: FDR < 0,05 abajo: Allograft Rejection -2.49; G2-M Checkpoint -2.54; mTORC1 Signaling -2.56; E2F Targets -2.62; Interferon Gamma Response -2.63; Myc Targets V1 -2.68
    Estrogen Response Early: NES +2.20, FDR 0
  scanb_GHneg_vs_GLneg: 2762 muestras, 19407 genes; |log2FC| > 1 y FDR < 0,05: 848 (70 más altos en GH-, 778 más altos en GL-)
    GSEA scanb_GHneg_vs_GLneg: FDR < 0,05 arriba: Estrogen Response Early +2.61; Estrogen Response Late +1.60
    GSEA scanb_GHneg_vs_GLneg: FDR < 0,05 abajo: Complement -2.18; Interferon Alpha Response -2.30; E2F Targets -2.31; Inflammatory Response -2.37; Interferon Gamma Response -2.59; Allograft Rejection -2.66
    Estrogen Response Early: NES +2.61, FDR 0
  CRITERIO C1 («programa estrogénico replicado»): SE CUMPLE
```
