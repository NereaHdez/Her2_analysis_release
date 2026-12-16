# Reanálisis ERBB2: salida de analisis.py

```
TCGA: 1095 pacientes con expresión de tumor primario
  IHC 0/1+ con FISH positiva (discordantes, excluidos): 3
  sin IHC: 474; 2+ sin FISH definitiva: 25 (sin dato 22, dudosa/indeterminada 3)
  Kruskal-Wallis ERBB2 por categoría IHC (0, 1+, 2+/ISH-, 2+/ISH+, 3+): p = 2.14e-45
  Rango ERBB2 cohorte 4.12-13.98; en HER2-neg rango 8.37
  ILC LumA (oficial) en la cohorte: 78.6 %
  IHC 0 en HER2-neg: ILC 8.2 % (n=85) frente a no ILC 14.1 % (n=382), χ² p = 0.20
  Spearman CDH1-ERBB2 HER2-neg: rho = 0.062, p = 0.180 (n=467)
  Spearman CDH1-ERBB2 ILC HER2-neg: rho = -0.051, p = 0.641 (n=85)

## TCGA-BRCA: n analítica = 593; mediana ERBB2 = 8.560 log2(CPM+1)
  grupos: GH+ 114, GH- 183, GL+ 12, GL- 284
  PAM50 propio (50 genes) frente al oficial: 81.3 % de acuerdo (n=529)
  PAM50 48 genes frente al oficial: 81.7 %
  PAM50 48 frente a 50 genes: 95.6 % de acuerdo
  cambios 50→48: {'Basal': {'Basal': 89, 'Her2': 0, 'LumA': 0, 'LumB': 0, 'Normal': 0}, 'Her2': {'Basal': 1, 'Her2': 84, 'LumA': 0, 'LumB': 12, 'Normal': 0}, 'LumA': {'Basal': 0, 'Her2': 0, 'LumA': 209, 'LumB': 9, 'Normal': 1}, 'LumB': {'Basal': 0, 'Her2': 1, 'LumA': 1, 'LumB': 174, 'Normal': 0}, 'Normal': {'Basal': 0, 'Her2': 0, 'LumA': 1, 'LumB': 0, 'Normal': 11}}

  cohorte      variable  GL-_n  GL-_%  GH-_n  GH-_%   p_chi2
TCGA-BRCA           ILC    284     13    183   26.2 0.000489
TCGA-BRCA            ER    284   71.8    183   91.8 3.12e-07
TCGA-BRCA            PR    283   64.7    183     82 8.35e-05
TCGA-BRCA          TNBC    283   27.2    183   6.56 6.03e-08
TCGA-BRCA  LumA_oficial    258   42.2    160   70.6 2.86e-08
TCGA-BRCA       LumA_50    284   29.2    183   55.7 1.89e-08
TCGA-BRCA       LumA_48    284   31.7    183   55.7  4.2e-07
TCGA-BRCA Basal_oficial    258   24.4    160   6.25 3.78e-06
TCGA-BRCA  Her2_oficial    258    3.1    160   3.12        1

  % por grupo (4 grupos):
        ILC    ER    PR  TNBC  LumA_oficial  LumA_48  Her2_oficial  Basal_oficial
grupo                                                                            
GH+    12.3  73.5  57.0   0.0          32.7     21.1          42.6            2.0
GH-    26.2  91.8  82.0   6.6          70.6     55.7           3.1            6.2
GL+    16.7  75.0  66.7   0.0          20.0     25.0          10.0           20.0
GL-    13.0  71.8  64.7  27.2          42.2     31.7           3.1           24.4
  ERBB2 mediana GL- 7.944, GH- 8.998, Mann-Whitney p = 1.99e-74
  Spearman deciles ERBB2 frente a % ILC (HER2-neg): rho = 0.879, p = 8.14e-04
  Mediación ILC→LumA_oficial→GH-: KHB 0.179 IC95 [0.059, 0.339]; proporción mediada 0.36 [-1.38, 2.32]; a×b 0.963 [0.305, 2.072] (1973 remuestreos)
  Mediación ILC→LumA_48→GH-: KHB 0.213 IC95 [0.080, 0.389]; proporción mediada 0.32 [0.10, 1.29]; a×b 0.958 [0.356, 1.866] (1965 remuestreos)

                                         modelo   OR  ic_inf  ic_sup        p
ILC                                  M1 (todos) 1.91    1.16    3.16   0.0113
ER                                   M1 (todos) 4.06    2.21    7.48 6.85e-06
ihc                                  M1 (todos) 2.41    1.72    3.37 3.48e-07
ILC           M1 (n=418, mismos que M2 oficial) 1.62   0.947    2.75   0.0782
ER            M1 (n=418, mismos que M2 oficial) 3.44    1.85    6.39 9.11e-05
ihc           M1 (n=418, mismos que M2 oficial)  2.2    1.56     3.1 7.83e-06
ILC           M2 + LumA oficial (LR p=1.43e-04) 1.38   0.796    2.38    0.252
ER            M2 + LumA oficial (LR p=1.43e-04) 1.98   0.991    3.96   0.0531
ihc           M2 + LumA oficial (LR p=1.43e-04) 2.25    1.58    3.21 6.55e-06
LumA_oficial  M2 + LumA oficial (LR p=1.43e-04) 2.55    1.56    4.17 0.000198
ILC                M1 (n=467, mismos que M2 48) 1.91    1.16    3.16   0.0113
ER                 M1 (n=467, mismos que M2 48) 4.06    2.21    7.48 6.85e-06
ihc                M1 (n=467, mismos que M2 48) 2.41    1.72    3.37 3.48e-07
ILC                M2 + LumA 48 (LR p=7.30e-04) 1.58   0.939    2.65   0.0849
ER                 M2 + LumA 48 (LR p=7.30e-04) 2.97    1.56    5.64 0.000889
ihc                M2 + LumA 48 (LR p=7.30e-04) 2.59    1.83    3.68  8.4e-08
LumA_48            M2 + LumA 48 (LR p=7.30e-04) 2.13    1.37    3.31 0.000814

SCAN-B: 3207 muestras; genes que faltan: []
  histología: {'Ductal': 2596, 'Lobular': 383, 'Other': 228}
  her2: {'0': 2764, 'NA': 425, '1': 18}
  HER2 por grupo clínico y campo her2: positivos 410, negativos 2762, sin dato 32, contradictorios 3

## SCAN-B (GSE202203): n analítica = 3172; mediana ERBB2 = 8.473 log2(CPM+1)
  grupos: GH+ 382, GH- 1204, GL+ 28, GL- 1558
  PAM50 propio (50 genes) frente al oficial: 86.8 % de acuerdo (n=3172)
  PAM50 48 genes frente al oficial: 85.8 %
  PAM50 48 frente a 50 genes: 92.8 % de acuerdo
  cambios 50→48: {'Basal': {'Basal': 322, 'Her2': 3, 'LumA': 0, 'LumB': 0, 'Normal': 1}, 'Her2': {'Basal': 24, 'Her2': 343, 'LumA': 4, 'LumB': 78, 'Normal': 2}, 'LumA': {'Basal': 2, 'Her2': 2, 'LumA': 1355, 'LumB': 46, 'Normal': 39}, 'LumB': {'Basal': 1, 'Her2': 12, 'LumA': 3, 'LumB': 752, 'Normal': 0}, 'Normal': {'Basal': 4, 'Her2': 3, 'LumA': 3, 'LumB': 0, 'Normal': 173}}

           cohorte      variable  GL-_n  GL-_%  GH-_n  GH-_%   p_chi2
SCAN-B (GSE202203)           ILC   1558   11.1   1204   16.1 0.000151
SCAN-B (GSE202203)            ER   1557   81.4   1200   95.2 2.42e-27
SCAN-B (GSE202203)            PR   1557     72   1200   82.2 4.21e-10
SCAN-B (GSE202203)          TNBC   1557   17.9   1200    4.5 1.55e-26
SCAN-B (GSE202203)  LumA_oficial   1558   42.7   1204   65.6 1.21e-32
SCAN-B (GSE202203)       LumA_50   1558   38.4   1204   59.6 3.17e-28
SCAN-B (GSE202203)       LumA_48   1558   41.8   1204   61.9 2.44e-25
SCAN-B (GSE202203) Basal_oficial   1558   17.8   1204   1.83 1.81e-40
SCAN-B (GSE202203)  Her2_oficial   1558    3.4   1204   2.74    0.378

  % por grupo (4 grupos):
        ILC    ER    PR  TNBC  LumA_oficial  LumA_48  Her2_oficial  Basal_oficial
grupo                                                                            
GH+     3.1  68.3  48.7   0.0          16.0     10.5          48.4            3.4
GH-    16.1  95.2  82.2   4.5          65.6     61.9           2.7            1.8
GL+     0.0  85.7  67.9   0.0          28.6     25.0           0.0            7.1
GL-    11.1  81.4  72.0  17.9          42.7     41.8           3.4           17.8
  ERBB2 mediana GL- 7.916, GH- 8.867, Mann-Whitney p = 0.00e+00
  Spearman deciles ERBB2 frente a % ILC (HER2-neg): rho = 0.906, p = 3.07e-04
  Mediación ILC→LumA_oficial→GH-: KHB 0.087 IC95 [0.049, 0.136]; proporción mediada 0.30 [0.14, 1.11]; a×b 0.387 [0.212, 0.625] (2000 remuestreos)
  Mediación ILC→LumA_48→GH-: KHB 0.035 IC95 [0.004, 0.070]; proporción mediada 0.12 [0.00, 0.46]; a×b 0.147 [0.017, 0.306] (2000 remuestreos)

                                          modelo   OR  ic_inf  ic_sup        p
ILC                                   M1 (todos) 1.33    1.06    1.66   0.0121
ER                                    M1 (todos) 4.43    3.29    5.95 7.91e-23
ILC           M1 (n=2757, mismos que M2 oficial) 1.33    1.06    1.66   0.0121
ER            M1 (n=2757, mismos que M2 oficial) 4.43    3.29    5.95 7.91e-23
ILC            M2 + LumA oficial (LR p=5.58e-17) 1.23   0.979    1.54   0.0755
ER             M2 + LumA oficial (LR p=5.58e-17) 3.05    2.24    4.16 1.78e-12
LumA_oficial   M2 + LumA oficial (LR p=5.58e-17) 2.01    1.71    2.38 1.01e-16
ILC                M1 (n=2757, mismos que M2 48) 1.33    1.06    1.66   0.0121
ER                 M1 (n=2757, mismos que M2 48) 4.43    3.29    5.95 7.91e-23
ILC                 M2 + LumA 48 (LR p=6.03e-12) 1.29    1.03    1.62   0.0258
ER                  M2 + LumA 48 (LR p=6.03e-12) 3.27     2.4    4.45 6.59e-14
LumA_48             M2 + LumA 48 (LR p=6.03e-12) 1.77     1.5    2.08 7.81e-12
```
