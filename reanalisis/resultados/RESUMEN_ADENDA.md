# Adenda: salida de analisis2.py

```
## F. Número de copias de ERBB2 (TCGA)
  HER2-neg con número de copias: 450 de 467
grupo   n  gistic_-2_%  gistic_-1_%  gistic_+0_%  gistic_+1_%  gistic_+2_%  log2CNA_mediana
  GL- 273            0         38.1         47.6         13.9        0.366           -0.015
  GH- 177            0         5.65         55.9         33.9         4.52            0.018
  GL+  12            0           50           50            0            0           -0.186
  GH+ 109            0        0.917         8.26         20.2         70.6             3.66
  ganancia +1: GL- 13.9 % frente a GH- 33.9 %, χ² p = 9.63e-07
  amplificación +2: GL- 0.4 % frente a GH- 4.5 %, χ² p = 6.34e-03
  log2CNA mediana GL- -0.015, GH- 0.018, Mann-Whitney p = 1.37e-15

  F2 logit GH- ~ log2CNA + ER + LumA(48) + ILC:
        modelo    n   OR  ic_inf  ic_sup        p
log2CNA     F2  450 21.8    9.75    48.7 5.96e-14
ER          F2  450 2.48    1.21    5.07   0.0133
LumA_48     F2  450 2.58    1.59    4.17 0.000111
ILC         F2  450 1.71   0.992    2.95   0.0536

  F3 R² de ERBB2 mRNA (HER2-neg):
    log2CNA: R² = 0.288; coef log2CNA 0.99 (p=6.1e-35)
    ER+LumA48: R² = 0.136
    todo: R² = 0.403; coef log2CNA 0.97 (p=8.6e-38)

## G. Pronóstico (SCAN-B)
  HER2-neg: 2762; con RFI 2627 (eventos 133); con OS 2761 (eventos 403)
  G1 sin ajustar               RFI   n=2627  eventos=133  HR GH- 0.64 [0.45, 0.92] p=0.0153
  G1 clínico                   RFI   n=2527  eventos=129  HR GH- 0.79 [0.54, 1.14] p=0.21
  G2 clínico+biológico         RFI   n=2524  eventos=129  HR GH- 0.91 [0.62, 1.33] p=0.625
  G3 ER+ clínico+biológico     RFI   n=2219  eventos=86   HR GH- 0.88 [0.56, 1.36] p=0.553
  G1 sin ajustar               OS    n=2761  eventos=403  HR GH- 0.76 [0.62, 0.93] p=0.00836
  G1 clínico                   OS    n=2651  eventos=379  HR GH- 0.80 [0.65, 0.99] p=0.0423
  G2 clínico+biológico         OS    n=2647  eventos=379  HR GH- 0.86 [0.70, 1.07] p=0.171
  G3 ER+ clínico+biológico     OS    n=2324  eventos=292  HR GH- 0.91 [0.72, 1.16] p=0.454

  TCGA (PFS de PanCancer Atlas, descriptivo):
  TCGA sin ajustar             PFS   n=460   eventos=49   HR GH- 0.59 [0.31, 1.11] p=0.0988

## H. ERBB2 mRNA para IHC 0 frente a 1+/2+ (TCGA, HER2-neg)
  n = 467 (IHC 0: 61, 1+/2+: 406); AUC = 0.691 [0.617, 0.760]
    mediana ERBB2 IHC 0: 7.741 (n=61)
    mediana ERBB2 IHC 1: 8.316 (n=268)
    mediana ERBB2 IHC 2: 8.659 (n=138)
```
