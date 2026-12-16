# Adenda D: salida de analisis_varianza_prediccion.py

```
TCGA: 593 pacientes × 59427 genes; ERBB2 recalculado frente al de los grupos: máx. |dif| = 4.77e-07

## D1. Descomposición de la varianza del ARNm de ERBB2 (HER2-negativos)

### TCGA: n = 306; R² total = 0.368 (IC95 0.278-0.489)
  R² por validación cruzada 10×5: 0.321 (rango 0.301-0.335)
  copias     solo 0.197 | único 0.155 (IC95 0.056 a 0.263) | LMG 0.173 (IC95 0.080 a 0.274)
  metilacion solo 0.132 | único 0.014 (IC95 0.000 a 0.051) | LMG 0.071 (IC95 0.034 a 0.122)
  luminal    solo 0.146 | único 0.106 (IC95 0.062 a 0.185) | LMG 0.124 (IC95 0.071 a 0.223)
  compartida entre bloques: 0.092
  coeficientes estandarizados: log2CNA +0.42 (p=5.0e-16), beta_prom -0.14 (p=9.2e-03), ESR1 -0.18 (p=6.5e-02), FOXA1 +0.20 (p=2.5e-02), GATA3 +0.32 (p=3.8e-04)
  correlaciones parciales con ERBB2 (ajustadas por los otros luminales, número de copias y metilación): ESR1 r = -0.106 (p=6.4e-02), FOXA1 r = +0.129 (p=2.4e-02), GATA3 r = +0.203 (p=3.5e-04)
  correlación simple con ERBB2: ESR1 rho = +0.211, FOXA1 rho = +0.317, GATA3 rho = +0.368
  exploratorio, reguladores del promotor añadidos uno a uno al modelo completo:
    + TFAP2C: ΔR² = +0.000; coef. est. +0.00 (p=9.3e-01); rho simple -0.158
    + TFAP2A: ΔR² = +0.011; coef. est. +0.11 (p=2.4e-02); rho simple +0.287
    + PAX2: ΔR² = +0.011; coef. est. +0.11 (p=2.3e-02); rho simple +0.273
  sensibilidad sin el bloque de metilación (todos los HER2− con número de copias):

### TCGA sin metilación: n = 450; R² total = 0.413 (IC95 0.318-0.520)
  R² por validación cruzada 10×5: 0.392 (rango 0.382-0.401)
  copias     solo 0.288 | único 0.263 (IC95 0.140 a 0.396) | LMG 0.276 (IC95 0.163 a 0.396)
  luminal    solo 0.150 | único 0.125 (IC95 0.079 a 0.189) | LMG 0.138 (IC95 0.085 a 0.214)
  compartida entre bloques: 0.025
  coeficientes estandarizados: log2CNA +0.52 (p=1.0e-37), ESR1 -0.08 (p=3.2e-01), FOXA1 +0.14 (p=4.0e-02), GATA3 +0.30 (p=5.3e-05)

  METABRIC GISTIC en HER2−: {-1.0: 344, 0.0: 1161, 1.0: 165, 2.0: 63}

### METABRIC (copias + luminal): n = 1733; R² total = 0.376 (IC95 0.341-0.418)
  R² por validación cruzada 10×5: 0.368 (rango 0.366-0.372)
  copias     solo 0.225 | único 0.166 (IC95 0.133 a 0.202) | LMG 0.196 (IC95 0.163 a 0.231)
  luminal    solo 0.210 | único 0.151 (IC95 0.116 a 0.187) | LMG 0.180 (IC95 0.142 a 0.219)
  compartida entre bloques: 0.059
  coeficientes estandarizados: cna_-1 -0.23 (p=2.4e-28), cna_+1 +0.20 (p=3.8e-24), cna_+2 +0.25 (p=1.7e-36), ESR1 -0.27 (p=2.9e-12), FOXA1 +0.36 (p=1.4e-20), GATA3 +0.27 (p=6.6e-12)

### METABRIC con RRBS: n = 1190; R² total = 0.367 (IC95 0.323-0.416)
  R² por validación cruzada 10×5: 0.357 (rango 0.353-0.360)
  copias     solo 0.252 | único 0.187 (IC95 0.147 a 0.232) | LMG 0.219 (IC95 0.180 a 0.264)
  metilacion solo 0.000 | único 0.001 (IC95 0.000 a 0.004) | LMG 0.001 (IC95 0.000 a 0.004)
  luminal    solo 0.180 | único 0.113 (IC95 0.079 a 0.156) | LMG 0.147 (IC95 0.109 a 0.194)
  compartida entre bloques: 0.066
  coeficientes estandarizados: cna_-1 -0.27 (p=1.3e-26), cna_+1 +0.20 (p=1.4e-17), cna_+2 +0.24 (p=3.5e-23), rrbs -0.03 (p=2.2e-01), ESR1 -0.25 (p=3.9e-08), FOXA1 +0.33 (p=4.9e-13), GATA3 +0.23 (p=1.3e-06)
  correlaciones parciales METABRIC: ESR1 r = -0.167 (p=2.7e-12), FOXA1 r = +0.221 (p=1.3e-20), GATA3 r = +0.164 (p=6.2e-12)
    METABRIC TFAP2C: rho simple con ERBB2 +0.028
    METABRIC TFAP2A: rho simple con ERBB2 +0.391
    METABRIC PAX2: rho simple con ERBB2 +0.152

  SCAN-B: ERBB2 recalculado frente al de los grupos: máx. |dif| = 1.78e-15

### SCAN-B (solo luminal): n = 2762; R² total = 0.189 (IC95 0.157-0.225)
  R² por validación cruzada 10×5: 0.185 (rango 0.183-0.187)
  luminal    solo 0.189 | único 0.189 (IC95 0.157 a 0.225) | LMG 0.189 (IC95 0.157 a 0.225)
  compartida entre bloques: 0.000
  coeficientes estandarizados: ESR1 -0.08 (p=9.4e-03), FOXA1 +0.23 (p=1.3e-11), GATA3 +0.30 (p=1.1e-16)
  correlaciones parciales SCAN-B: ESR1 r = -0.049 (p=9.4e-03), FOXA1 r = +0.128 (p=1.3e-11), GATA3 r = +0.157 (p=1.0e-16)
    SCAN-B TFAP2C: rho simple con ERBB2 +0.082
    SCAN-B TFAP2A: rho simple con ERBB2 +0.334
    SCAN-B PAX2: rho simple con ERBB2 +0.308

  CRITERIO D1 («el programa luminal explica ERBB2 más allá de la dosis génica»): SE CUMPLE (único luminal TCGA 0.106 [0.062, 0.185]; METABRIC 0.151 [0.116, 0.187])

## D2. ¿Predice el transcriptoma la proteína HER2 (RPPA) mejor que ERBB2 solo? (TCGA, HER2-negativos)
  n = 378; proteína alta (≥ 0.996, Q1 de HER2+): 85 (22.5 %)
  genes expresados disponibles para M3: 15602
  M3: genes con coeficiente ≠ 0 por pliegue: mediana 114 (rango 5-4586)
  M0    AUC 0.715 (repeticiones 0.712-0.718); AP 0.489; pendiente 0.97
  M1    AUC 0.745 (repeticiones 0.728-0.753); AP 0.493; pendiente 0.90; ΔAUC frente a M0 +0.029 (IC95 -0.004 a +0.067)
  M2    AUC 0.751 (repeticiones 0.737-0.758); AP 0.504; pendiente 0.85; ΔAUC frente a M0 +0.035 (IC95 -0.006 a +0.081)
  M3    AUC 0.636 (repeticiones 0.592-0.623); AP 0.330; pendiente 0.68; ΔAUC frente a M0 -0.080 (IC95 -0.159 a +0.002)
  MI    AUC 0.484 (repeticiones 0.532-0.571); AP 0.216; pendiente 0.66
  MI+0  AUC 0.704 (repeticiones 0.696-0.714); AP 0.485; pendiente 0.91; ΔAUC frente a MI +0.221 (IC95 +0.146 a +0.292)
  secundario, proteína continua (Spearman entre predicción fuera de pliegue y RPPA):
    M0: rho = 0.438
    M1: rho = 0.500
    M2: rho = 0.505
    MI: rho = 0.055
    MI+0: rho = 0.431
    M3: rho = 0.483
  comprobación externa en CPTAC 2020 (proteína por espectrometría, HER2-negativos clínicos):
    CPTAC HER2−: 82; valores de ARNm de CPTAC transformados a log2(x+1) si no lo están: máx. ERBB2 6.9
    M0: rho con la proteína = 0.219 (p = 0.05, n = 82)
    M1: rho con la proteína = 0.167 (p = 0.21, n = 59)
    M2: rho con la proteína = 0.132 (p = 0.32, n = 58)

  CRITERIO D2 («el transcriptoma añade información a ERBB2»): NO se cumple
  CRITERIO D2b («el ARNm añade información a la IHC»): SE CUMPLE
```
