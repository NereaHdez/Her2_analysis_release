# Capas de la adenda C: salida de analisis_capas.py

```
## C5. Proteína HER2 por RPPA (TCGA PanCancer)
  con RPPA: 481 de 593 (HER2−: 378, HER2+: 103)
  Spearman ARNm–HER2 RPPA todos: rho = 0.636, p = 7.9e-56, n = 481
  Spearman ARNm–HER2 RPPA HER2−: rho = 0.442, p = 1.6e-19, n = 378
  HER2p: mediana GH− 0.788 (n=141) frente a GL− 0.474 (n=237); rb = +0.43, p = 2.6e-12
  HER2pY: mediana GH− -0.092 (n=141) frente a GL− -0.275 (n=237); rb = +0.41, p = 1.7e-11
  dentro de IHC 0: n = 47; proteína ARNm alto 0.605 frente a bajo 0.245; rb = +0.32, p = 6.6e-02
  dentro de IHC 1+: n = 216; proteína ARNm alto 0.779 frente a bajo 0.405; rb = +0.45, p = 8.5e-09
  dentro de IHC 2+/ISH−: n = 115; proteína ARNm alto 0.839 frente a bajo 0.598; rb = +0.33, p = 2.0e-03
  umbral = Q1 de HER2+ = 0.996; HER2− con proteína ≥ umbral: 85 de 378 (22.5 %); HER2+ por debajo: 26 de 103
  AUC del ARNm para la proteína alta en HER2−: 0.718
    sensibilidad Q10 de HER2+ (0.461): 62.2 % de HER2− por encima; AUC 0.720
    sensibilidad Q25 de HER2+ (0.996): 22.5 % de HER2− por encima; AUC 0.718
    sensibilidad Q50 de HER2+ (2.036): 1.3 % de HER2− por encima; AUC 0.951
  número de copias de los HER2− con proteína alta (n=85): -1: 7 %, +0: 48 %, +1: 40 %, +2: 5 %
  en GH−: 35.5 % con proteína alta; en GL−: 14.8 %, p = 5.8e-06
  proteína IHC 1+ frente a IHC 0: mediana 0.603 frente a 0.411; rb = +0.16, p = 0.09; AUC = 0.58
  lobulillares HER2−: proteína ILC 0.557 frente a no ILC 0.621; rb = -0.11, p = 0.18
  OLS proteína ~ ARNm + ILC + ER (HER2−): ERBB2 +0.349 (p=3.8e-23), ILC -0.264 (p=2.2e-04), ER +0.080 (p=2.4e-01); n = 378
  CRITERIO C5 («el ARNm añade información a la IHC»): SE CUMPLE

## C12. Reclasificación al azar de IHC 0 ↔ 1+ (2.000 remuestreos)
  20 %: rb medio +0.41 (IC95 +0.36 a +0.45); P(rb > 0) = 1.000
  30 %: rb medio +0.40 (IC95 +0.35 a +0.46); P(rb > 0) = 1.000
  40 %: rb medio +0.40 (IC95 +0.33 a +0.46); P(rb > 0) = 1.000

## C2. Amplicón 17q12 (GISTIC, TCGA)
grupo    GH+  GH-  GL-
gen                   
ERBB2   70.6  4.5  0.4
GRB7    69.7  4.5  0.4
MIEN1   68.8  4.5  0.4
PGAP3   70.6  4.5  0.4
STARD3  69.7  4.0  0.4
  ganancia +1 (%):
grupo    GH+   GH-   GL-
gen                     
ERBB2   20.2  33.9  13.9
GRB7    20.2  33.9  13.6
MIEN1   21.1  33.9  13.6
PGAP3   20.2  33.9  13.9
STARD3  21.1  33.9  13.9

## C4. Mutaciones (MC3, TCGA)
  HER2− secuenciados: 451 (GL− 277, GH− 174)
          gen  GL-_%  GH-_%        p     q_BH
        ERBB2   1.81   5.17   0.0535   0.0635
         TP53   40.8   14.9 3.17e-09 2.22e-08
       PIK3CA     31   40.8   0.0421   0.0635
         CDH1   9.75   16.1   0.0544   0.0635
        GATA3   7.58   14.9    0.017   0.0396
       MAP3K1   7.94   8.62    0.861    0.861
ERBB2 hotspot  0.361   3.45   0.0148   0.0396
  hotspots de ERBB2 en GH−: I767M, I767M, L755S, L755S, L755S, R678Q

## C11. Sensibilidad: HER2− con IHC 0 o 1+ (sin 2+/ISH−)
  GL− 222, GH− 107
  ILC: GL− 12.6 % frente a GH− 28.0 %, p = 1.0e-03
  ER: GL− 71.6 % frente a GH− 95.3 %, p = 1.4e-06
  LumA_of: GL− 43.9 % frente a GH− 72.2 %, p = 9.0e-06
  LumA_48: GL− 34.2 % frente a GH− 62.6 %, p = 2.1e-06
  TNBC: GL− 27.1 % frente a GH− 3.7 %, p = 1.1e-06

## C6. Proteína HER2 por espectrometría de masas
  TCGA con CPTAC: n = 79 (HER2− 56); Spearman 0.614 (p = 1.8e-09); ARNm alto frente a bajo rb = +0.61, p = 2.7e-06
    solo HER2−: Spearman 0.142 (p = 3.0e-01, n = 56)
  CPTAC 2020: n = 122; Spearman 0.488 (p = 1.2e-08); ARNm alto frente a bajo rb = +0.45, p = 1.5e-05
    estado ERBB2 clínico: {'Negative': 72, nan: 19, 'Positive': 13, 'negative': 10, 'equivocal': 8}
    solo HER2−: Spearman 0.219 (p = 4.8e-02, n = 82)

## C7. METABRIC (microarray)
  n con HER2 y ARNm: 1980; mediana ERBB2 10.526; grupos {'GL-': 990, 'GH-': 743, 'GH+': 247}
  ER_IHC: {'Positve': 1817, 'Negative': 609, nan: 83}; CLAUDIN: {'LumA': 700, nan: 529, 'LumB': 475, 'Her2': 224, 'claudin-low': 218, 'Basal': 209, 'Normal': 148, 'NC': 6}
     variable  GL-_n  GL-_%  GH-_n  GH-_%        p
          ILC    990   7.37    743   8.61    0.392
           ER    966   74.4    731   90.7 2.42e-17
         LumA    986   28.3    741     54 4.98e-27
        Basal    986   16.1    741   3.78 5.74e-16
     ganancia    990   3.43    743   17.6 4.95e-23
amplificación    990  0.505    743   7.81 2.64e-15
  amplificación en GH+: 95.1 %
  deciles ARNm frente a % ILC: rho = 0.491, p = 1.5e-01; % ILC por decil: 4, 9, 6, 6, 9, 11, 8, 9, 10, 7
  modelos (n = 1691): ILC OR 1.07 [[0.75, 1.53]] p = 0.701 → con LumA 1.06 [[0.73, 1.52]] p = 0.771; LumA OR 2.39
  KHB 0.019 [-0.059, 0.095]; proporción 0.26 [-2.13, 2.61] (2000 remuestreos)
  CRITERIO C7 («perfil replicado»: más LumA y ER en GH−): SE CUMPLE
  OS sin ajustar: HR 1.04 [0.91, 1.17] p = 0.590 (n = 1732, eventos 988)
  OS clínico: HR 0.98 [0.86, 1.12] p = 0.783 (n = 1588, eventos 899)
  OS clínico + ER, ILC, LumA: HR 1.04 [0.91, 1.20] p = 0.576 (n = 1563, eventos 885)
    primeros 5 años: HR 0.85 [0.69, 1.06] p = 0.155 (n = 1732, eventos 341) | después de 5 años: HR 1.14 [0.98, 1.33] p = 0.090 (n = 1339, eventos 647)
  RFS sin ajustar: HR 0.91 [0.78, 1.06] p = 0.247 (n = 1729, eventos 672)
  RFS clínico: HR 0.95 [0.81, 1.12] p = 0.577 (n = 1586, eventos 614)
  RFS clínico + ER, ILC, LumA: HR 1.01 [0.85, 1.20] p = 0.923 (n = 1561, eventos 604)
    primeros 5 años: HR 0.86 [0.71, 1.06] p = 0.154 (n = 1730, eventos 393) | después de 5 años: HR 0.99 [0.78, 1.25] p = 0.929 (n = 1212, eventos 279)

## C3 (METABRIC). Metilación RRBS del promotor de ERBB2: n = 1369; mediana β por grupo: GL- 0.008, GH- 0.009, GH+ 0.011
  Spearman β–ARNm en HER2−: rho = 0.026, p = 3.7e-01, n = 1190

## C8. Enfermedad metastásica (MBC Project 2022)
  HER2_POSITIVE: {'NO': 78, 'YES': 39, "DON'T_KNOW": 3}
  HER2− metastásico: ERBB2 frente a ESR1: rho = 0.180, p = 0.116, n = 78
  HER2− metastásico: ERBB2 frente a FOXA1: rho = 0.341, p = 0.002, n = 78
  HER2− metastásico: ERBB2 frente a GATA3: rho = 0.198, p = 0.082, n = 78

## C10. SCAN-B: pronóstico por tratamiento endocrino
  tratamiento endocrino: {1.0: 2189, 0.0: 514, nan: 59}
  RFI con hormonoterapia: HR 0.81 [0.52, 1.26] p = 0.357 (n = 2093, eventos 81)
  RFI sin hormonoterapia: HR 0.69 [0.35, 1.35] p = 0.275 (n = 484, eventos 47)
    interacción GH × hormonoterapia: p = 0.662
  OS con hormonoterapia: HR 0.87 [0.68, 1.09] p = 0.227 (n = 2188, eventos 284)
  OS sin hormonoterapia: HR 0.68 [0.43, 1.07] p = 0.097 (n = 514, eventos 106)
    interacción GH × hormonoterapia: p = 0.339

## C9. FUSCC (Dai et al. 2023, datos fuente)
  tabla clínica: n = 707; columnas: Age, Laterality, HER2_low_status_RE, HER2_low_status_long_RE, Histology, Grade, Ki67_percentage, HR_status, sTILs, iTILs, Stage_pT, Stage_pN, TMB, HRD, ACF, PAM50, FUSCCTNBC_mRNA_Subtype, intClust, TNBC_Lehmann_Subtype, TNBC_Burstein_subtype, TNBC_Quist_subtype, Surgery_breast, Surgery_axilla, Adjuvant_chemotherapy, Taxane_usage, Anthracyclines_usage, Platinum_usage, Capecitabine_usage, Adjuvant_radiotherapy, Adjuvant_endocrine_therapy, Ki67_percentage_cla
  número de copias: estados {'HER2_low': 379, 'HER2_pos': 163, 'HER2_0': 82}
    AUC de número de copias para HER2+ frente al resto: 0.911 (n = 624)
    Spearman con el estado ordenado: 0.266
  ARNm: estados {'HER2_low': 421, 'HER2_pos': 181, 'HER2_0': 88}
    AUC de ARNm para HER2+ frente al resto: 0.917 (n = 690)
    Spearman con el estado ordenado: 0.339
  proteína: estados {'HER2_low': 156, 'HER2_pos': 64, 'HER2_0': 34}
    AUC de proteína para HER2+ frente al resto: 0.915 (n = 254)
    Spearman con el estado ordenado: 0.200
  (las hojas 1b-1d no traen código de paciente: no se pueden unir entre sí)
  HR−, ARNm frente a proteína de ERBB2 (Fig S8a/b unidas por código): rho = 0.696, p = 1.0e-13, n = 86
  HR+, 17q12 por estado HER2: {'Ga': {'HER2_0': 3, 'HER2_low': 91}, 'Others': {'HER2_0': 55, 'HER2_low': 228}}
  PAM50 por estado HER2 (columna PAM50):
HER2_low_status_RE  HER2_0  HER2_low  HER2_positive
PAM50                                              
Basal                   31        58             16
Her2                     4        36            100
LumA                    25       159             18
LumB                    24       141             35
Normal                   4        27             12

## C3 (TCGA). Metilación 450K de ERBB2 (Xena)
  sondas: 51; en el promotor: 16; pacientes con 450K y grupo: 384
  β medio del promotor por grupo: GL- 0.119 (n=190), GH- 0.107 (n=123), GH+ 0.099 (n=65)
  Spearman β del promotor–ARNm en HER2−: rho = -0.333, p = 1.5e-09, n = 313
  sondas con q < 0,05 (GH− frente a GL−): 17 de 50; menos metiladas en GH−: 17; en el promotor: 4
```
