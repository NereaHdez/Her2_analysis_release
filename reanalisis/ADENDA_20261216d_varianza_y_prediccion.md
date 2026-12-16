# Adenda 16-12-2026 (d): qué explica el ARNm de ERBB2 y si el transcriptoma predice la proteína

Se añaden dos análisis tras ver las capas de la adenda C, y se decide después qué entra en el artículo. Se escribe antes de descargar los genes que faltan y de mirar ningún resultado de estos análisis. Ya se conocen los resultados de la adenda C (C1-C12) y el R² de la adenda F3 (número de copias frente a ER + Luminal A), así que estos análisis no son ciegos respecto a ellos. Se mantienen los grupos, las cohortes analíticas (TCGA n = 593, SCAN-B n = 3.172, METABRIC con HER2 conocido) y la semilla 20261215. Todo en tumores HER2-negativos.

## D1. Descomposición de la varianza del ARNm de ERBB2

**Pregunta.** Cuánto de la variación de ERBB2 en los HER2-negativos va con la dosis génica, cuánto con la metilación del promotor y cuánto con el programa luminal, y qué parte comparten.

**Cohorte principal, TCGA** (HER2-negativos con número de copias, metilación 450K y ARN):
- Variable respuesta: ERBB2 log2(CPM+1), la misma de los grupos.
- Bloque número de copias: log2CNA de ERBB2 (continuo).
- Bloque metilación: β medio de las sondas del promotor (TSS −1.500 a +500 pb, definición de C3).
- Bloque luminal: ESR1, FOXA1 y GATA3 en log2(CPM+1), calculados con los conteos de Xena como ERBB2.
- Modelo lineal (OLS) con predictores estandarizados. Para cada bloque se dan:
  - el R² solo;
  - la contribución única (R² completo menos R² sin el bloque);
  - la parte compartida;
  - la descomposición LMG (media de las contribuciones en las 6 órdenes de entrada; suma el R² total).
- IC95 por bootstrap de pacientes (2.000 remuestreos) del R² total, de la LMG y de la contribución única de cada bloque.
- R² por validación cruzada (10 × 5 pliegues) del modelo completo, para dar el valor sin optimismo.
- Coeficientes estandarizados y correlaciones parciales de cada gen luminal con ERBB2 (ajustadas por los otros dos y por el número de copias), para ver si el bloque luminal va por ESR1 o por FOXA1 y GATA3.
- Exploratorio: lo mismo añadiendo, uno a uno, TFAP2C, TFAP2A y PAX2, reguladores descritos del promotor de ERBB2.

**Réplicas:**
- METABRIC con número de copias GISTIC (discreto, como factor), metilación RRBS del promotor y ESR1, FOXA1 y GATA3 (microarray). Se descargan de cBioPortal.
- SCAN-B solo con el bloque luminal (no hay número de copias ni metilación): R² del bloque luminal y correlaciones parciales.

**Criterio:** «el programa luminal explica ERBB2 más allá de la dosis génica» si la contribución única del bloque luminal tiene IC95 por bootstrap por encima de 0 en TCGA y en METABRIC. El resto es descriptivo.

## D2. ¿Predice el transcriptoma la proteína HER2 mejor que ERBB2 solo?

**Pregunta.** En los HER2-negativos de TCGA con RPPA, si un modelo con más genes detecta mejor los tumores con proteína HER2 alta (≥ primer cuartil de los HER2-positivos, definición de C5) que el ARNm de ERBB2 solo.

**Modelos** (regresión logística; los de más de 10 variables con penalización elástica y λ elegido por validación cruzada interna):

| Modelo | Predictores |
|---|---|
| M0 | ERBB2 |
| M1 | amplicón 17q12 (ERBB2, GRB7, STARD3, MIEN1, PGAP3) |
| M2 | M1 + ESR1, FOXA1, GATA3 |
| M3 | transcriptoma: los 5.000 genes más variables en los HER2-negativos (escogidos dentro de cada pliegue de entrenamiento), red elástica con α ∈ {0,1; 0,5; 0,9} y λ por CV interna de 5 pliegues |
| MI | IHC (0, 1+, 2+ como categorías) |
| MI+0 | IHC + ERBB2 |

**Evaluación:**
- Validación cruzada estratificada repetida (10 repeticiones × 5 pliegues, semilla fija), con todo el preprocesado (escalado, selección de genes, λ) dentro de cada pliegue.
- AUC fuera de pliegue por repetición y predicción media fuera de pliegue por paciente.
- ΔAUC de cada modelo frente a M0 (y de MI+0 frente a MI), con IC95 por bootstrap de pacientes sobre la predicción media fuera de pliegue (2.000 remuestreos).
- Calibración (pendiente) y precisión media (AP) como descriptivos.
- Secundario: la misma comparación con la proteína como variable continua (Spearman entre predicción fuera de pliegue y RPPA, modelos lineales equivalentes).

**Comprobación externa** (descriptiva, n pequeña): M0, M1 y M2 ajustados en todo TCGA se aplican a CPTAC 2020, con los genes estandarizados dentro de cada cohorte. Se da el Spearman entre la predicción y la proteína por espectrometría en los HER2-negativos clínicos.

**Criterio:** «el transcriptoma añade información a ERBB2» si algún modelo (M1, M2 o M3) mejora el AUC de M0 en ≥ 0,05 con IC95 por encima de 0. Si no se cumple, se informa que ERBB2 solo basta. «El ARNm añade información a la IHC» si MI+0 mejora a MI con IC95 por encima de 0.

## Lo que no se hace

Ni supervivencia nueva, ni subanálisis de lobulillares, ni ajuste de umbrales a la vista de los resultados.
