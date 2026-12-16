# Reanálisis ERBB2: plan fijado antes de ver resultados (15-12-2026)

Objetivo: rehacer todo el análisis con datos públicos, corregir los problemas de la versión anterior y añadir una validación externa. No se cambia ninguna definición después de ver los resultados; si algo se cambia, se anota en `ADENDA_*.md` con la razón.

## Datos

- **TCGA-BRCA:** conteos STAR del GDC (tumor primario, open access; los mismos datos que el artículo) y clínica de cBioPortal `brca_tcga`: `HER2_IHC_SCORE`, `HER2_FISH_STATUS`, `ER/PR_STATUS_BY_IHC`, `HISTOLOGICAL_DIAGNOSIS`. PAM50 oficial: `SUBTYPE` de `brca_tcga_pan_can_atlas_2018`.
- **SCAN-B (GSE202203, validación externa):** RawCounts de 3.207 tumores; clínica de las matrices de serie: `her2 status` (anatomía patológica, 0/1), `histopathological type`, `er status`, `pam50 subtype`.
- **Centroides PAM50:** `genefu::pam50.robust` (Parker 2009; Spearman, escalado robusto q = 0,05) en `datos/pam50_centroides.csv`.

## Definiciones (las del artículo)

- Expresión: log2(CPM + 1) a partir de conteos crudos, normalizando por tamaño de librería sobre todos los genes. Una muestra por paciente: la primera muestra de tumor primario por orden alfabético del código (01A antes que 01B).
- HER2 por IHC en TCGA: negativo = 0, 1+ o 2+ con FISH negativa; positivo = 3+ o 2+ con FISH positiva. Se excluyen los casos sin puntuación y los 2+ sin FISH o con FISH dudosa.
- Grupos: GL−, GH−, GL+ y GH+, cortando por la mediana de ERBB2 de toda la cohorte analítica (incluye HER2+), como en el artículo.
- ILC = «Infiltrating Lobular Carcinoma» (en SCAN-B, «Lobular»). ER+ por IHC. TNBC = ER−, PR− y HER2− por IHC.

## Análisis

**A. Reproducción.** Tamaños de grupo, tabla clínica, regresiones de los modelos 1 y 2, Kruskal-Wallis y Spearman por deciles. Criterio: se considera reproducido si los tamaños de grupo quedan a ±3 % de los del artículo y los porcentajes clave (ILC, ER+, LumA, TNBC en GH− y GL−) a ±2 puntos. Si no, se documenta la diferencia y el artículo pasa a usar las cifras reanalizadas.

**B. Circularidad de PAM50.** El subtipo se asigna con los 50 genes y con 48 (sin ERBB2 ni GRB7), por centroide más cercano (implementación de genefu, «robust»). Se informa:
- la concordancia con el PAM50 oficial y entre la asignación de 50 y la de 48 genes;
- la comparación de LumA entre GH− y GL− y el modelo 2 con el subtipo de 48 genes.

Criterio: el hallazgo de LumA se mantiene si, con el subtipo de 48 genes, LumA es mayor en GH− que en GL− con p < 0,05 (χ²).

**C. Mediación formal.**
- Método KHB: diferencia del log-OR de ILC entre el modelo 1 y el modelo 2.
- Efecto indirecto por producto de coeficientes.
- IC al 95 % por bootstrap percentil con 2.000 remuestreos y semilla 20261215.

Criterio: «mediado» solo si el IC del efecto indirecto excluye el 0. Si no, «atenuado». Se hace con el PAM50 oficial y con el de 48 genes.

**D. Validación externa en SCAN-B.** Mismas definiciones: HER2 clínico negativo frente a positivo, y mediana de ERBB2 log2(CPM + 1) en toda la cohorte con HER2 conocido. Se compara GH− frente a GL− en ILC, ER+ y LumA (PAM50 de SCAN-B y PAM50 propio de 48 genes) y se repite el modelo 1/2 (con ER e ILC; sin puntuación de IHC, que SCAN-B no trae).

Criterio: replica si ILC y LumA son mayores en GH− con p < 0,05 y en la misma dirección. Una diferencia no significativa en la misma dirección cuenta como «no replicado».

**E. Sensibilidad al umbral.** Percentiles 25, 33, 50, 67 y 75. Corregir el texto para que diga qué distribución se usa (la de los HER2-negativos o la de toda la cohorte); se calculan ambas.

## Qué cambia en el artículo según el resultado

- A, B y D pasan: se mantiene la tesis y se añade «validado en SCAN-B».
- B falla: se retira «LumA» como hallazgo independiente y queda como asociación ligada a la definición de PAM50.
- D falla: se presenta como un hallazgo de TCGA no replicado, y se valora si se mantiene en el artículo.
