# Adenda al plan (15-12-2026): número de copias, supervivencia y AUC IHC 0 frente a low

Amplía el plan con tres análisis. Se escribe antes de descargar estos datos y antes de mirar ningún resultado. Se mantienen las definiciones de `PLAN_REANALISIS.md` (grupos, cohortes y PAM50).

## F. Número de copias de ERBB2 (TCGA)

Datos: cBioPortal `brca_tcga_pan_can_atlas_2018`, perfiles GISTIC (discreto −2…2) y log2 del número de copias para ERBB2 (Entrez 2064), en la muestra de tumor primario del paciente.

- F1. Porcentaje con ganancia de bajo nivel (GISTIC = +1) y con amplificación (GISTIC = +2) en GH− frente a GL− (χ²). Mediana de log2CNA (Mann-Whitney).
- F2. Dentro de los HER2-negativos, regresión logística de GH− sobre log2CNA + ER + LumA (48 genes) + ILC.
- F3 (descriptivo). En los HER2-negativos, R² de una regresión lineal de ERBB2 mRNA sobre log2CNA solo, sobre ER + LumA (48) solos y sobre todo junto.

Criterio:
- «La asociación luminal no se explica por el número de copias» si, en F2, LumA y ER mantienen p < 0,05 con log2CNA en el modelo.
- Si log2CNA es significativo, se dice que el número de copias contribuye además.
- Si LumA o ER pierden la significación, se dice que el número de copias explica parte de la asociación luminal.

## G. Pronóstico en SCAN-B

Datos: matrices de serie de GSE202203: supervivencia global (días, evento) e intervalo libre de recaída (días, evento). Covariables: edad, tamaño tumoral, estado ganglionar (NodeNegative / NodePositive), grado NHG, ER, ILC y PAM50 LumA (oficial).

- G1. Cox, HER2-negativos, GH− frente a GL−: sin ajustar y ajustado por edad, tamaño, ganglios y NHG («clínico»).
- G2. Igual que G1 más ER, ILC y LumA («clínico + biológico»).
- G3. Sensibilidad: solo ER+ HER2−, con el modelo G2 sin ER.

Desenlace principal: intervalo libre de recaída. Secundario: supervivencia global. Casos completos en cada modelo; se informa la n.

Criterio: «GH− tiene valor pronóstico propio» solo si en G2 el IC del HR excluye 1. Si G1 es significativo y G2 no, se dice que el pronóstico de GH− refleja su biología luminal. No es respuesta al tratamiento: no se hablará de beneficio de ADC.

TCGA (PFI de PanCancer Atlas): solo descriptivo (Kaplan-Meier y HR sin ajustar), porque el seguimiento es corto.

## H. ¿Separa el ARNm el IHC 0 del HER2-low? (TCGA)

En los HER2-negativos: AUC de ERBB2 mRNA para IHC 0 frente a 1+/2+ (FISH−), con IC por bootstrap (2.000, semilla 20261215). Puramente descriptivo, sin criterio de éxito. Se compara con la concordancia entre patólogos solo en la Discusión y sin afirmar superioridad.
