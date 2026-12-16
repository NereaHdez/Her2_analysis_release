# Adenda 16-12-2026 (c): capas adicionales

Se prueban las capas de una versión anterior del artículo que no están en el reanálisis, y se decide después cuáles entran en el artículo. Se escribe antes de descargar estos datos y de mirar ningún resultado. Se mantienen las definiciones de `PLAN_REANALISIS.md` y de las adendas anteriores: grupos GL−/GH−/GL+/GH+ por la mediana de ERBB2 log2(CPM+1) de cada cohorte analítica, TCGA n = 593 y SCAN-B n = 3.172, PAM50 oficial y de 48 genes.

Capas descartadas de entrada: el clasificador transcriptómico de ILC (SCAN-B GSE202203 trae la histología) y la serie GSE96058 de SCAN-B (usamos GSE202203).

Todas las capas son exploratorias salvo C1, C5 y C7, que tienen criterio. Las comparaciones de proporciones usan χ² (Yates en 2×2) o Fisher si alguna casilla esperada es < 5; las continuas, Mann-Whitney con rango biserial; las correlaciones, Spearman. Bootstrap con semilla 20261215.

## C1. Programa transcriptómico (TCGA y SCAN-B)

- Expresión diferencial con PyDESeq2 sobre conteos crudos (TCGA: recuperados de Xena y redondeados; SCAN-B: RawCounts), genes con ≥ 10 lecturas en total, diseño ~ grupo. Contrastes: GH− frente a GL− (TCGA y SCAN-B) y GH− frente a GH+ (TCGA).
- GSEA preordenada (Hallmark de MSigDB) con el estadístico de Wald, quitando ERBB2 del ranking; 1.000 permutaciones, semilla 0. Sensibilidad: quitar también los genes del amplicón 17q12 (GRB7, STARD3, MIEN1, PGAP3, PNMT, TCAP).
- **Criterio:** «programa estrogénico replicado» si HALLMARK_ESTROGEN_RESPONSE_EARLY tiene NES > 0 y FDR < 0,05 en GH− frente a GL− en TCGA y en SCAN-B.

## C2. Amplicón 17q12 (TCGA)

GISTIC de ERBB2, GRB7, STARD3, MIEN1 y PGAP3 por grupo: % de amplificación (+2) y de ganancia (+1). Descriptivo.

## C3. Metilación del promotor de ERBB2

- TCGA HM450 (cBioPortal): β de ERBB2 por grupo y Spearman con el ARNm en HER2−.
- METABRIC RRBS de promotores: lo mismo con los grupos de C7. Descriptivo.

## C4. Mutaciones (TCGA, MC3)

Frecuencia en GL− y GH− de mutaciones no sinónimas en ERBB2 (y de los hotspots del dominio quinasa L755S, V777L, D769H/Y, L869R, R678Q, I767M, V842I), TP53, PIK3CA, CDH1, GATA3 y MAP3K1; Fisher con corrección BH entre genes. Descriptivo.

## C5. Proteína HER2 por RPPA (TCGA PanCancer)

- Anticuerpos HER2 y HER2_pY1248. Spearman ARNm–proteína en todos y en HER2−; GH− frente a GL−.
- Dentro de cada categoría de IHC (0, 1+, 2+/ISH−): mitad con ARNm alto frente a mitad baja (mediana dentro de la categoría), proteína HER2 por Mann-Whitney y rango biserial.
- Discordancia: % de HER2− con proteína ≥ el primer cuartil de los HER2+; AUC del ARNm para detectarlos; número de copias de esos casos.
- Lobulillares: proteína HER2 en ILC frente a no ILC dentro de los HER2−, y en un modelo lineal de proteína con ARNm, ILC y ER.
- **Criterio:** «el ARNm añade información a la IHC» si, dentro de IHC 1+ y de IHC 2+/ISH−, la mitad con ARNm alto tiene más proteína con p < 0,05 en las dos.

## C6. Proteína por espectrometría de masas (CPTAC)

Muestras de TCGA con proteómica CPTAC (perfil protein_quantification del PanCancer Atlas) y cohorte CPTAC 2020: Spearman ARNm–proteína de ERBB2 y proteína en ARNm alto frente a bajo (mediana de cada cohorte). Descriptivo.

## C7. METABRIC (tercera cohorte, microarray)

- Estado HER2 clínico (`HER2_STATUS`); mediana de ERBB2 (microarray) sobre la cohorte con HER2 conocido. ILC = «Breast Invasive Lobular Carcinoma»; ER por IHC; PAM50/claudin-low de cBioPortal (`CLAUDIN_SUBTYPE`).
- GH− frente a GL−: ILC, ER, Luminal A, Basal, ganancia y amplificación de ERBB2 (CNA); modelos logísticos ILC + ER (± Luminal A) y mediación KHB como en SCAN-B; deciles.
- Pronóstico: Cox de OS y RFS sin ajustar, con clínica (edad, tamaño, ganglios, grado) y con ER, ILC y Luminal A; y separados en los primeros 5 años y después.
- **Criterio:** «perfil replicado» si GH− tiene más Luminal A y más ER-positivos que GL− con p < 0,05. El ILC se informa tal como salga.

## C8. Enfermedad metastásica (MBC Project 2022)

Muestras HER2-negativas con ARN: Spearman de ERBB2 con ESR1, FOXA1 y GATA3. Descriptivo.

## C9. FUSCC (Dai et al. 2023, datos fuente de Nature Communications)

Con las tablas por paciente que se puedan unir: desplazamiento luminal de HER2-0 a HER2-low; ganancia o amplificación de 17q12 en HR+; concordancia ARNm–proteína–número de copias en HR−; AUC del ARNm para amplificación y para IHC positivo. Descriptivo; si las tablas no permiten unir pacientes, se informa así.

## C10. SCAN-B por tratamiento

Cox de GH− frente a GL− (RFI y OS) dentro de tratadas y no tratadas con hormonoterapia, y término de interacción. Descriptivo.

## C11. Sensibilidad con IHC 0 y 1+ solamente (TCGA)

Las comparaciones principales (ILC, ER, Luminal A oficial y de 48 genes, TNBC) quitando los 2+/ISH−. Descriptivo.

## C12. Variabilidad de la IHC entre observadores (TCGA)

Bootstrap (2.000): reclasificar al azar el 20, 30 y 40 % de los IHC 0 y 1+ a la categoría vecina, recalcular la mitad alta y baja de ARNm dentro de la categoría y el rango biserial de la proteína (C5) en 1+ y 2+ juntos. Descriptivo.
