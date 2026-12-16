# Adenda 15-12-2026 (b): dos correcciones de datos

No cambian ningún análisis ni criterio del plan; corrigen cómo se lee el estado HER2.

1. **SCAN-B, estado HER2.** En GEO (GSE202203), el campo `her2 status` vale NA en 393 de los 411 tumores que `clinical groups` marca como HER2-positivos (ERpHER2p, ERnHER2p). El plan pedía «HER2 clínico negativo frente a positivo»; leerlo solo de `her2 status` dejaba 18 HER2-positivos y una mediana calculada casi solo con HER2-negativos, distinta de la definición del plan («mediana de toda la cohorte con HER2 conocido»). Desde ahora: HER2 del grupo clínico y, si falta, de `her2 status`; se excluyen los 32 sin dato y los 3 con los dos campos en contradicción.
2. **TCGA, IHC y FISH discordantes.** El plan definía HER2-negativo como «0, 1+ o 2+ con FISH negativa», lo que dejaba como negativos 3 tumores con IHC 1+ y FISH positiva. Según ASCO/CAP, una ISH positiva da HER2-positivo, pero dos de ellos tienen un ARNm de ERBB2 muy bajo (6,55 y 7,27 log2(CPM+1)), poco compatible con amplificación. Se tratan como los 2+ sin FISH concluyente: se excluyen como discordantes.
