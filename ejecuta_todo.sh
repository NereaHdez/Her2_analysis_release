#!/usr/bin/env bash
# Reproduce todo el análisis desde cero: descarga, preparación, análisis, tabla, figuras y verificación.
# Uso: PYTHON=<python del entorno de requirements.txt> PYTHON_CAPAS=<python del de requirements_capas.txt> bash ejecuta_todo.sh
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python}
PYC=${PYTHON_CAPAS:-$PY}
S=reanalisis/scripts

# 0-1. Datos de partida (TCGA-BRCA, SCAN-B, PAM50)
bash $S/00_descarga_datos.sh
$PY $S/01_prepara_datos.py
$PY $S/construye_tcga_xena.py

# 2-3. Plan y adendas a y b: grupos, PAM50 sin ERBB2/GRB7, mediación, SCAN-B, sensibilidad, número de copias, pronóstico, AUC
$PY $S/analisis.py
$PY $S/analisis2.py
$PY $S/datos_figuras.py
$PY $S/tabla1.py

# 4. Adenda c: capas nuevas (METABRIC, metilación, mutaciones, proteína, CPTAC, MBC, FUSCC, DESeq2 y GSEA)
bash $S/02_descarga_capas.sh
$PYC $S/descarga_metilacion.py
$PY $S/analisis_capas.py
$PYC $S/analisis_deseq_gsea.py

# 5. Adenda d: descomposición de la varianza (D1) y predicción de la proteína HER2 (D2), con la comprobación en CPTAC
$PYC $S/analisis_varianza_prediccion.py
$PYC $S/d2_cptac_externo.py

# 6. Figuras: Figs. 1-4 y S2 (versión 5); S1 y S3 son figS1_diseno y fig4_diseno
for f in fig1_v5 fig2_v5 fig3_v5 fig4_v5 figS1_diseno fig4_diseno; do (cd figuras && $PY $f.py); done
(cd figuras && $PYC figS2_metilacion_v5.py)

# 7. Verificación independiente (plan y adendas a-b; capas de las adendas c-d)
$PY verificacion/verifica_independiente.py
$PY verificacion/verifica_independiente_capas.py
