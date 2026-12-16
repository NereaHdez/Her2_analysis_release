#!/usr/bin/env bash
# Descarga los datos de las capas de la adenda C (proteína, mutaciones, amplicón, METABRIC, CPTAC, MBC, FUSCC, Hallmark).
# Uso: bash reanalisis/scripts/02_descarga_capas.sh
set -euo pipefail
D="$(cd "$(dirname "$0")/.." && pwd)/datos/capas"
mkdir -p "$D"; cd "$D"
API=https://www.cbioportal.org/api
md() {  # md <perfil> <lista de muestras> <entrez separados por coma> <salida>
  curl -sS --fail -X POST -H 'Content-Type: application/json' \
    -d "{\"entrezGeneIds\":[$3],\"sampleListId\":\"$2\"}" \
    "$API/molecular-profiles/$1/molecular-data/fetch?projection=SUMMARY" -o "$4"
}
clin() {  # clin <estudio> <PATIENT|SAMPLE> <salida>
  curl -sS --fail "$API/studies/$1/clinical-data?clinicalDataType=$2&projection=SUMMARY&pageSize=10000000" -o "$3"
}
T=brca_tcga_pan_can_atlas_2018
# TCGA: proteína (RPPA: HER2 = 2064, HER2_pY1248 = -26; espectrometría CPTAC), amplicón 17q12, mutaciones
md ${T}_rppa ${T}_all 2064,-26 tcga_rppa.json
md ${T}_protein_quantification ${T}_all 2064 tcga_cptac_prot.json
md ${T}_gistic ${T}_all 2064,2886,10948,84299,93210 tcga_amplicon_gistic.json
curl -sS --fail -X POST -H 'Content-Type: application/json' \
  -d "{\"entrezGeneIds\":[2064,7157,5290,999,2625,4214],\"sampleListId\":\"${T}_all\"}" \
  "$API/molecular-profiles/${T}_mutations/mutations/fetch?projection=DETAILED" -o tcga_mutaciones.json
curl -sS --fail "$API/sample-lists/${T}_sequenced/sample-ids" -o tcga_secuenciadas.json
# METABRIC: clínica, ERBB2 (microarray), número de copias y metilación RRBS del promotor
clin brca_metabric PATIENT metabric_PATIENT.json; clin brca_metabric SAMPLE metabric_SAMPLE.json
md brca_metabric_mrna brca_metabric_all 2064 metabric_mrna.json
md brca_metabric_cna brca_metabric_all 2064 metabric_cna.json
md brca_metabric_methylation_promoters_rrbs brca_metabric_all 2064 metabric_rrbs.json
# CPTAC 2020: clínica, ARNm y proteína de ERBB2
clin brca_cptac_2020 PATIENT cptac_PATIENT.json; clin brca_cptac_2020 SAMPLE cptac_SAMPLE.json
md brca_cptac_2020_rna_seq_v2_mrna brca_cptac_2020_all 2064 cptac_mrna.json
md brca_cptac_2020_protein_quantification brca_cptac_2020_all 2064 cptac_prot.json
# MBC Project 2022 (metastásico): clínica y ARNm de ERBB2, ESR1, FOXA1 y GATA3
clin brca_mbcproject_2022 PATIENT mbc_PATIENT.json; clin brca_mbcproject_2022 SAMPLE mbc_SAMPLE.json
md brca_mbcproject_2022_rna_seq_v2_mrna brca_mbcproject_2022_all 2064,2099,3169,2625 mbc_mrna.json
# FUSCC (Dai et al. 2023, Nat Commun 14:5112): datos fuente
curl -sS -L --fail -o fuscc_source_data.xlsx \
  "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-40715-x/MediaObjects/41467_2023_40715_MOESM3_ESM.xlsx"
# Hallmark de MSigDB (versión de Enrichr, 2020)
curl -sS --fail -o hallmark_2020.gmt "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020"
echo "Capas descargadas en $D"
# Adenda D: genes luminales y del amplicón en METABRIC y CPTAC (ESR1 2099, FOXA1 3169, GATA3 2625, GRB7 2886,
# STARD3 10948, MIEN1 84299, PGAP3 93210, TFAP2C 7022, TFAP2A 7020, PAX2 5076)
G=2064,2099,3169,2625,2886,10948,84299,93210,7022,7020,5076
md brca_metabric_mrna brca_metabric_all $G metabric_mrna_d.json
md brca_cptac_2020_rna_seq_v2_mrna brca_cptac_2020_all $G cptac_mrna_d.json
echo "Genes de la adenda D descargados"
