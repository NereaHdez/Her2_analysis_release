#!/usr/bin/env bash
# Descarga todos los datos públicos de entrada en reanalisis/datos/.
# Uso: bash reanalisis/scripts/00_descarga_datos.sh
set -euo pipefail
D="$(cd "$(dirname "$0")/.." && pwd)/datos"
mkdir -p "$D/scanb"
cd "$D"

# TCGA-BRCA: conteos STAR (log2(count+1)) del hub GDC de UCSC Xena
curl -sS -L --fail -o TCGA-BRCA.star_counts.tsv.gz https://gdc.xenahubs.net/download/TCGA-BRCA.star_counts.tsv.gz

# Tabla Ensembl -> símbolo (GENCODE v36): cualquier fichero de conteos STAR del GDC la trae
curl -sS -L --fail -o gdc_star_ejemplo.tsv https://api.gdc.cancer.gov/data/ead53b27-6ad9-4b96-b5d4-0d4f06fb2d13

# TCGA-BRCA: clínica de cBioPortal (paciente y muestra; estudio clásico y PanCancer Atlas)
for st in brca_tcga brca_tcga_pan_can_atlas_2018; do
  for t in PATIENT SAMPLE; do
    curl -sS --fail -o "cbio_${st}_${t}.json" \
      "https://www.cbioportal.org/api/studies/${st}/clinical-data?clinicalDataType=${t}&projection=SUMMARY&pageSize=10000000"
  done
done

# TCGA-BRCA: número de copias de ERBB2 (Entrez 2064), GISTIC y log2CNA del PanCancer Atlas
for p in gistic log2CNA; do
  curl -sS --fail -X POST -H 'Content-Type: application/json' \
    -d '{"entrezGeneIds":[2064],"sampleListId":"brca_tcga_pan_can_atlas_2018_all"}' \
    "https://www.cbioportal.org/api/molecular-profiles/brca_tcga_pan_can_atlas_2018_${p}/molecular-data/fetch?projection=SUMMARY" \
    -o "cn_erbb2_${p}.json"
done

# Centroides PAM50 (genefu, pam50.robust)
curl -sS -L --fail -o pam50.robust.rda https://github.com/bhklab/genefu/raw/master/data/pam50.robust.rda

# SCAN-B (GEO GSE202203): conteos crudos y matrices de serie con la clínica
G=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202203
curl -sS -L --fail -o scanb/GSE202203_RawCounts_gene_3207.tsv.gz "$G/suppl/GSE202203_RawCounts_gene_3207.tsv.gz"
for f in GSE202203-GPL11154_series_matrix.txt.gz GSE202203-GPL18573_series_matrix.txt.gz; do
  curl -sS -L --fail -o "scanb/$f" "$G/matrix/$f"
done

md5sum TCGA-BRCA.star_counts.tsv.gz scanb/GSE202203_RawCounts_gene_3207.tsv.gz
echo "Descarga completa en $D"
