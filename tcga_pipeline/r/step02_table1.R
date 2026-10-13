# step02_table1.R -- Tabla 1: caracteristicas clinico-patologicas G1-G4
# =====================================================================
# Equivalente en R de step02_table1.py usando gtsummary (Tabla 1
# publicable). Reproduce histologia, receptores, PAM50, molecular y
# estadio por grupo, mas los p-values G1 vs G2.
#
# Ejecutar:   Rscript r/step02_table1.R     (desde la raiz de tcga_pipeline)
#             o  source("r/step02_table1.R") en Positron

.get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", args, value = TRUE)
  if (length(m)) return(dirname(sub("^--file=", "", m[1])))
  if (!is.null(sys.frame(1)$ofile)) return(dirname(sys.frame(1)$ofile))
  if (dir.exists("r")) return("r")
  "."
}
source(file.path(.get_script_dir(), "_common.R"))

.need(c("dplyr", "gtsummary", "gt"))
suppressPackageStartupMessages(library(dplyr))

ds <- load_ds()

cat("\n============================================================\n")
cat("# step02_table1.R: Tabla 1 - caracteristicas clinico-patologicas G1-G4\n")
cat("============================================================\n")

# --- variables derivadas (espejo de step02_table1.py) ----------------------
pam_map <- c(BRCA_LumA = "LumA", BRCA_LumB = "LumB", BRCA_Basal = "Basal-like",
             BRCA_Her2 = "HER2-enriched", BRCA_Normal = "Normal-like")

tb <- ds %>%
  transmute(
    group,
    Histologia = case_when(
      histologic_type == "Infiltrating Lobular Carcinoma" ~ "ILC",
      histologic_type == "Infiltrating Ductal Carcinoma"  ~ "IDC",
      TRUE                                                 ~ "Otras"),
    `ER+`  = er_ihc_status == "Positive",
    `PR+`  = pr_ihc_status == "Positive",
    TNBC   = er_ihc_status == "Negative" & pr_ihc_status == "Negative",
    PAM50  = unname(pam_map[`Subtype`]),
    `ERBB2 mRNA (log2)` = ERBB2_log2,
    `CDH1 mRNA (log2)`  = CDH1_log2,
    FGA    = suppressWarnings(as.numeric(`Fraction Genome Altered`)),
    Estadio = case_when(
      stage_simple %in% c("I", "II")   ~ "I-II",
      stage_simple %in% c("III", "IV") ~ "III-IV",
      TRUE                             ~ NA_character_)
  )

# --- Tabla descriptiva por grupo (G1-G4) -----------------------------------
tab_all <- tbl_summary(
  tb, by = group,
  type = list(c(`ER+`, `PR+`, TNBC) ~ "dichotomous"),
  statistic = list(all_continuous() ~ "{median} ({p25}, {p75})",
                   all_categorical() ~ "{n} ({p}%)"),
  missing = "no") %>%
  add_n() %>%
  modify_header(label ~ "**Variable**") %>%
  modify_caption("**Tabla 1.** Caracteristicas clinico-patologicas y moleculares por grupo (G1-G4)")

print(as_gt(tab_all))

# --- p-values G1 vs G2 (chi2 / Mann-Whitney como en el .py) ----------------
cat("\n-- p-values G1 vs G2 --\n")
tab_p <- tb %>%
  filter(group %in% c("G1", "G2")) %>%
  mutate(group = droplevels(group)) %>%
  tbl_summary(by = group, missing = "no",
              type = list(c(`ER+`, `PR+`, TNBC) ~ "dichotomous")) %>%
  add_p(test = list(all_continuous() ~ "wilcox.test",
                    all_categorical() ~ "chisq.test"))
print(as_gt(tab_p))

# --- guardar a HTML para el paper ------------------------------------------
out_html <- file.path(FIGURES_DIR, "table1_G1G4.html")
if (!dir.exists(FIGURES_DIR)) dir.create(FIGURES_DIR, recursive = TRUE)
gt::gtsave(as_gt(tab_all), out_html)
cat(sprintf("\nTabla 1 -> %s\n", out_html))
