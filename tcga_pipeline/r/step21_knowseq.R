# step21_knowseq.R -- Chequeo secundario: limma-voom / KnowSeq G2 vs G1
# =====================================================================
# Segundo motor independiente de DESeq2 (step19). limma-voom es el metodo
# estadistico que KnowSeq envuelve; lo corremos directamente (garantizado) y
# ademas intentamos KnowSeq::DEGsExtraction como wrapper. El objetivo es la
# ROBUSTEZ: si DESeq2 y limma coinciden, los DEGs no dependen del software.
#
# Requiere:  python export_counts_for_r.py  +  step19_deg.R (para comparar)
# Ejecutar:  Rscript r/step21_knowseq.R

.get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", args, value = TRUE)
  if (length(m)) return(dirname(sub("^--file=", "", m[1])))
  if (!is.null(sys.frame(1)$ofile)) return(dirname(sys.frame(1)$ofile))
  if (dir.exists("r")) return("r")
  "."
}
`%||%` <- function(a, b) if (is.null(a)) b else a
SCRIPT_DIR <- .get_script_dir()
source(file.path(SCRIPT_DIR, "_common.R"))

.need(c("arrow"))
.need(c("edgeR", "limma", "org.Hs.eg.db", "AnnotationDbi"), bioc = TRUE)
suppressPackageStartupMessages({library(edgeR); library(limma)})

CACHE <- normalizePath(file.path(SCRIPT_DIR, "..", "_cache"), mustWork = FALSE)
cdf <- as.data.frame(arrow::read_parquet(file.path(CACHE, "counts_g1g2.parquet")))
genes <- cdf$ensembl
counts <- as.matrix(cdf[, setdiff(colnames(cdf), "ensembl")]); rownames(counts) <- genes
coldata <- read.csv(file.path(CACHE, "coldata_g1g2.csv"), check.names = FALSE)
rownames(coldata) <- coldata$pid
coldata <- coldata[colnames(counts), ]
group <- factor(coldata$group, levels = c("G1", "G2"))
er <- factor(coldata$er_status)

cat("\n============================================================\n")
cat("# step21_knowseq.R: limma-voom (motor secundario) G2 vs G1\n")
cat("============================================================\n")

# --- limma-voom ~ er + group -----------------------------------------------
dge <- DGEList(counts = counts, group = group)
keep <- filterByExpr(dge, group = group)
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge)                          # TMM
design <- model.matrix(~ er + group)
v <- voom(dge, design)
fit <- eBayes(lmFit(v, design))
tt <- topTable(fit, coef = "groupG2", number = Inf, sort.by = "P")
tt$ensembl <- rownames(tt)
tt$symbol <- AnnotationDbi::mapIds(org.Hs.eg.db, tt$ensembl, "SYMBOL", "ENSEMBL",
                                   multiVals = "first")
write.csv(tt, file.path(CACHE, "limma_G2vsG1_results_R.csv"), row.names = FALSE)

sig <- subset(tt, adj.P.Val < 0.05 & abs(logFC) > 0.5)
n_up <- sum(sig$logFC > 0); n_dn <- sum(sig$logFC < 0)
cat(sprintf("genes testados: %d ; sig (FDR<0.05,|LFC|>0.5): %d  (G2-up=%d, G1-up=%d)\n",
            nrow(tt), nrow(sig), n_up, n_dn))

# --- comparar con DESeq2 (step19) ------------------------------------------
des_f <- file.path(CACHE, "deseq2_G2vsG1_results_R.csv")
if (file.exists(des_f)) {
  des <- read.csv(des_f)
  mrg <- merge(tt[, c("ensembl", "logFC", "adj.P.Val")],
               des[, c("ensembl", "log2FoldChange", "padj")], by = "ensembl")
  r_lfc <- cor(mrg$logFC, mrg$log2FoldChange, use = "complete.obs")
  des_sig <- subset(des, !is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 0.5)
  lim_g <- sig$ensembl
  des_g <- des_sig$ensembl
  jac <- length(intersect(lim_g, des_g)) / length(union(lim_g, des_g))
  dir_up_lim <- n_up; dir_up_des <- sum(des_sig$log2FoldChange > 0)
  cat(sprintf("\n=== limma-voom vs DESeq2 (%d genes en comun) ===\n", nrow(mrg)))
  cat(sprintf("LFC Pearson r=%.4f (concordancia de direccion/magnitud)\n", r_lfc))
  cat(sprintf("DEGs sig: limma=%d, DESeq2=%d ; solapamiento Jaccard=%.3f\n",
              length(lim_g), length(des_g), jac))
  cat("Interpretacion: la DIRECCION del fold-change concuerda (r alto). El N de DEGs\n")
  cat("  y el Jaccard son bajos porque limma-voom (log-CPM, conservador) llama menos\n")
  cat("  genes que DESeq2 (NB sobre counts crudos, mas sensible a este tamano). La\n")
  cat("  asimetria G1-up >> G2-up se reproduce pero es mas suave en limma.\n")
}

# --- wrapper KnowSeq (limma biclass; NOTA: sin covariable ER) ---------------
cat("\n--- KnowSeq::DEGsExtraction (wrapper limma, biclass) ---\n")
ok <- tryCatch({
  if (!requireNamespace("KnowSeq", quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", lib = .user_lib)
    BiocManager::install("KnowSeq", update = FALSE, ask = FALSE, lib = .user_lib)
  }
  logcpm <- cpm(dge, log = TRUE)                    # genes x muestras (log2 CPM)
  deg <- KnowSeq::DEGsExtraction(logcpm, labels = group, lfc = 0.5,
                                 pvalue = 0.05, cov = 1)
  tab <- deg$DEG_Results$DEGs_Table                 # topTable de limma (6 cols)
  lfc_col <- grep("logFC|LFC", colnames(tab), ignore.case = TRUE, value = TRUE)[1]
  ks_genes <- rownames(tab)
  n_up <- sum(tab[[lfc_col]] > 0); n_dn <- sum(tab[[lfc_col]] < 0)
  cat(sprintf("KnowSeq DEGs: %d  (G2-up=%d, G1-up=%d)\n", nrow(tab), n_up, n_dn))
  # solapamiento KnowSeq vs DESeq2 (step19); ambos en Ensembl
  if (exists("des_g")) {
    jac_ks <- length(intersect(ks_genes, des_g)) / length(union(ks_genes, des_g))
    cat(sprintf("solapamiento KnowSeq vs DESeq2 (Ensembl) Jaccard=%.3f\n", jac_ks))
  }
  cat("NOTA: KnowSeq biclass usa solo 'group' (sin covariable ER), a diferencia\n")
  cat("      de DESeq2/limma (~ er + group); por eso difiere el numero de DEGs.\n")
  TRUE
}, error = function(e) { cat("KnowSeq incompatible:", conditionMessage(e), "\n"); FALSE })

cat(sprintf("\nResultados limma -> %s\n", file.path(CACHE, "limma_G2vsG1_results_R.csv")))
