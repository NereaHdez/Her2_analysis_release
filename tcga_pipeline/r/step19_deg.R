# step19_deg.R -- DEG genome-wide G2 vs G1 con DESeq2 (+cross-check PyDESeq2)
# ==========================================================================
# Contraste central del paper: HER2-neg ERBB2-high (G2) vs low (G1), enriquecido
# en ILC. Modelo ~ er_status + group (ER como covariable, igual que run_pydeseq2.py).
# Cross-valida gen a gen contra el resultado de PyDESeq2 -> zanja la asimetria
# senalada en la revision senior (issue #4).
#
# Requiere:  python export_counts_for_r.py   (genera _cache/counts_g1g2.parquet)
# Ejecutar:  Rscript r/step19_deg.R           (desde la raiz de tcga_pipeline)

.get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", args, value = TRUE)
  if (length(m)) return(dirname(sub("^--file=", "", m[1])))
  if (!is.null(sys.frame(1)$ofile)) return(dirname(sys.frame(1)$ofile))
  if (dir.exists("r")) return("r")
  "."
}
SCRIPT_DIR <- .get_script_dir()
source(file.path(SCRIPT_DIR, "_common.R"))

.need(c("arrow", "ggplot2", "ggrepel"))
.need(c("DESeq2", "apeglm", "org.Hs.eg.db", "AnnotationDbi"), bioc = TRUE)
suppressPackageStartupMessages({library(DESeq2); library(ggplot2)})

CACHE <- normalizePath(file.path(SCRIPT_DIR, "..", "_cache"), mustWork = FALSE)
counts_f <- file.path(CACHE, "counts_g1g2.parquet")
coldata_f <- file.path(CACHE, "coldata_g1g2.csv")
if (!file.exists(counts_f))
  stop("Falta ", counts_f, "\n  -> ejecuta:  python export_counts_for_r.py", call. = FALSE)

cat("\n============================================================\n")
cat("# step19_deg.R: DESeq2 G2 vs G1 (HER2-neg), covariable ER\n")
cat("============================================================\n")

# --- cargar counts (genes x muestras) + coldata ----------------------------
cdf <- as.data.frame(arrow::read_parquet(counts_f))
genes <- cdf$ensembl
counts <- as.matrix(cdf[, setdiff(colnames(cdf), "ensembl")])
mode(counts) <- "integer"
rownames(counts) <- genes
coldata <- read.csv(coldata_f, check.names = FALSE)
rownames(coldata) <- coldata$pid
coldata <- coldata[colnames(counts), , drop = FALSE]          # alinear por pid
coldata$group <- factor(coldata$group, levels = c("G1", "G2"))   # G1 = referencia
coldata$er_status <- factor(coldata$er_status)
cat(sprintf("counts: %d genes x %d muestras (G1=%d, G2=%d)\n",
            nrow(counts), ncol(counts),
            sum(coldata$group == "G1"), sum(coldata$group == "G2")))

# --- DESeq2: ~ er_status + group -------------------------------------------
dds <- DESeqDataSetFromMatrix(counts, coldata, design = ~ er_status + group)
dds <- dds[rowSums(counts(dds)) >= 10, ]            # mismo filtro que Python
cat(sprintf("genes tras filtro (sum>=10): %d\n", nrow(dds)))
dds <- DESeq(dds)
res <- results(dds, contrast = c("group", "G2", "G1"))
res <- lfcShrink(dds, coef = "group_G2_vs_G1", type = "apeglm", res = res)
res_df <- as.data.frame(res)
res_df$ensembl <- rownames(res_df)
res_df <- res_df[order(res_df$padj), ]

# anotar simbolo
res_df$symbol <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = res_df$ensembl,
                                       column = "SYMBOL", keytype = "ENSEMBL",
                                       multiVals = "first")

out_csv <- file.path(CACHE, "deseq2_G2vsG1_results_R.csv")
write.csv(res_df, out_csv, row.names = FALSE)

# --- resumen significativos (padj<0.05, |LFC|>0.5) -------------------------
sig <- subset(res_df, !is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 0.5)
n_up <- sum(sig$log2FoldChange > 0); n_dn <- sum(sig$log2FoldChange < 0)
cat(sprintf("\n=== RESULTADOS (DESeq2 R) ===\n"))
cat(sprintf("genes testados: %d ; significativos: %d\n", nrow(res_df), nrow(sig)))
cat(sprintf("  Up en G2: %d   |   Up en G1: %d\n", n_up, n_dn))

# --- CROSS-CHECK contra PyDESeq2 -------------------------------------------
py_f <- file.path(SCRIPT_DIR, "..", "..", "deseq2_G2vsG1_results.csv")
if (file.exists(py_f)) {
  py <- read.csv(py_f, row.names = 1)
  py$ensembl <- sub("\\..*$", "", rownames(py))            # quitar version .N
  mrg <- merge(res_df[, c("ensembl", "log2FoldChange", "padj")],
               py[, c("ensembl", "log2FoldChange", "padj")],
               by = "ensembl", suffixes = c("_R", "_py"))
  r_lfc <- cor(mrg$log2FoldChange_R, mrg$log2FoldChange_py, use = "complete.obs")
  rho <- cor(mrg$log2FoldChange_R, mrg$log2FoldChange_py, method = "spearman",
             use = "complete.obs")
  py_sig <- subset(py, !is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 0.5)
  cat(sprintf("\n=== CROSS-CHECK vs PyDESeq2 (%d genes en comun) ===\n", nrow(mrg)))
  cat(sprintf("LFC Pearson r=%.4f ; Spearman rho=%.4f\n", r_lfc, rho))
  cat(sprintf("PyDESeq2 sig: up-G2=%d, up-G1=%d  |  DESeq2-R sig: up-G2=%d, up-G1=%d\n",
              sum(py_sig$log2FoldChange > 0), sum(py_sig$log2FoldChange < 0), n_up, n_dn))
  cat("Interpretacion: r alto -> ambos motores coinciden; la (a)simetria es real,\n")
  cat("                no un artefacto de un solo software.\n")
} else {
  cat("\n[aviso] no encontrado deseq2_G2vsG1_results.csv -> se omite cross-check\n")
}

# --- volcano ---------------------------------------------------------------
vp <- res_df[!is.na(res_df$padj) & !is.na(res_df$log2FoldChange), ]
vp$cat <- ifelse(vp$padj < 0.05 & vp$log2FoldChange > 0.5, "G2-up",
          ifelse(vp$padj < 0.05 & vp$log2FoldChange < -0.5, "G1-up", "NS"))
vp$nlp <- -log10(pmax(vp$padj, 1e-300))
lab <- rbind(head(vp[vp$cat == "G2-up", ], 12), head(vp[vp$cat == "G1-up", ], 12))
lab$lab <- ifelse(is.na(lab$symbol), lab$ensembl, lab$symbol)

g <- ggplot(vp, aes(log2FoldChange, nlp, color = cat)) +
  geom_point(size = 0.7, alpha = 0.5) +
  scale_color_manual(values = c("G2-up" = unname(COL["G2"]),
                                "G1-up" = unname(COL["G1"]), "NS" = "grey80"),
                     labels = c(sprintf("G2-up (%d)", n_up),
                                sprintf("G1-up (%d)", n_dn), "NS")) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, color = "grey50", linewidth = 0.4) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = 2, color = "grey50", linewidth = 0.4) +
  ggrepel::geom_text_repel(data = lab, aes(label = lab), size = 2.5,
                           max.overlaps = 30, show.legend = FALSE) +
  labs(x = "log2 Fold Change (G2 vs G1)", y = "-log10(padj)", color = NULL,
       title = "DEG G2 vs G1 (HER2-neg) — DESeq2 R, covariable ER") +
  theme_classic()

if (!dir.exists(FIGURES_DIR)) dir.create(FIGURES_DIR, recursive = TRUE)
out_pdf <- file.path(FIGURES_DIR, "fig_deseq2_volcano_R.pdf")
ggsave(out_pdf, g, width = 7, height = 5.5)
cat(sprintf("\nResultados -> %s\nVolcano   -> %s\n", out_csv, out_pdf))
