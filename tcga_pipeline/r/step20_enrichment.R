# step20_enrichment.R -- Enriquecimiento desde el DEG G2 vs G1
# ============================================================
# Dos enfoques complementarios sobre el resultado de step19_deg.R:
#   1. GSEA ranked (fgsea + MSigDB Hallmark): usa TODO el ranking, sin cutoff
#      arbitrario -> robusto frente a la asimetria up/down.
#   2. ORA (clusterProfiler: KEGG, Reactome): sobre los genes significativos,
#      por separado G2-up y G1-up, para tablas de vias del paper.
#
# Requiere:  haber corrido step19_deg.R (genera _cache/deseq2_G2vsG1_results_R.csv)
# Ejecutar:  Rscript r/step20_enrichment.R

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

.need(c("ggplot2"))
.need(c("fgsea", "msigdbr", "clusterProfiler", "ReactomePA",
        "org.Hs.eg.db", "AnnotationDbi", "enrichplot"), bioc = TRUE)
suppressPackageStartupMessages({
  library(fgsea); library(clusterProfiler); library(org.Hs.eg.db); library(ggplot2)
})

CACHE <- normalizePath(file.path(SCRIPT_DIR, "..", "_cache"), mustWork = FALSE)
res_f <- file.path(CACHE, "deseq2_G2vsG1_results_R.csv")
if (!file.exists(res_f))
  stop("Falta ", res_f, "\n  -> ejecuta antes:  Rscript r/step19_deg.R", call. = FALSE)

cat("\n============================================================\n")
cat("# step20_enrichment.R: GSEA (fgsea) + ORA (clusterProfiler) G2 vs G1\n")
cat("============================================================\n")

res <- read.csv(res_f)
res <- res[!is.na(res$padj) & !is.na(res$log2FoldChange) & !is.na(res$symbol), ]

# =========================================================================
# 1. GSEA ranked con MSigDB Hallmark
# =========================================================================
# Ranking = sign(LFC) * -log10(p)  (estadistico continuo, sin cutoff)
res$rankstat <- sign(res$log2FoldChange) * -log10(pmax(res$pvalue, 1e-300))
res <- res[order(-res$rankstat), ]
res <- res[!duplicated(res$symbol), ]
ranks <- setNames(res$rankstat, res$symbol)

h <- msigdbr(species = "Homo sapiens", category = "H")
pathways <- split(h$gene_symbol, h$gs_name)

set.seed(1)
fg <- fgsea(pathways = pathways, stats = ranks, minSize = 10, maxSize = 500)
fg <- fg[order(fg$padj), ]
cat("\n=== GSEA Hallmark (top 15 por padj) ===\n")
print(as.data.frame(fg[1:15, c("pathway", "NES", "padj", "size")]), row.names = FALSE)

fg_out <- file.path(CACHE, "gsea_hallmark_G2vsG1_R.csv")
write.csv(as.data.frame(fg[, c("pathway", "NES", "pval", "padj", "size")]),
          fg_out, row.names = FALSE)

# barplot NES de los significativos
fg_sig <- as.data.frame(fg[fg$padj < 0.05, ])
if (nrow(fg_sig)) {
  fg_sig$pathway <- gsub("HALLMARK_", "", fg_sig$pathway)
  fg_sig <- fg_sig[order(fg_sig$NES), ]
  fg_sig$pathway <- factor(fg_sig$pathway, levels = fg_sig$pathway)
  gg <- ggplot(fg_sig, aes(NES, pathway, fill = NES > 0)) +
    geom_col() +
    scale_fill_manual(values = c("FALSE" = unname(COL["G1"]),
                                 "TRUE" = unname(COL["G2"])),
                      labels = c("G1-enriquecido", "G2-enriquecido"), name = NULL) +
    labs(x = "NES", y = NULL, title = "GSEA Hallmark — G2 vs G1 (HER2-neg)") +
    theme_classic()
  if (!dir.exists(FIGURES_DIR)) dir.create(FIGURES_DIR, recursive = TRUE)
  ggsave(file.path(FIGURES_DIR, "fig_gsea_hallmark_R.pdf"), gg,
         width = 7, height = max(3, 0.32 * nrow(fg_sig) + 1))
  cat(sprintf("GSEA -> %s  (%d vias sig)\n",
              file.path(FIGURES_DIR, "fig_gsea_hallmark_R.pdf"), nrow(fg_sig)))
}

# =========================================================================
# 2. ORA (clusterProfiler) KEGG + Reactome, G2-up y G1-up por separado
# =========================================================================
sig <- res[res$padj < 0.05 & abs(res$log2FoldChange) > 0.5, ]
to_entrez <- function(symbols) {
  m <- suppressWarnings(bitr(symbols, "SYMBOL", "ENTREZID", org.Hs.eg.db))
  unique(m$ENTREZID)
}
universe_ez <- to_entrez(res$symbol)
g2_ez <- to_entrez(sig$symbol[sig$log2FoldChange > 0])
g1_ez <- to_entrez(sig$symbol[sig$log2FoldChange < 0])
cat(sprintf("\nORA: G2-up=%d genes, G1-up=%d genes (mapeados a Entrez)\n",
            length(g2_ez), length(g1_ez)))

run_ora <- function(ez, tag) {
  if (length(ez) < 5) { cat(sprintf("  [%s] muy pocos genes, omitido\n", tag)); return(NULL) }
  kk <- enrichKEGG(ez, organism = "hsa", universe = universe_ez,
                   pvalueCutoff = 0.1)
  rp <- ReactomePA::enrichPathway(ez, universe = universe_ez,
                                  pvalueCutoff = 0.1, readable = TRUE)
  for (obj in list(KEGG = kk, Reactome = rp)) NULL
  if (!is.null(kk) && nrow(as.data.frame(kk))) {
    cat(sprintf("\n--- KEGG %s (top 6) ---\n", tag))
    print(head(as.data.frame(kk)[, c("Description", "p.adjust", "Count")], 6), row.names = FALSE)
    write.csv(as.data.frame(kk), file.path(CACHE, sprintf("ora_kegg_%s_R.csv", tag)), row.names = FALSE)
  }
  if (!is.null(rp) && nrow(as.data.frame(rp))) {
    cat(sprintf("\n--- Reactome %s (top 6) ---\n", tag))
    print(head(as.data.frame(rp)[, c("Description", "p.adjust", "Count")], 6), row.names = FALSE)
    write.csv(as.data.frame(rp), file.path(CACHE, sprintf("ora_reactome_%s_R.csv", tag)), row.names = FALSE)
  }
}
run_ora(g2_ez, "G2up")
run_ora(g1_ez, "G1up")

cat("\nTablas de enriquecimiento -> _cache/gsea_*.csv, ora_*.csv\n")
