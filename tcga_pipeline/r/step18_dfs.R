# step18_dfs.R -- Supervivencia libre de enfermedad TCGA (DFI) G1 vs G2
# =====================================================================
# Equivalente en R de step18_dfs.py usando survival + survminer (estandar
# en oncologia). Reproduce: log-rank, Cox univariable HR(G2) y curva KM.
#
# Ejecutar:   Rscript r/step18_dfs.R      (desde la raiz de tcga_pipeline)
#             o  source("r/step18_dfs.R") en Positron

.get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", args, value = TRUE)
  if (length(m)) return(dirname(sub("^--file=", "", m[1])))   # Rscript
  if (!is.null(sys.frame(1)$ofile)) return(dirname(sys.frame(1)$ofile))  # source()
  if (dir.exists("r")) return("r")                            # desde la raiz
  "."
}
source(file.path(.get_script_dir(), "_common.R"))

.need(c("survival", "survminer"))

ds <- load_ds()

cat("\n============================================================\n")
cat("# step18_dfs.R: Supervivencia libre de enfermedad TCGA (DFI) G1 vs G2\n")
cat("============================================================\n")

# --- subconjunto G1/G2 con DFI valido --------------------------------------
sub <- subset(ds, group %in% c("G1", "G2") &
                  !is.na(dfs_months) & !is.na(dfs_event) & dfs_months >= 0)
sub$group <- droplevels(sub$group)
sub$is_G2 <- as.integer(sub$group == "G2")
n_ev <- sum(sub$dfs_event)
cat(sprintf("n=%d (G1=%d, G2=%d); eventos DFI=%d\n",
            nrow(sub), sum(sub$group == "G1"), sum(sub$group == "G2"), n_ev))

surv_obj <- Surv(sub$dfs_months, sub$dfs_event)

# --- log-rank (mismo test que lifelines.logrank_test) ----------------------
lr <- survdiff(surv_obj ~ group, data = sub)
p_lr <- pchisq(lr$chisq, df = length(lr$n) - 1, lower.tail = FALSE)
cat(sprintf("Log-rank G1 vs G2: p=%.3g\n", p_lr))

# --- Cox univariable HR(G2) ------------------------------------------------
cph <- coxph(surv_obj ~ is_G2, data = sub)
sm <- summary(cph)
hr <- sm$coefficients["is_G2", "exp(coef)"]
ci <- sm$conf.int["is_G2", c("lower .95", "upper .95")]
p_cox <- sm$coefficients["is_G2", "Pr(>|z|)"]
cat(sprintf("Cox univariable HR(G2)=%.2f  95%%CI %.2f-%.2f  p=%.3g\n",
            hr, ci[1], ci[2], p_cox))
cat(sprintf("NOTA: solo %d eventos -> infrapotenciado; la senal de supervivencia se\n", n_ev))
cat("      establece en SCAN-B (282 eventos OS, HR=0.64). DFI TCGA es complementario.\n")

# --- new-tumor-event (chi2 direccional) ------------------------------------
rec <- subset(ds, group %in% c("G1", "G2") & !is.na(new_tumor_event))
rec$group <- droplevels(rec$group)
ct <- table(rec$group, rec$new_tumor_event)
if (all(c("YES", "NO") %in% colnames(ct))) {
  p_rec <- chisq.test(ct[, c("NO", "YES")])$p.value
  cat(sprintf("\nNew-tumor-event: G1=%.1f%%  G2=%.1f%%  chi2 p=%.2g (direccional, ns)\n",
              ct["G1", "YES"] / sum(ct["G1", ]) * 100,
              ct["G2", "YES"] / sum(ct["G2", ]) * 100, p_rec))
}

# --- curva Kaplan-Meier ----------------------------------------------------
fit <- survfit(surv_obj ~ group, data = sub)
gg <- ggsurvplot(
  fit, data = sub,
  palette = unname(COL[c("G1", "G2")]),
  conf.int = TRUE, censor = FALSE,
  ylim = c(0.5, 1.0),
  legend.labs = sprintf("%s (n=%d)", levels(sub$group), table(sub$group)),
  legend.title = "", xlab = "Meses", ylab = "Libre de enfermedad",
  title = sprintf("TCGA DFI G1 vs G2\nlog-rank p=%.2g (%d eventos)", p_lr, n_ev),
  ggtheme = theme_classic())

if (!dir.exists(FIGURES_DIR)) dir.create(FIGURES_DIR, recursive = TRUE)
out_pdf <- file.path(FIGURES_DIR, "fig_tcga_dfs_R.pdf")
ggsave(out_pdf, plot = gg$plot, width = 5.2, height = 4.4)
cat(sprintf("\nFigura -> %s\n", out_pdf))
