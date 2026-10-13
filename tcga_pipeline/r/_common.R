# _common.R -- carga compartida para los pasos en R
# ==================================================
# Lee el dataset analitico exportado por Python (export_for_r.py).
# common.py (Python) sigue siendo la unica fuente de la clasificacion G1-G4;
# aqui solo consumimos ds.csv. NO reconstruir grupos en R.

# --- localizar ds.csv relativo a este script -------------------------------
.this_dir <- tryCatch(
  dirname(sys.frame(1)$ofile),                 # cuando se hace source()
  error = function(e) getwd())
if (is.null(.this_dir) || !nzchar(.this_dir)) .this_dir <- getwd()

CACHE_CSV <- normalizePath(file.path(.this_dir, "..", "_cache", "ds.csv"),
                           mustWork = FALSE)

# --- paleta de publicacion (espejo de COL en common.py) --------------------
COL <- c(G1 = "#4393C3", G2 = "#D6604D", G3 = "#92C5DE", G4 = "#B2182B",
         ILC = "#7B2D8B", IDC = "#888888")

FIGURES_DIR <- normalizePath(file.path(.this_dir, "..", "..",
                                       "her2_lnbi_paper", "figures"),
                             mustWork = FALSE)

# --- librería de usuario escribible (la del sistema suele ser read-only) ----
.user_lib <- Sys.getenv("R_LIBS_USER")
if (!nzchar(.user_lib))
  .user_lib <- file.path(path.expand("~"), "R",
                         paste0("win-library-", getRversion()[, 1:2]))
if (!dir.exists(.user_lib)) dir.create(.user_lib, recursive = TRUE)
.libPaths(c(.user_lib, .libPaths()))
if (is.null(getOption("repos")) || getOption("repos")["CRAN"] == "@CRAN@")
  options(repos = c(CRAN = "https://cloud.r-project.org"))

# --- instalar si falta + cargar --------------------------------------------
.need <- function(pkgs, bioc = FALSE) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) {
    message("[_common.R] instalando: ", paste(miss, collapse = ", "),
            " -> ", .user_lib)
    if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager", lib = .user_lib)
      BiocManager::install(miss, update = FALSE, ask = FALSE, lib = .user_lib)
    } else {
      install.packages(miss, lib = .user_lib)
    }
  }
  invisible(lapply(pkgs, library, character.only = TRUE))
}

load_ds <- function() {
  .need("readr")
  if (!file.exists(CACHE_CSV))
    stop("No existe ", CACHE_CSV,
         "\n  -> ejecuta primero:  python export_for_r.py", call. = FALSE)
  ds <- readr::read_csv(CACHE_CSV, show_col_types = FALSE,
                        name_repair = "minimal")
  ds$group <- factor(ds$group, levels = c("G1", "G2", "G3", "G4"))
  message(sprintf("[_common.R] ds cargado: n=%d, %d columnas",
                  nrow(ds), ncol(ds)))
  ds
}
