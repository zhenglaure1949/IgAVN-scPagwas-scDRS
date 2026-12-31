options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
options(BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor")
options(Ncpus = 8)

user_lib <- "e:/郑桂敏/google/IgAVN/Title1_scPagwas_scDRS/r_lib"
dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(user_lib, .libPaths()))
cat("Using R library path:", user_lib, "\n")

cran_pkgs <- c(
  "remotes", "BiocManager", "data.table", "dplyr", "ggplot2", "ggpubr",
  "ggsci", "ggthemes", "ggtext", "Rcpp", "Matrix", "irlba", "glmnet",
  "bigmemory", "bigstatsr", "bigreadr", "biganalytics", "reshape2",
  "reshape", "RMTstat", "gridExtra", "SOAR", "patchwork", "SeuratObject", "Seurat"
)

installed <- rownames(installed.packages())
to_install <- setdiff(cran_pkgs, installed)
if (length(to_install) > 0) {
  cat("Installing CRAN packages:", paste(to_install, collapse = ", "), "\n")
  install.packages(to_install, lib = user_lib, dependencies = TRUE)
}

# Fallback for archived SOAR if not installed from primary CRAN
if (!("SOAR" %in% rownames(installed.packages()))) {
  cat("SOAR missing from primary CRAN, attempting CRAN archive / GitHub mirror...\n")
  tryCatch(
    remotes::install_github("cran/SOAR", lib = user_lib, upgrade = "never"),
    error = function(e) message("SOAR GitHub fallback error: ", e$message)
  )
}
if (!("reshape" %in% rownames(installed.packages()))) {
  tryCatch(
    remotes::install_github("cran/reshape", lib = user_lib, upgrade = "never"),
    error = function(e) message("reshape GitHub fallback error: ", e$message)
  )
}

bioc_pkgs <- c("GenomicRanges", "IRanges", "rhdf5")
installed <- rownames(installed.packages())
bioc_missing <- setdiff(bioc_pkgs, installed)
if (length(bioc_missing) > 0) {
  cat("Installing Bioconductor packages:", paste(bioc_missing, collapse = ", "), "\n")
  BiocManager::install(bioc_missing, lib = user_lib, update = FALSE, ask = FALSE)
}

if (!("scPagwas" %in% rownames(installed.packages()))) {
  cat("Installing scPagwas from GitHub (WMU-SuLab/scPagwas)...\n")
  remotes::install_github("WMU-SuLab/scPagwas", lib = user_lib, upgrade = "never", dependencies = FALSE)
}

cat("\n=== Verification ===\n")
for (p in c("Seurat", "data.table", "GenomicRanges", "scPagwas")) {
  ok <- requireNamespace(p, quietly = TRUE)
  cat(sprintf("%-15s : %s\n", p, ifelse(ok, "OK", "FAILED")))
}
