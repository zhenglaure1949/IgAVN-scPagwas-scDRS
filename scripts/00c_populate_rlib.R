options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
options(BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor")
options(Ncpus = 8)

user_lib <- file.path(getwd(), "IgAVN", "Title1_scPagwas_scDRS", "r_lib")
if (!dir.exists(user_lib)) {
  user_lib <- "e:/郑桂敏/google/IgAVN/Title1_scPagwas_scDRS/r_lib"
}
Sys.setenv(R_LIBS_USER = user_lib)
.libPaths(c(user_lib, .Library))
cat("Isolated .libPaths():\n")
print(.libPaths())

missing_cran <- c(
  "remotes", "BiocManager", "Rcpp", "Matrix", "irlba", "data.table", "dplyr",
  "ggplot2", "reshape2", "reshape", "gridExtra", "SeuratObject", "Seurat"
)
# Install only packages not already inside user_lib or .Library
need_cran <- missing_cran[!sapply(missing_cran, function(x) nzchar(system.file(package = x, lib.loc = c(user_lib, .Library))))]
if (length(need_cran) > 0) {
  cat("Installing CRAN packages into project r_lib:", paste(need_cran, collapse = ", "), "\n")
  install.packages(need_cran, lib = user_lib, dependencies = TRUE)
}

if (!("reshape" %in% list.files(user_lib))) {
  tryCatch(
    remotes::install_github("cran/reshape", lib = user_lib, upgrade = "never", dependencies = FALSE),
    error = function(e) message("reshape GitHub fallback: ", e$message)
  )
}

missing_bioc <- c("IRanges", "GenomicRanges")
need_bioc <- missing_bioc[!sapply(missing_bioc, function(x) nzchar(system.file(package = x, lib.loc = c(user_lib, .Library))))]
if (length(need_bioc) > 0) {
  cat("Installing Bioc packages into project r_lib:", paste(need_bioc, collapse = ", "), "\n")
  BiocManager::install(need_bioc, lib = user_lib, update = FALSE, ask = FALSE)
}

cat("\n=== Testing library(scPagwas) strictly from isolated r_lib ===\n")
suppressPackageStartupMessages(library(scPagwas, lib.loc = user_lib))
cat("SUCCESS: scPagwas loaded cleanly from isolated r_lib!\n")
