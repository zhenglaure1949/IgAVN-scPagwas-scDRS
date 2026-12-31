user_lib <- "e:/郑桂敏/google/IgAVN/Title1_scPagwas_scDRS/r_lib"
.libPaths(c(user_lib, .Library))
pkgs_needed <- c(
  "SeuratObject", "Seurat", "SOAR", "data.table", "ggsci", "dplyr", "irlba",
  "Matrix", "glmnet", "GenomicRanges", "ggplot2", "ggthemes", "bigreadr",
  "biganalytics", "bigmemory", "bigstatsr", "ggpubr", "ggtext", "reshape2",
  "reshape", "IRanges", "RMTstat", "gridExtra", "Rcpp", "patchwork", "scPagwas"
)
inst <- rownames(installed.packages(lib.loc = c(user_lib, .Library)))
missing <- setdiff(pkgs_needed, inst)
cat("Installed in project r_lib + base R:", length(inst), "\n")
cat("Missing from project r_lib:", paste(missing, collapse = ", "), "\n")
