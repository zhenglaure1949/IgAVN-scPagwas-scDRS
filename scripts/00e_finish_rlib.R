options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
options(BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor")
options(Ncpus = 8)

user_lib <- file.path(getwd(), "IgAVN", "Title1_scPagwas_scDRS", "r_lib")
Sys.setenv(R_LIBS_USER = user_lib)
.libPaths(c(user_lib, .Library))

cran_extra <- c("iterators", "httr2", "lme4", "pbkrtest", "tzdb")
install.packages(cran_extra, lib = user_lib, dependencies = TRUE)

tryCatch(
  BiocManager::install(c("Biobase", "multtest"), lib = user_lib, update = FALSE, ask = FALSE),
  error = function(e) message("Optional Bioc multtest note: ", e$message)
)

# Verify transitive deps again
base_pkgs <- rownames(installed.packages(lib.loc = .Library))
present <- c(list.files(user_lib), base_pkgs)
parse_deps <- function(pkg) {
  dfile <- file.path(user_lib, pkg, "DESCRIPTION")
  if (!file.exists(dfile)) return(character())
  dcf <- read.dcf(dfile)
  fields <- intersect(c("Depends", "Imports", "LinkingTo"), colnames(dcf))
  raw <- paste(dcf[1, fields], collapse = ",")
  items <- trimws(unlist(strsplit(raw, ",")))
  items <- sub("\\s*\\(.*\\)", "", items)
  items[nzchar(items) & items != "R"]
}
req <- unique(unlist(lapply(list.files(user_lib), parse_deps)))
cat("Remaining missing transitive deps:", paste(setdiff(req, present), collapse = ", "), "\n")

suppressPackageStartupMessages(library(scPagwas, lib.loc = user_lib))
cat("SUCCESS: scPagwas 2.0.0 loaded cleanly from isolated project r_lib!\n")
