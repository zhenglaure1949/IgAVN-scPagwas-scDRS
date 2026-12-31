p <- file.path(getwd(), "IgAVN", "Title1_scPagwas_scDRS", "r_lib")
.libPaths(c(p, .Library))
base_pkgs <- rownames(installed.packages(lib.loc = .Library))
present <- c(list.files(p), base_pkgs)

parse_deps <- function(pkg) {
  dfile <- file.path(p, pkg, "DESCRIPTION")
  if (!file.exists(dfile)) return(character())
  dcf <- read.dcf(dfile)
  fields <- intersect(c("Depends", "Imports", "LinkingTo"), colnames(dcf))
  raw <- paste(dcf[1, fields], collapse = ",")
  items <- trimws(unlist(strsplit(raw, ",")))
  items <- sub("\\s*\\(.*\\)", "", items)
  items <- items[nzchar(items) & items != "R"]
  items
}

all_pkgs <- list.files(p)
req <- unique(unlist(lapply(all_pkgs, parse_deps)))
missing <- setdiff(req, present)
cat("Missing transitive deps from DESCRIPTION:", paste(missing, collapse = ", "), "\n")
