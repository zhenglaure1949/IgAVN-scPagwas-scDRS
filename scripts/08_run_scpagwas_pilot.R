args <- commandArgs(trailingOnly = TRUE)
trait <- ifelse(length(args) >= 1, args[1], "D3_ALLERGPURPURA")

base_dir <- normalizePath(file.path(getwd(), "IgAVN", "Title1_scPagwas_scDRS"), winslash = "/")
user_lib <- file.path(base_dir, "r_lib")
.libPaths(c(user_lib, .Library))
Sys.setenv(R_LIBS_USER = user_lib)

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(Matrix)
  library(scPagwas)
})

source(file.path(base_dir, "scripts", "08b_scpagwas_fast_patch.R"))
apply_scpagwas_patches()

data(block_annotation, package = "scPagwas")
data(Genes_by_pathway_kegg, package = "scPagwas")
data(chrom_ld, package = "scPagwas")

res_root <- file.path(base_dir, "results")
dir.create(res_root, recursive = TRUE, showWarnings = FALSE)
setwd(res_root)

sc_rds <- file.path(base_dir, "data", "processed", "kpmp_pilot_seurat.rds")
gwas_file <- file.path(base_dir, "data", "processed", paste0(trait, "_scPagwas_gwas.txt"))

cat("=== Starting scPagwas2 for trait:", trait, "===\n")
cat("Start time:", format(Sys.time()), "\n")

cat("Loading Seurat object...\n")
sc_obj <- readRDS(sc_rds)
cat("Loaded Seurat object:", nrow(sc_obj), "genes x", ncol(sc_obj), "cells\n")

cat("Loading GWAS data with data.table::fread...\n")
gwas_df <- data.table::fread(gwas_file, data.table = FALSE)
cat("Loaded GWAS rows:", nrow(gwas_df), "\n")

out_dir_name <- paste0("scpagwas_", trait)
t0 <- Sys.time()

pagwas_res <- scPagwas_main2(
  Pagwas = NULL,
  gwas_data = gwas_df,
  output.prefix = trait,
  output.dirs = out_dir_name,
  block_annotation = block_annotation,
  Single_data = sc_obj,
  assay = "RNA",
  Pathway_list = Genes_by_pathway_kegg,
  chrom_ld = chrom_ld,
  run_split = FALSE,
  n.cores = 1,
  marg = 10000,
  maf_filter = 0.01,
  min_clustercells = 10,
  min.pathway.size = 5,
  max.pathway.size = 300,
  iters_celltype = 200,
  iters_singlecell = 100,
  n_topgenes = 1000,
  singlecell = TRUE,
  celltype = TRUE,
  seurat_return = TRUE,
  remove_outlier = TRUE
)

elapsed <- difftime(Sys.time(), t0, units = "mins")
cat(sprintf("=== FINISHED %s in %.2f mins ===\n", trait, as.numeric(elapsed)))

saveRDS(pagwas_res, file.path(res_root, out_dir_name, paste0(trait, "_scPagwas_seurat.rds")))
cat("Saved output Seurat object and CSVs in:", file.path(res_root, out_dir_name), "\n")
