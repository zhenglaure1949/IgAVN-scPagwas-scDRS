base_dir <- "e:/郑桂敏/google/IgAVN/Title1_scPagwas_scDRS"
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
cache_rds <- file.path(base_dir, "data", "processed", "kpmp_pilot_step2_kegg_cache.rds")

cat("=== Loading KPMP Pilot Seurat Object ===\n")
sc_obj <- readRDS(sc_rds)
cat("Dimensions:", nrow(sc_obj), "genes x", ncol(sc_obj), "cells\n")

if (!file.exists(cache_rds)) {
  cat("=== Computing Step 1 & Step 2 (Pathway PCA cache) ===\n")
  t_c0 <- Sys.time()
  pagwas_base <- list()
  pagwas_base <- Single_data_input(
    Pagwas = pagwas_base,
    assay = "RNA",
    Single_data = sc_obj,
    Pathway_list = Genes_by_pathway_kegg,
    min_clustercells = 10
  )
  pagwas_base <- Pathway_pcascore_run(
    Pagwas = pagwas_base,
    Pathway_list = Genes_by_pathway_kegg,
    min.pathway.size = 5,
    max.pathway.size = 300
  )
  saveRDS(pagwas_base, cache_rds)
  cat(sprintf("Saved Step 1+2 cache in %.2f mins (%d pathways, %d cell types)\n",
      as.numeric(difftime(Sys.time(), t_c0, units = "mins")),
      length(pagwas_base$Pathway_list),
      ncol(pagwas_base$pca_cell_df)))
} else {
  cat("=== Loading cached Step 1+2 Pathway PCA object ===\n")
  pagwas_base <- readRDS(cache_rds)
  cat(sprintf("Loaded cache (%d pathways, %d cell types)\n",
      length(pagwas_base$Pathway_list),
      ncol(pagwas_base$pca_cell_df)))
}

args <- commandArgs(trailingOnly = TRUE)
traits <- if (length(args) > 0) {
  args
} else {
  c(
    "D3_ALLERGPURPURA",
    "N14_IGA_NEPHROPATHY",
    "N14_HENOCHSCHONLEIN_NEPHRITIS"
  )
}

for (trait in traits) {
  cat("\n============================================================\n")
  cat("Starting scPagwas2 for trait:", trait, "| Time:", format(Sys.time()), "\n")
  cat("============================================================\n")
  setwd(res_root)
  out_dir_name <- paste0("scpagwas_", trait)
  out_dir_full <- file.path(res_root, out_dir_name)
  if (dir.exists(out_dir_full)) {
    unlink(out_dir_full, recursive = TRUE)
  }

  gwas_file <- file.path(base_dir, "data", "processed", paste0(trait, "_scPagwas_gwas.txt"))
  gwas_df <- data.table::fread(gwas_file, data.table = FALSE)
  cat("Loaded GWAS rows:", nrow(gwas_df), "\n")

  t0 <- Sys.time()
  pagwas_in <- pagwas_base

  tryCatch({
    pagwas_res <- scPagwas_main2(
      Pagwas = pagwas_in,
      gwas_data = gwas_df,
      output.prefix = trait,
      output.dirs = out_dir_name,
      block_annotation = block_annotation,
      Single_data = sc_obj,
      assay = "RNA",
      Pathway_list = pagwas_base$rawPathway_list,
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
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    cat(sprintf("=== FINISHED %s in %.2f mins ===\n", trait, elapsed))

    saveRDS(pagwas_res, file.path(out_dir_full, paste0(trait, "_scPagwas_seurat.rds")))
    if (dir.exists(file.path(out_dir_full, "scPagwas_cache"))) {
      unlink(file.path(out_dir_full, "scPagwas_cache"), recursive = TRUE)
    }

    # Quick summary print
    mp_file <- file.path(out_dir_full, paste0(trait, "_Merged_celltype_pvalue.csv"))
    if (file.exists(mp_file)) {
      mp <- read.csv(mp_file)
      mp <- mp[order(mp$pvalue), ]
      cat("Top 10 cell types by Merged_celltype_pvalue:\n")
      print(head(mp, 10))
    }
    boot_file <- file.path(out_dir_full, paste0(trait, "_celltypes_bootstrap_results.csv"))
    if (file.exists(boot_file)) {
      bt <- read.csv(boot_file)
      bt <- bt[bt$annotation != "Intercept", ]
      bt <- bt[order(bt$bp_value), ]
      cat("Top 10 cell types by Bootstrap bp_value:\n")
      print(head(bt, 10))
    }
    rm(pagwas_res)
  }, error = function(e) {
    cat(sprintf("ERROR in trait %s: %s\n", trait, e$message))
  })

  rm(gwas_df, pagwas_in)
  gc()
}

cat("\n=== ALL THREE TRAITS COMPLETED at", format(Sys.time()), "===\n")
