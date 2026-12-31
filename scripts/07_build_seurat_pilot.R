user_lib <- file.path(getwd(), "IgAVN", "Title1_scPagwas_scDRS", "r_lib")
.libPaths(c(user_lib, .Library))

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
})

base_dir <- file.path(getwd(), "IgAVN", "Title1_scPagwas_scDRS")
tenx_dir <- file.path(base_dir, "data", "processed", "kpmp_pilot_10x")
meta_path <- file.path(base_dir, "data", "processed", "kpmp_pilot_metadata.csv")
out_rds <- file.path(base_dir, "data", "processed", "kpmp_pilot_seurat.rds")

cat("Reading 10x MatrixMarket from:", tenx_dir, "\n")
counts <- Read10X(data.dir = tenx_dir, gene.column = 1)
meta <- read.csv(meta_path, row.names = 1, check.names = FALSE)
meta <- meta[colnames(counts), , drop = FALSE]

# Sanitize subclass.l2 labels so Seurat AggregateExpression never mutates names
meta$celltype_clean <- gsub("[/_ ]+", "-", as.character(meta$subclass.l2))
meta$celltype_l1_clean <- gsub("[/_ ]+", "-", as.character(meta$subclass.l1))

obj <- CreateSeuratObject(counts = counts, meta.data = meta, project = "KPMP_Pilot", min.cells = 10, min.features = 200)
cat("Seurat object dims:", nrow(obj), "genes x", ncol(obj), "cells\n")

obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 30, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:25, verbose = FALSE)

Idents(obj) <- factor(obj$celltype_clean)
agg_test <- colnames(AggregateExpression(obj, assays = "RNA")[["RNA"]])
ident_levels <- levels(Idents(obj))
cat("Ident levels count:", length(ident_levels), "| AggregateExpression cols count:", length(agg_test), "\n")
cat("Exact name match:", all(ident_levels %in% agg_test), "\n")
if (!all(ident_levels %in% agg_test)) {
  cat("Diff:", setdiff(ident_levels, agg_test), "\n")
}

saveRDS(obj, out_rds)
cat("Saved normalized Seurat object ->", out_rds, "\n")
