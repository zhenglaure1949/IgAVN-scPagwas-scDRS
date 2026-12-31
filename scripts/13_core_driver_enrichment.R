base_dir <- "e:/郑桂敏/google/IgAVN/Title1_scPagwas_scDRS"
user_lib <- file.path(base_dir, "r_lib")
.libPaths(c(user_lib, .Library))
Sys.setenv(R_LIBS_USER = user_lib)

suppressPackageStartupMessages({
  library(data.table)
  library(scPagwas)
})

out_dir <- file.path(base_dir, "results", "enrichment")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Load KEGG official titles
kegg_titles <- fread(file.path(base_dir, "data", "raw", "kegg_hsa_pathways.tsv"),
                     sep = "\t", header = FALSE, col.names = c("pathway_id", "raw_title"))
kegg_titles[, pathway_name := sub(" - Homo sapiens \\(human\\)$", "", raw_title)]
kegg_title_map <- setNames(kegg_titles$pathway_name, kegg_titles$pathway_id)

# Load built-in pathway libraries
data(Genes_by_pathway_kegg, genes.by.gobp.pathway, genes.by.reactome.pathway, genes.by.tft.pathway, package = "scPagwas")

# Load scPagwas PCC gene tables & define universe (all 18,636 KPMP genes tested)
traits <- c("D3_ALLERGPURPURA", "N14_HENOCHSCHONLEIN_NEPHRITIS", "N14_IGA_NEPHROPATHY")
pcc_list <- list()
top200_list <- list()
top1000_list <- list()

for (tr in traits) {
  df <- fread(file.path(base_dir, "results", paste0("scpagwas_", tr), paste0(tr, "_gene_PCC.csv")))
  setnames(df, 1, "gene")
  df <- df[order(-weight_pcc, -PCC)]
  pcc_list[[tr]] <- df
  top200_list[[tr]] <- head(df$gene, 200)
  top1000_list[[tr]] <- head(df$gene, 1000)
}
universe <- unique(pcc_list[[1]]$gene)
cat("Gene universe size:", length(universe), "\n")

# Construct comparative biological gene modules
gene_sets <- list(
  IgAV_Top200 = top200_list[["D3_ALLERGPURPURA"]],
  IgAVN_Top200 = top200_list[["N14_HENOCHSCHONLEIN_NEPHRITIS"]],
  IgAN_Top200 = top200_list[["N14_IGA_NEPHROPATHY"]],
  IgAVN_Unique162 = setdiff(top200_list[["N14_HENOCHSCHONLEIN_NEPHRITIS"]],
                            union(top1000_list[["D3_ALLERGPURPURA"]], top1000_list[["N14_IGA_NEPHROPATHY"]])),
  IgAVN_IgAV_Shared70 = intersect(top1000_list[["N14_HENOCHSCHONLEIN_NEPHRITIS"]],
                                  top1000_list[["D3_ALLERGPURPURA"]]),
  IgAVN_IgAN_Shared173 = intersect(top1000_list[["N14_HENOCHSCHONLEIN_NEPHRITIS"]],
                                   top1000_list[["N14_IGA_NEPHROPATHY"]])
)

# Also add ACAT pure GWAS Top200 expressed genes for orthogonal genetic enrichment
for (tr in traits) {
  acat_f <- file.path(base_dir, "data", "processed", "scdrs_genesets", paste0(tr, "_nonMHC_acat_zscores.tsv"))
  acat_df <- fread(acat_f)
  acat_df <- acat_df[GENE %in% universe & is.finite(ZSTAT)][order(-ZSTAT)]
  short_nm <- ifelse(tr == "D3_ALLERGPURPURA", "IgAV", ifelse(tr == "N14_IGA_NEPHROPATHY", "IgAN", "IgAVN"))
  gene_sets[[paste0(short_nm, "_GWAS_ACAT_Top200")]] <- head(acat_df$GENE, 200)
}

for (nm in names(gene_sets)) {
  cat(sprintf("  Gene set %-24s : %d genes\n", nm, length(gene_sets[[nm]])))
}

run_ora <- function(query_genes, pw_list, db_name, univ, min_sz = 5L, max_sz = 500L, title_map = NULL) {
  q <- intersect(unique(query_genes), univ)
  N <- length(univ)
  K_q <- length(q)
  if (K_q == 0) return(data.table())

  # Vectorized preparation across pathway list
  pw_sub <- lapply(pw_list, function(g) intersect(unique(g), univ))
  pw_lens <- lengths(pw_sub)
  keep <- which(pw_lens >= min_sz & pw_lens <= max_sz)
  if (length(keep) == 0) return(data.table())
  pw_sub <- pw_sub[keep]
  pw_ids <- names(pw_sub)
  M_vec <- lengths(pw_sub)

  overlaps <- lapply(pw_sub, function(g) intersect(q, g))
  k_vec <- lengths(overlaps)
  nz <- which(k_vec >= 2L)
  if (length(nz) == 0) return(data.table())

  M_nz <- M_vec[nz]
  k_nz <- k_vec[nz]
  ids_nz <- pw_ids[nz]
  ov_nz <- overlaps[nz]

  pvals <- phyper(k_nz - 1L, M_nz, N - M_nz, K_q, lower.tail = FALSE)
  fold_enr <- (k_nz / K_q) / (M_nz / N)
  padj <- p.adjust(pvals, method = "BH")

  titles <- if (!is.null(title_map)) {
    ifelse(ids_nz %in% names(title_map), unname(title_map[ids_nz]), ids_nz)
  } else {
    ids_nz
  }

  dt <- data.table(
    database = db_name,
    pathway_id = ids_nz,
    pathway_name = titles,
    overlap_k = k_nz,
    query_n = K_q,
    pathway_M = M_nz,
    universe_N = N,
    fold_enrichment = round(fold_enr, 3),
    pvalue = pvals,
    fdr = padj,
    genes = vapply(ov_nz, function(g) paste(sort(g), collapse = ","), character(1))
  )
  dt[order(pvalue)]
}

all_enr <- list()
for (gs_name in names(gene_sets)) {
  cat("Running ORA for:", gs_name, "...\n")
  q_genes <- gene_sets[[gs_name]]
  res_kegg <- run_ora(q_genes, Genes_by_pathway_kegg, "KEGG", universe, title_map = kegg_title_map)
  res_gobp <- run_ora(q_genes, genes.by.gobp.pathway, "GO_BP", universe)
  res_reac <- run_ora(q_genes, genes.by.reactome.pathway, "Reactome", universe)
  res_tft  <- run_ora(q_genes, genes.by.tft.pathway, "TF_Targets", universe)
  comb <- rbindlist(list(res_kegg, res_gobp, res_reac, res_tft), fill = TRUE)
  if (nrow(comb) > 0) {
    comb[, gene_set := gs_name]
    all_enr[[gs_name]] <- comb
  }
}

master_enr <- rbindlist(all_enr, fill = TRUE)
fwrite(master_enr, file.path(out_dir, "all_gene_sets_ora_enrichment.tsv"), sep = "\t")
sig_enr <- master_enr[fdr < 0.05]
fwrite(sig_enr, file.path(out_dir, "significant_fdr05_ora_enrichment.tsv"), sep = "\t")

# Print concise summary of top hits for key gene sets
for (gs in c("IgAV_Top200", "IgAVN_Top200", "IgAN_Top200", "IgAVN_Unique162", "IgAVN_IgAV_Shared70", "IgAVN_IgAN_Shared173")) {
  cat("\n=== Top Enriched Pathways:", gs, "===\n")
  sub <- master_enr[gene_set == gs & fdr < 0.05]
  if (nrow(sub) == 0) sub <- head(master_enr[gene_set == gs], 5)
  for (db in c("KEGG", "GO_BP", "Reactome", "TF_Targets")) {
    dsub <- head(sub[database == db], 4)
    if (nrow(dsub) > 0) {
      for (i in seq_len(nrow(dsub))) {
        cat(sprintf("  [%-10s] %s (%d/%d, FE=%.2f, FDR=%.2e) | %s\n",
            db, dsub$pathway_name[i], dsub$overlap_k[i], dsub$pathway_M[i],
            dsub$fold_enrichment[i], dsub$fdr[i], dsub$genes[i]))
      }
    }
  }
}
cat("\n=== Pathway Enrichment Complete! Total significant rows (FDR<0.05):", nrow(sig_enr), "===\n")
