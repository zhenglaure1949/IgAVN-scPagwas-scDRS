base_dir <- "e:/郑桂敏/google/IgAVN/Title1_scPagwas_scDRS"
user_lib <- file.path(base_dir, "r_lib")
.libPaths(c(user_lib, .Library))
Sys.setenv(R_LIBS_USER = user_lib)

suppressPackageStartupMessages({
  library(data.table)
  library(scPagwas)
})

data(block_annotation, package = "scPagwas")

# Prepare hg38 +/- 10kb autosome gene intervals (MAGMA-standard gene window)
ba <- as.data.table(block_annotation)
ba <- ba[chrom %in% paste0("chr", 1:22) & !is.na(label) & nzchar(label)]
genes_dt <- ba[, .(
  chrom = chrom[1],
  start = max(1L, min(as.integer(start)) - 10000L),
  end   = max(as.integer(end)) + 10000L
), by = label]
setkey(genes_dt, chrom, start, end)
cat("Prepared autosome gene windows (+/-10kb):", nrow(genes_dt), "\n")

out_dir <- file.path(base_dir, "data", "processed", "scdrs_genesets")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

traits <- c("D3_ALLERGPURPURA", "N14_HENOCHSCHONLEIN_NEPHRITIS", "N14_IGA_NEPHROPATHY")

# Aggregated Cauchy Association Test (ACAT; Liu et al., AJHG 2019)
# Valid under arbitrary SNP-SNP LD correlation without gene-length bias
compute_acat_gene_scores <- function(gwas_dt, exclude_mhc = TRUE) {
  dt <- copy(gwas_dt)
  if (exclude_mhc) {
    dt <- dt[!(chrom == "chr6" & pos >= 25000000L & pos <= 34000000L)]
  }
  dt[, z_abs := abs(beta / se)]
  dt <- dt[is.finite(z_abs) & !is.na(rsid)]
  lambda_gc <- median(dt$z_abs^2) / qchisq(0.5, df = 1)

  # Exact two-sided SNP p-values (with numerical stability for ultra-small p)
  dt[, log_p := log(2) + pnorm(z_abs, lower.tail = FALSE, log.p = TRUE)]
  dt[, p_snp := exp(log_p)]
  # Cauchy transform: tan((0.5 - p)*pi); for p < 1e-15 use exact asymptotic 1/(pi * p)
  dt[, cauchy_t := ifelse(p_snp >= 1e-15, tan((0.5 - p_snp) * pi), 1.0 / (pi * p_snp))]

  res_list <- vector("list", 22)
  for (idx in 1:22) {
    ch <- paste0("chr", idx)
    g_ch <- genes_dt[chrom == ch]
    s_ch <- dt[chrom == ch, .(chrom, start = pos, end = pos, z_abs, p_snp, cauchy_t)]
    if (nrow(g_ch) == 0 || nrow(s_ch) == 0) next
    setkey(s_ch, chrom, start, end)
    ov <- foverlaps(s_ch, g_ch, by.x = c("chrom", "start", "end"), by.y = c("chrom", "start", "end"), nomatch = NULL)
    if (nrow(ov) == 0) next

    # Equal-weight ACAT statistic per gene
    agg <- ov[, .(
      N_SNPS = .N,
      MAX_SNP_Z = max(z_abs),
      MIN_SNP_P = min(p_snp),
      T_ACAT = mean(cauchy_t)
    ), by = label]

    agg[, log_p_acat := pcauchy(T_ACAT, lower.tail = FALSE, log.p = TRUE)]
    agg[, P := exp(log_p_acat)]
    agg[, ZSTAT := -qnorm(log_p_acat, log.p = TRUE)]
    agg[is.infinite(ZSTAT), ZSTAT := 38.0]
    res_list[[idx]] <- agg[, .(GENE = label, N_SNPS, MAX_SNP_Z, MIN_SNP_P, T_ACAT, P, ZSTAT)]
  }
  out <- rbindlist(res_list)
  out <- out[order(-ZSTAT)]
  list(table = out, lambda_gc = lambda_gc)
}

for (tr in traits) {
  cat("\n=== Computing ACAT gene-based Z-scores for:", tr, "===\n")
  gf <- file.path(base_dir, "data", "processed", paste0(tr, "_scPagwas_gwas.txt"))
  gwas <- fread(gf)
  if (!grepl("^chr", gwas$chrom[1])) gwas[, chrom := paste0("chr", chrom)]
  gwas[, pos := as.integer(pos)]

  for (mode in c("nonMHC", "fullGenome")) {
    excl <- (mode == "nonMHC")
    res <- compute_acat_gene_scores(gwas, exclude_mhc = excl)
    tb <- res$table
    fwrite(tb, file.path(out_dir, sprintf("%s_%s_acat_zscores.tsv", tr, mode)), sep = "\t")
    med_p <- median(tb$P)
    lam_gene <- median(qchisq(tb$P, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1)
    cat(sprintf("  [%s] SNP lambda_GC=%.4f | Gene lambda=%.4f (med P=%.4f) | genes=%d | P<0.05=%d (%.2f%%)\n",
        mode, res$lambda_gc, lam_gene, med_p, nrow(tb), sum(tb$P < 0.05), 100 * mean(tb$P < 0.05)))
    cat("   Top 10:", paste(sprintf("%s(Z=%.2f,maxSNP=%.2f)", head(tb$GENE, 10), head(tb$ZSTAT, 10), head(tb$MAX_SNP_Z, 10)), collapse = ", "), "\n")
  }
}
cat("\nACAT Gene-based Z-score computation complete!\n")
