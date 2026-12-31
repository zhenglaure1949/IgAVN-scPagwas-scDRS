# High-speed exact compatibility patch for scPagwas 2.0.0 + SeuratObject >= 5.0 + Windows sandbox
apply_scpagwas_patches <- function() {
  ns <- asNamespace("scPagwas")

  assign_scpagwas_fn <- function(fn_name, new_fn) {
    environment(new_fn) <- ns
    unlockBinding(fn_name, ns)
    assign(fn_name, new_fn, envir = ns)
    lockBinding(fn_name, ns)
    if ("package:scPagwas" %in% search()) {
      pkg_env <- as.environment("package:scPagwas")
      if (exists(fn_name, envir = pkg_env, inherits = FALSE)) {
        unlockBinding(fn_name, pkg_env)
        assign(fn_name, new_fn, envir = pkg_env)
        lockBinding(fn_name, pkg_env)
      }
    }
  }

  # 1. Fix SeuratObject >= 5.0 defunct `slot =` inside GetAssayData() calls
  for (fn_name in c("Single_data_input", "Get_CorrectBg_p", "scPagwas_main", "scPagwas_main2")) {
    fn <- get(fn_name, envir = ns)
    txt <- paste(deparse(fn, width.cutoff = 500), collapse = "\n")
    patched_txt <- gsub("GetAssayData\\(([^)]*?)\\bslot\\s*=", "GetAssayData(\\1layer =", txt, perl = TRUE)
    if (!identical(txt, patched_txt)) {
      new_fn <- eval(parse(text = patched_txt), envir = ns)
      assign_scpagwas_fn(fn_name, new_fn)
    }
  }

  # 2. Pure R base::as.matrix (avoids runtime Rcpp::sourceCpp & preserves floats)
  fast_as_matrix <- function(mat) {
    base::as.matrix(mat)
  }
  assign_scpagwas_fn("as_matrix", fast_as_matrix)

  # 3. In-memory exact algebraic equivalent of bigstatsr::big_univLinReg
  fast_scParameter_regression <- function(Pagwas_x, Pagwas_y, noise_per_snp, Rns, n.cores = 1, backingpath) {
    n <- length(Pagwas_y)
    covar <- cbind(rep(1, n), as.numeric(noise_per_snp))
    if (n <= ncol(covar)) {
      return(rep(0, ncol(Pagwas_x)))
    }
    SVD <- svd(covar, nv = 0)
    eigval_scaled <- SVD$d / (sqrt(n) + sqrt(ncol(covar)) - 1)
    K <- sum(eigval_scaled > 1e-4)
    if (K == 0) {
      return(rep(0, ncol(Pagwas_x)))
    }
    U <- SVD$u[, 1:K, drop = FALSE]
    y_res <- as.numeric(Pagwas_y - U %*% Matrix::crossprod(U, Pagwas_y))
    UtX <- as.matrix(Matrix::crossprod(U, Pagwas_x))
    x_norm2 <- as.numeric(Matrix::colSums(Pagwas_x * Pagwas_x)) - colSums(UtX * UtX)
    xt_y <- as.numeric(Matrix::crossprod(Pagwas_x, y_res))
    ifelse(x_norm2 > 1e-12, xt_y / x_norm2, NA_real_)
  }
  assign_scpagwas_fn("scParameter_regression", fast_scParameter_regression)

  # 4. Sparse vectorized make_ld_matrix (100x faster & ~100x less RAM than dense diag)
  fast_make_ld_matrix <- function(all_snps, ld_data) {
    mat_dim <- length(all_snps)
    if (mat_dim == 1) {
      m <- Matrix::Diagonal(1, x = 1)
      rownames(m) <- all_snps
      colnames(m) <- all_snps
      return(methods::as(m, "CsparseMatrix"))
    }
    diag_vals <- rep(1, mat_dim)
    if (nrow(ld_data) > 0) {
      idx1 <- match(ld_data[[1]], all_snps)
      idx2 <- match(ld_data[[2]], all_snps)
      vals <- as.numeric(ld_data[[3]])
      ok <- !is.na(idx1) & !is.na(idx2) & !is.na(vals)
      if (any(ok)) {
        pairs <- data.table::data.table(
          i = c(idx1[ok], idx2[ok]),
          j = c(idx2[ok], idx1[ok]),
          v = c(vals[ok], vals[ok])
        )
        pairs <- pairs[!duplicated(pairs[, .(i, j)], fromLast = TRUE)]
        diag_p <- pairs[i == j]
        if (nrow(diag_p) > 0) {
          diag_vals[diag_p$i] <- diag_p$v
        }
        off_p <- pairs[i != j]
        if (nrow(off_p) > 0) {
          ld_matrix <- Matrix::sparseMatrix(
            i = c(seq_len(mat_dim), off_p$i),
            j = c(seq_len(mat_dim), off_p$j),
            x = c(diag_vals, off_p$v),
            dims = c(mat_dim, mat_dim),
            dimnames = list(all_snps, all_snps)
          )
          return(ld_matrix)
        }
      }
    }
    m <- methods::as(Matrix::Diagonal(mat_dim, x = diag_vals), "CsparseMatrix")
    rownames(m) <- all_snps
    colnames(m) <- all_snps
    return(m)
  }
  assign_scpagwas_fn("make_ld_matrix", fast_make_ld_matrix)

  # 5. Sparse get_Pathway_sclm (replaces 22k-col biganalytics::apply loop)
  fast_get_Pathway_sclm <- function(pa_block, pca_scCell_mat, data_mat, rawPathway_list,
                                    snp_gene_df, n.cores = 1, backingpath, Rns) {
    pathway <- unique(pa_block$block_info$pathway)
    x <- matrix(pca_scCell_mat[pathway, ], nrow = 1)
    rownames(x) <- pathway
    if (pa_block$n_snps == 0) {
      return(NULL)
    }
    mg <- intersect(rawPathway_list[[pathway]], rownames(data_mat))
    if (length(mg) == 1) {
      x2 <- matrix(as.numeric(data_mat[mg, ]), nrow = 1)
      x2 <- x2 / (x2 + 1e-4)
      rownames(x2) <- mg
      x2 <- methods::as(x2, "CsparseMatrix")
    } else {
      sub_m <- data_mat[mg, , drop = FALSE]
      cs <- Matrix::colSums(sub_m)
      cs[cs == 0] <- 1
      x2 <- sub_m %*% Matrix::Diagonal(x = 1 / cs)
      rownames(x2) <- mg
    }
    if (pa_block$n_snps > 1) {
      x2 <- x2[pa_block$snps$label, , drop = FALSE]
      pa_block$n_snps <- nrow(pa_block$snps)
      x2 <- x2 %*% Matrix::Diagonal(x = as.numeric(x))
      colnames(x2) <- colnames(data_mat)
    } else {
      x2 <- matrix(as.numeric(x2[pa_block$snps$label, ]), nrow = 1)
      rownames(x2) <- pa_block$snps$label
      pa_block$n_snps <- nrow(pa_block$snps)
      x2 <- matrix(as.numeric(x2) * as.numeric(x), nrow = 1)
      x2 <- methods::as(x2, "CsparseMatrix")
    }
    pa_block$x <- methods::as(pa_block$ld_matrix_squared %*% x2, "CsparseMatrix")
    pa_block$include_in_inference <- TRUE
    noise_per_snp <- pa_block$snps$se^2
    if (!is.null(pa_block$x) && pa_block$n_snps > 2) {
      if (anyNA(pa_block$x@x)) {
        row_na <- Matrix::rowSums(is.na(pa_block$x)) > 0
      } else {
        row_na <- rep(FALSE, nrow(pa_block$x))
      }
      na_elements <- is.na(pa_block$y) | row_na | is.na(noise_per_snp)
      results <- scParameter_regression(
        Pagwas_x = pa_block$x[!na_elements, , drop = FALSE],
        Pagwas_y = pa_block$y[!na_elements],
        noise_per_snp = noise_per_snp[!na_elements],
        Rns = Rns,
        backingpath = backingpath,
        n.cores = n.cores
      )
      results[is.na(results)] <- 0
      names(results) <- colnames(data_mat)
    } else {
      results <- NULL
    }
    return(results)
  }
  assign_scpagwas_fn("get_Pathway_sclm", fast_get_Pathway_sclm)

  # 6. Pre-joined indexed Pathway_block_func (avoids 6,776 full-table joins & LD re-sorts)
  fast_Pathway_block_func <- function(Pagwas = NULL, Pachrom_block_list, chrom_gwas_list,
                                      singlecell = TRUE, celltype = TRUE, chrom_ld, backingpath, n.cores = 1) {
    Pathway_sclm_results <- list()
    Pathway_ld_gwas_data <- list()
    message(paste0("* [Fast] Linking GWAS & pathway blocks for ", length(Pachrom_block_list), " pathways!"))

    # Pre-key chrom_ld once
    for (ch in names(chrom_ld)) {
      if (!data.table::is.data.table(chrom_ld[[ch]])) {
        chrom_ld[[ch]] <- data.table::as.data.table(chrom_ld[[ch]])
      }
      if (!identical(data.table::key(chrom_ld[[ch]]), "SNP_A")) {
        data.table::setkey(chrom_ld[[ch]], SNP_A)
      }
    }

    # Pre-key snp_gene_df once and pre-join with each chrom_gwas_list once!
    snp_dt <- data.table::as.data.table(Pagwas$snp_gene_df[, c("rsid", "label")])
    data.table::setkey(snp_dt, rsid)
    joined_by_chr <- list()
    for (ch in names(chrom_gwas_list)) {
      if (!is.null(chrom_gwas_list[[ch]])) {
        dt_g <- chrom_gwas_list[[ch]]
        data.table::setkey(dt_g, rsid)
        jm <- merge(snp_dt, dt_g, by = "rsid", allow.cartesian = TRUE)
        data.table::setkey(jm, label)
        joined_by_chr[[ch]] <- jm
      }
    }
    rm(snp_dt)

    pb <- txtProgressBar(style = 3)
    pa_names <- names(Pachrom_block_list)
    for (idx_p in seq_along(pa_names)) {
      pathway <- pa_names[idx_p]
      Pa_chrom_block <- Pachrom_block_list[[pathway]]
      Pa_chrom_data <- lapply(names(Pa_chrom_block), function(chrom) {
        chrom_block <- Pa_chrom_block[[chrom]]
        if (!(chrom %in% names(joined_by_chr))) {
          return(NULL)
        }
        jm <- joined_by_chr[[chrom]]
        rsids_gwas <- jm[.(unique(chrom_block$label)), nomatch = 0L]
        if (nrow(rsids_gwas) == 0) {
          return(list(as.data.frame(rsids_gwas), numeric(0), chrom_ld[[chrom]][0], chrom_block))
        }
        beta_squared <- rsids_gwas$beta^2
        ld_data <- chrom_ld[[chrom]]
        sub_ld <- ld_data[.(as.vector(rsids_gwas$rsid)), nomatch = 0L]
        return(list(as.data.frame(rsids_gwas), beta_squared, sub_ld, chrom_block))
      })

      pa_block <- list()
      pa_block$block_info <- data.table::rbindlist(lapply(Pa_chrom_data, function(x) x[[4]]), use.names = TRUE, fill = TRUE)
      pa_block$snps <- as.data.frame(data.table::rbindlist(lapply(Pa_chrom_data, function(x) x[[1]]), use.names = TRUE, fill = TRUE))
      pa_block$y <- unlist(lapply(Pa_chrom_data, function(x) x[[2]]), use.names = FALSE)
      pa_block$ld_data <- data.table::rbindlist(lapply(Pa_chrom_data, function(x) x[[3]]), use.names = TRUE, fill = TRUE)

      if (nrow(pa_block$snps) > 0 && nrow(pa_block$ld_data) > 0) {
        rsid_x <- intersect(pa_block$snps$rsid, unique(c(pa_block$ld_data$SNP_A, pa_block$ld_data$SNP_B)))
        pa_block$ld_data <- as.data.frame(pa_block$ld_data[pa_block$ld_data$SNP_A %in% rsid_x & pa_block$ld_data$SNP_B %in% rsid_x, ])
      } else {
        pa_block$ld_data <- as.data.frame(pa_block$ld_data)
      }

      if (nrow(pa_block$snps) == 0) {
        ld_matrix <- Matrix::Matrix(0, nrow = 0, ncol = 0, sparse = TRUE)
      } else if (nrow(pa_block$ld_data) == 0) {
        ld_matrix <- methods::as(Matrix::Diagonal(nrow(pa_block$snps), x = 1), "CsparseMatrix")
      } else {
        ld_matrix <- make_ld_matrix(all_snps = pa_block$snps$rsid, ld_data = pa_block$ld_data)
      }
      pa_block$n_snps <- nrow(pa_block$snps)
      pa_block$ld_matrix_squared <- ld_matrix * ld_matrix
      Rn <- paste0(pathway, idx_p)
      if (singlecell) {
        Pathway_sclm_results[[pathway]] <- get_Pathway_sclm(
          pa_block = pa_block,
          pca_scCell_mat = Pagwas$pca_scCell_mat,
          data_mat = Pagwas$data_mat,
          rawPathway_list = Pagwas$rawPathway_list,
          snp_gene_df = Pagwas$snp_gene_df,
          backingpath = backingpath,
          n.cores = n.cores,
          Rns = Rn
        )
      }
      if (celltype) {
        pa_block <- link_pwpca_block(
          pa_block = pa_block,
          pca_cell_df = data.matrix(Pagwas$pca_cell_df),
          merge_scexpr = Pagwas$merge_scexpr,
          snp_gene_df = Pagwas$snp_gene_df,
          rawPathway_list = Pagwas$rawPathway_list
        )
        Pathway_ld_gwas_data[[pathway]] <- pa_block
      }
      setTxtProgressBar(pb, idx_p / length(pa_names))
    }
    close(pb)
    if (singlecell) {
      Pathway_sclm_results <- Pathway_sclm_results[!sapply(Pathway_sclm_results, is.null)]
      Pathway_sclm_results <- data.matrix(as.data.frame(Pathway_sclm_results))
      rownames(Pathway_sclm_results) <- colnames(Pagwas$pca_scCell_mat)
      Pagwas$Pathway_sclm_results <- Pathway_sclm_results
    }
    if (celltype) {
      names(Pathway_ld_gwas_data) <- names(Pachrom_block_list)
      Pagwas$Pathway_ld_gwas_data <- Pathway_ld_gwas_data
    }
    return(Pagwas)
  }
  assign_scpagwas_fn("Pathway_block_func", fast_Pathway_block_func)

  # 7. Fast link_pwpca_block (removes dead rownames(snp_gene_df) & ensures base matrix after sparse crossprod)
  fn_lpb <- get("link_pwpca_block", envir = ns)
  txt_lpb <- paste(deparse(fn_lpb, width.cutoff = 500), collapse = "\n")
  txt_lpb <- gsub("rownames\\(snp_gene_df\\) <- snp_gene_df\\$rsid", "", txt_lpb)
  txt_lpb <- gsub("pa_block\\$x <- t\\(pa_block\\$ld_matrix_squared\\) %\\*% x3", "pa_block$x <- as.matrix(Matrix::crossprod(pa_block$ld_matrix_squared, x3))", txt_lpb)
  new_lpb <- eval(parse(text = txt_lpb), envir = ns)
  assign_scpagwas_fn("link_pwpca_block", new_lpb)

  # 7b. Fast xy2vector (avoids apply(x, 1, ...) across 200 bootstraps)
  fast_xy2vector <- function(Pathway_ld_gwas_data = NULL) {
    Pathway_ld_gwas_data <- Pathway_ld_gwas_data[sapply(Pathway_ld_gwas_data, function(block) isTRUE(block$include_in_inference))]
    y <- unlist(lapply(Pathway_ld_gwas_data, function(block) block$y), use.names = FALSE)
    x <- do.call("rbind", lapply(Pathway_ld_gwas_data, function(block) block$x))
    rownames(x) <- unlist(lapply(Pathway_ld_gwas_data, function(block) block$snps$rsid), use.names = FALSE)
    noise_per_snp <- unlist(lapply(Pathway_ld_gwas_data, function(block) block$snps$se^2), use.names = FALSE)
    na_x <- if (anyNA(x)) (rowSums(is.na(x)) > 0) else rep(FALSE, nrow(x))
    na_elements <- is.na(y) | na_x | is.na(noise_per_snp)
    return(list(y = y[!na_elements], x = x[!na_elements, , drop = FALSE], noise_per_snp = noise_per_snp[!na_elements]))
  }
  assign_scpagwas_fn("xy2vector", fast_xy2vector)

  # 8. Fast scPagwas_perform_score (Matrix::colMeans instead of biganalytics::apply)
  fn_ps <- get("scPagwas_perform_score", envir = ns)
  txt_ps <- paste(deparse(fn_ps, width.cutoff = 500), collapse = "\n")
  txt_ps <- gsub("biganalytics::apply\\(Pagwas\\$data_mat\\[a, \\], 2, mean\\)", "Matrix::colMeans(Pagwas$data_mat[a, , drop = FALSE])", txt_ps)
  new_ps <- eval(parse(text = txt_ps), envir = ns)
  assign_scpagwas_fn("scPagwas_perform_score", new_ps)

  # 9. Bit-for-bit exact vectorized Get_CorrectBg_p (precomputed bins + Matrix::colMeans + sparse variance)
  fast_Get_CorrectBg_p <- function(Single_data, scPagwas.TRS.Score, iters_singlecell, n_topgenes, scPagwas_topgenes, assay = "RNA") {
    gene_matrix <- GetAssayData(Single_data, layer = "data", assay = assay)
    sd_genes <- rownames(Single_data)
    gm_genes <- rownames(gene_matrix)
    genes <- intersect(sd_genes, gm_genes)
    scPagwas_topgenes <- intersect(scPagwas_topgenes, genes)

    set.seed(1)
    data.avg <- Matrix::rowMeans(gene_matrix)
    data.avg <- data.avg[order(data.avg)]
    data.cut <- ggplot2::cut_number(x = data.avg + stats::rnorm(n = length(data.avg)) / 1e+30, n = 24, labels = FALSE, right = FALSE)
    names(data.cut) <- names(data.avg)
    seed_after_cut <- get(".Random.seed", envir = .GlobalEnv)
    bin_genes <- split(names(data.cut), unname(data.cut))

    mat_ctrl_raw_score <- matrix(0, nrow = ncol(gene_matrix), ncol = iters_singlecell)
    dic_ctrl_list <- vector("list", iters_singlecell)
    pb <- utils::txtProgressBar(style = 3)
    for (i in seq_len(iters_singlecell)) {
      set.seed(i)
      dic_ctrl_list[[i]] <- sample(sd_genes, n_topgenes)
      features.use <- intersect(dic_ctrl_list[[i]], gm_genes)
      assign(".Random.seed", seed_after_cut, envir = .GlobalEnv)
      bin_ids <- unname(data.cut[features.use])
      ctrl.use <- unique(unlist(lapply(bin_ids, function(b) sample(bin_genes[[b]], size = 100L, replace = FALSE)), use.names = FALSE))
      mat_ctrl_raw_score[, i] <- as.numeric(
        Matrix::colMeans(gene_matrix[features.use, , drop = FALSE]) -
        Matrix::colMeans(gene_matrix[ctrl.use, , drop = FALSE])
      )
      utils::setTxtProgressBar(pb, i / iters_singlecell)
    }
    close(pb)

    gm_sub <- gene_matrix[genes, , drop = FALSE]
    n_c <- ncol(gm_sub)
    rm1 <- Matrix::rowMeans(gm_sub)
    rm2 <- Matrix::rowMeans(gm_sub * gm_sub)
    var_vec <- (rm2 - rm1 * rm1) * (n_c / (n_c - 1))
    names(var_vec) <- genes

    v_var_ratio_c2t <- vapply(seq_len(iters_singlecell), function(i_ctrl) {
      sum(var_vec[dic_ctrl_list[[i_ctrl]]])
    }, numeric(1))
    v_var_ratio_c2t <- v_var_ratio_c2t / sum(var_vec[scPagwas_topgenes])

    correct_pdf <- correct_background(scPagwas.TRS.Score, mat_ctrl_raw_score, v_var_ratio_c2t)
    rownames(correct_pdf) <- colnames(Single_data)
    return(correct_pdf)
  }
  assign_scpagwas_fn("Get_CorrectBg_p", fast_Get_CorrectBg_p)

  # 10. Exact fast get_p_from_empi_null using findInterval on sorted null distribution
  fast_get_p_from_empi_null <- function(v_t, v_t_null) {
    v_t_null_sorted <- sort(as.numeric(v_t_null))
    v_pos <- findInterval(as.numeric(v_t), v_t_null_sorted, rightmost.closed = FALSE, all.inside = FALSE)
    (length(v_t_null_sorted) - v_pos + 1) / (length(v_t_null_sorted) + 1)
  }
  assign_scpagwas_fn("get_p_from_empi_null", fast_get_p_from_empi_null)

  # 11. Exact fast Parameter_regression using stats::lm.fit
  fast_Parameter_regression <- function(vectorized_Pagwas_data) {
    lm_results <- list()
    X <- cbind(Intercept = 1, vectorized_Pagwas_data$x)
    y_adj <- as.numeric(vectorized_Pagwas_data$y) - as.numeric(vectorized_Pagwas_data$noise_per_snp)
    m <- stats::lm.fit(X, y_adj)
    lm_results$parameters <- m$coefficients
    names(lm_results$parameters) <- c("Intercept", colnames(vectorized_Pagwas_data$x))
    lm_results$model <- NULL
    return(lm_results)
  }
  assign_scpagwas_fn("Parameter_regression", fast_Parameter_regression)

  # 12. Fix scPagwas_main2 upstream list(scPagwas_topgenes) bug & include cell-type bootstrap regression
  fn_m2 <- get("scPagwas_main2", envir = ns)
  txt_m2 <- paste(deparse(fn_m2, width.cutoff = 500), collapse = "\n")
  txt_m2 <- sub(
    "Seurat::AddModuleScore\\(Single_data, assay = assay, scPagwas_topgenes, name = \"scPagwas\\.TRS\\.Score\"\\)",
    "Seurat::AddModuleScore(Single_data, assay = assay, list(scPagwas_topgenes), name = \"scPagwas.TRS.Score\")",
    txt_m2
  )
  boot_snippet <- paste0(
    "    if (celltype && iters_celltype > 0 && length(Pagwas$Pathway_ld_gwas_data) > 0) {\n",
    "        tryCatch({\n",
    "            message(paste(utils::timestamp(quiet = T), \" ******* 7th: Celltype_heritability_contributions (Boot_evaluate) start! ********\", sep = \"\"))\n",
    "            Pagwas$lm_results <- Pagwas_perform_regression(Pathway_ld_gwas_data = Pagwas$Pathway_ld_gwas_data)\n",
    "            Pagwas <- Boot_evaluate(Pagwas, bootstrap_iters = iters_celltype, part = 0.5)\n",
    "            utils::write.csv(Pagwas$bootstrap_results, file = paste0(\"./\", output.dirs, \"/\", output.prefix, \"_celltypes_bootstrap_results.csv\"), quote = FALSE, row.names = FALSE)\n",
    "        }, error = function(e) {\n",
    "            message(\"Warning in Boot_evaluate: \", e$message)\n",
    "        })\n",
    "    }\n",
    "    Pagwas$Pathway_ld_gwas_data <- NULL"
  )
  txt_m2 <- sub("    Pagwas\\$Pathway_ld_gwas_data <- NULL", boot_snippet, txt_m2)
  new_m2 <- eval(parse(text = txt_m2), envir = ns)
  assign_scpagwas_fn("scPagwas_main2", new_m2)

  cat("All 12 scPagwas acceleration, exactness & bootstrap patches applied!\n")
}
