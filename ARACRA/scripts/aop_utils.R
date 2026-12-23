# ============================================================
#  aop_utils.R — Pure Base-R Helpers for ARACRA AOP Engine
#
#  Zero external package dependencies (base/stats/utils only),
#  and MUST NEVER source utils.R (which loads Bioconductor).
#  Directly AST-loaded by tests/test_r_units.R.
# ============================================================

strip_ensembl_version <- function(ids) {
  if (is.null(ids) || length(ids) == 0L) return(character(0))
  x <- trimws(as.character(ids))
  is_ens <- grepl("^ENS[A-Z]*[GTP][0-9]+\\.[0-9]+$", x)
  x[is_ens] <- sub("\\.[0-9]+$", "", x[is_ens])
  x
}

read_delim_auto <- function(path) {
  first_line <- readLines(path, n = 1L, warn = FALSE)
  sep <- if (length(first_line) > 0L && grepl("\t", first_line[1L], fixed = TRUE, useBytes = TRUE)) "\t" else ","
  df <- utils::read.table(path, sep = sep, header = TRUE, stringsAsFactors = FALSE,
                          check.names = FALSE, quote = "\"", comment.char = "",
                          fileEncoding = "UTF-8-BOM")
  colnames(df) <- sub("^\xef\xbb\xbf", "", colnames(df), useBytes = TRUE)
  df
}

prepare_de_universe <- function(de_df) {
  if (!is.data.frame(de_df) || nrow(de_df) == 0L) {
    stop("DE table is empty or not a data frame.")
  }
  cn <- colnames(de_df)
  has_ens  <- "ensembl_id" %in% cn
  has_sym  <- "gene_symbol" %in% cn
  if (!has_ens && !has_sym) {
    if ("gene" %in% cn) {
      de_df$gene_symbol <- de_df$gene
      has_sym <- TRUE
    } else if ("id" %in% cn) {
      de_df$ensembl_id <- de_df$id
      has_ens <- TRUE
    } else {
      stop("DE table must contain 'ensembl_id' or 'gene_symbol' column.")
    }
  }

  out <- data.frame(
    ensembl_id  = if (has_ens) strip_ensembl_version(de_df$ensembl_id) else rep("", nrow(de_df)),
    gene_symbol = if (has_sym) toupper(trimws(as.character(de_df$gene_symbol))) else rep("", nrow(de_df)),
    stringsAsFactors = FALSE
  )
  out$ensembl_id[is.na(out$ensembl_id)]   <- ""
  out$gene_symbol[is.na(out$gene_symbol)] <- ""

  # If ensembl_id actually holds non-ENSG symbols and gene_symbol is empty, mirror it
  mirror <- !nzchar(out$gene_symbol) & nzchar(out$ensembl_id) & !grepl("^ENS[A-Z]*G[0-9]+$", out$ensembl_id)
  if (any(mirror)) out$gene_symbol[mirror] <- toupper(out$ensembl_id[mirror])

  out$log2FoldChange <- if ("log2FoldChange" %in% cn) suppressWarnings(as.numeric(de_df$log2FoldChange)) else NA_real_
  out$pvalue         <- if ("pvalue" %in% cn) suppressWarnings(as.numeric(de_df$pvalue)) else NA_real_
  out$padj           <- if ("padj" %in% cn) suppressWarnings(as.numeric(de_df$padj)) else NA_real_
  out$baseMean       <- if ("baseMean" %in% cn) suppressWarnings(as.numeric(de_df$baseMean)) else NA_real_

  # Retain DESeq2 independent-filtering rows (padj = NA, valid pvalue),
  # drop Cook's-outlier rows (pvalue = NA) whenever a pvalue column exists.
  if ("pvalue" %in% cn) {
    keep_p <- !is.na(out$pvalue) & is.finite(out$pvalue)
    out <- out[keep_p, , drop = FALSE]
  }
  if (nrow(out) == 0L) {
    return(out)
  }

  # Prefer DESeq2 Wald stat; fall back to signed two-sided normal quantile of pvalue.
  if ("stat" %in% cn) {
    stat_raw <- suppressWarnings(as.numeric(de_df$stat))
    if ("pvalue" %in% cn) {
      # align by filtering identically
      p_all <- suppressWarnings(as.numeric(de_df$pvalue))
      stat_raw <- stat_raw[!is.na(p_all) & is.finite(p_all)]
    }
    out$z_stat <- stat_raw
  } else {
    out$z_stat <- NA_real_
  }

  need_fallback <- is.na(out$z_stat) | !is.finite(out$z_stat)
  if (any(need_fallback) && any(!is.na(out$pvalue[need_fallback]))) {
    p_clip <- pmin(pmax(out$pvalue[need_fallback], 1e-300), 1.0)
    lfc_fb <- out$log2FoldChange[need_fallback]
    z_fb   <- sign(lfc_fb) * stats::qnorm(p_clip / 2.0, lower.tail = FALSE)
    z_fb[is.na(p_clip) | is.na(lfc_fb)] <- NA_real_
    out$z_stat[need_fallback] <- z_fb
  }

  out <- out[!is.na(out$z_stat) & is.finite(out$z_stat), , drop = FALSE]
  if (nrow(out) == 0L) return(out)

  # Deterministic duplicate resolution: highest baseMean, tie-broken by |z_stat|
  bm_ord <- ifelse(is.na(out$baseMean) | !is.finite(out$baseMean), -Inf, out$baseMean)
  ord <- order(-bm_ord, -abs(out$z_stat))
  out <- out[ord, , drop = FALSE]

  # Deduplicate by non-empty ensembl_id first, then by non-empty gene_symbol
  if (any(nzchar(out$ensembl_id))) {
    has_e <- nzchar(out$ensembl_id)
    keep_e <- !has_e | !duplicated(out$ensembl_id)
    out <- out[keep_e, , drop = FALSE]
  }
  no_e_has_s <- !nzchar(out$ensembl_id) & nzchar(out$gene_symbol)
  if (any(no_e_has_s)) {
    dup_s <- duplicated(out$gene_symbol) & no_e_has_s
    out <- out[!dup_s, , drop = FALSE]
  }
  rownames(out) <- NULL
  out
}

match_ke_genes <- function(ke_genes_df, de_univ) {
  if (!is.data.frame(ke_genes_df) || nrow(ke_genes_df) == 0L ||
      !is.data.frame(de_univ) || nrow(de_univ) == 0L) {
    return(list(idx = integer(0), weights = numeric(0), gene_names = character(0), n_defined = 0L))
  }
  sym <- toupper(trimws(as.character(ke_genes_df$gene_symbol)))
  ens <- if ("ensembl_id" %in% colnames(ke_genes_df)) {
    strip_ensembl_version(ke_genes_df$ensembl_id)
  } else {
    rep("", nrow(ke_genes_df))
  }
  ens[is.na(ens)] <- ""
  wt <- if ("weight" %in% colnames(ke_genes_df)) {
    suppressWarnings(as.numeric(ke_genes_df$weight))
  } else {
    rep(1.0, nrow(ke_genes_df))
  }
  wt[is.na(wt) | !is.finite(wt) | wt == 0] <- 1.0

  # Deduplicate defined KE genes by ensembl_id (if present) else symbol
  def_key <- ifelse(nzchar(ens), paste0("E:", ens), paste0("S:", sym))
  keep_def <- !duplicated(def_key) & (nzchar(ens) | nzchar(sym))
  sym <- sym[keep_def]
  ens <- ens[keep_def]
  wt  <- wt[keep_def]
  n_defined <- length(def_key[keep_def])

  de_ens <- strip_ensembl_version(de_univ$ensembl_id)
  de_sym <- toupper(trimws(as.character(de_univ$gene_symbol)))

  # Build lookup indices preferring the highest-baseMean / |z_stat| row (already sorted)
  ens_idx_map <- setNames(seq_along(de_ens)[nzchar(de_ens)], de_ens[nzchar(de_ens)])
  ens_idx_map <- ens_idx_map[!duplicated(names(ens_idx_map))]
  sym_idx_map <- setNames(seq_along(de_sym)[nzchar(de_sym)], de_sym[nzchar(de_sym)])
  sym_idx_map <- sym_idx_map[!duplicated(names(sym_idx_map))]

  matched_idx <- integer(0)
  matched_w   <- numeric(0)
  matched_nm  <- character(0)
  seen_idx    <- integer(0)

  for (i in seq_len(n_defined)) {
    hit <- NA_integer_
    if (nzchar(ens[i]) && ens[i] %in% names(ens_idx_map)) {
      hit <- unname(ens_idx_map[ens[i]])
    } else if (nzchar(sym[i]) && sym[i] %in% names(sym_idx_map)) {
      hit <- unname(sym_idx_map[sym[i]])
    }
    if (!is.na(hit) && !(hit %in% seen_idx)) {
      seen_idx    <- c(seen_idx, hit)
      matched_idx <- c(matched_idx, hit)
      matched_w   <- c(matched_w, wt[i])
      nm <- if (nzchar(sym[i])) sym[i] else de_ens[hit]
      matched_nm  <- c(matched_nm, nm)
    }
  }
  list(idx = matched_idx, weights = matched_w, gene_names = matched_nm, n_defined = as.integer(n_defined))
}

# Unified competitive VIF-adjusted OLS / cameraPR test:
#   - For unsigned membership sets (w = +1 on S, 0 outside), algebraically identical
#     to limma::cameraPR (fixed inter-gene correlation rho).
#   - At rho = 0, algebraically identical to decoupleR::run_ulm / equal-variance t-test.
#   - For signed regulons/signatures (w in {-1, +1} on S, 0 outside), applies exact
#     centered OLS with residual variance and unified sign-coherent VIF(rho):
#       1 + rho * ((sum_{i in S} wc_i * sign(w_i))^2 - sum_{i in S} wc_i^2) / S_ww
#     which reduces to limma::cameraPR's 1 + ((G - m)/G)*(m - 1)*rho for unsigned sets
#     and to 1 + (m - 1)*rho for balanced signed regulons.
score_ke_camera_ols <- function(z_vec, idx, weights = NULL, total_defined = NULL,
                                rho = 0.01, min_genes = 5L, min_coverage = 50.0,
                                gene_names = NULL) {
  G <- length(z_vec)
  m <- length(idx)
  n_def <- if (is.null(total_defined) || is.na(total_defined)) m else as.integer(total_defined)
  cov_pct <- if (n_def > 0L) 100.0 * m / n_def else 0.0

  empty_res <- function(status_str, assess_flag = FALSE) {
    list(
      n_defined    = n_def,
      n_measured   = m,
      coverage_pct = round(cov_pct, 2),
      assessable   = isTRUE(assess_flag),
      status       = status_str,
      delta        = NA_real_,
      se           = NA_real_,
      t_stat       = NA_real_,
      p_value      = NA_real_,
      p_rho_0      = NA_real_,
      p_rho_005    = NA_real_,
      df           = if (G > 2L) as.integer(G - 2L) else NA_integer_,
      top_drivers  = ""
    )
  }

  if (m < as.integer(min_genes)) {
    return(empty_res(sprintf("not_assessable_low_genes(%d<%d)", m, as.integer(min_genes))))
  }
  if (cov_pct < as.numeric(min_coverage)) {
    return(empty_res(sprintf("not_assessable_low_coverage(%.1f%%<%.1f%%)", cov_pct, as.numeric(min_coverage))))
  }
  if (G <= m + 2L) {
    return(empty_res("not_assessable_insufficient_background"))
  }

  w_sub <- if (is.null(weights)) rep(1.0, m) else as.numeric(weights)
  w_full <- numeric(G)
  w_full[idx] <- w_sub

  z_mean <- mean(z_vec)
  w_mean <- mean(w_full)
  zc <- z_vec - z_mean
  wc <- w_full - w_mean

  S_zz <- sum(zc * zc)
  S_ww <- sum(wc * wc)
  if (!is.finite(S_zz) || S_zz <= 0 || !is.finite(S_ww) || S_ww <= 0) {
    return(empty_res("not_assessable_zero_variance"))
  }

  S_zw  <- sum(zc * wc)
  delta <- S_zw / S_ww
  r_val <- S_zw / sqrt(S_zz * S_ww)
  df_v  <- G - 2.0
  # Clamp 1 - r^2 >= 0 against floating-point overshoot
  sp2   <- S_zz * max(0.0, 1.0 - r_val * r_val) / df_v

  calc_p <- function(rho_val) {
    s_in    <- sign(w_sub)
    wc_in   <- wc[idx]
    vif_num <- max(0.0, (sum(wc_in * s_in))^2 - sum(wc_in * wc_in))
    vif     <- 1.0 + max(0.0, rho_val) * (vif_num / S_ww)
    se_v    <- sqrt((sp2 / S_ww) * vif)
    if (!is.finite(se_v) || se_v <= 0) {
      t_v <- if (delta == 0) 0.0 else sign(delta) * Inf
      return(list(se = 0.0, t = t_v, p = if (delta == 0) 1.0 else 0.0))
    }
    t_v <- delta / se_v
    p_v <- 2.0 * stats::pt(-abs(t_v), df = df_v)
    list(se = se_v, t = t_v, p = p_v)
  }

  res_main <- calc_p(rho)
  res_0    <- calc_p(0.0)
  res_005  <- calc_p(0.05)

  drivers_str <- ""
  if (!is.null(gene_names) && length(gene_names) == m) {
    contrib <- w_sub * zc[idx]
    ord <- order(-abs(contrib))
    k <- min(5L, m)
    top_i <- ord[seq_len(k)]
    drivers_str <- paste(sprintf("%s(%.2f)", gene_names[top_i], z_vec[idx[top_i]]), collapse = "; ")
  }

  list(
    n_defined    = n_def,
    n_measured   = m,
    coverage_pct = round(cov_pct, 2),
    assessable   = TRUE,
    status       = "ok",
    delta        = delta,
    se           = res_main$se,
    t_stat       = res_main$t,
    p_value      = res_main$p,
    p_rho_0      = res_0$p,
    p_rho_005    = res_005$p,
    df           = as.integer(df_v),
    top_drivers  = drivers_str
  )
}

adjust_assessable_bh <- function(p_vec, assessable_vec) {
  n <- length(p_vec)
  out <- rep(NA_real_, n)
  keep <- as.logical(assessable_vec) & !is.na(p_vec) & is.finite(p_vec)
  keep[is.na(keep)] <- FALSE
  if (any(keep)) {
    out[keep] <- stats::p.adjust(p_vec[keep], method = "BH")
  }
  out
}

compute_ke_overlap_matrix <- function(ke_gene_lists) {
  ids <- names(ke_gene_lists)
  k <- length(ids)
  if (k == 0L) {
    return(data.frame(
      ke_a = character(0), ke_b = character(0),
      n_a = integer(0), n_b = integer(0),
      n_shared = integer(0), jaccard = numeric(0),
      stringsAsFactors = FALSE
    ))
  }
  sets <- lapply(ke_gene_lists, function(x) unique(toupper(trimws(as.character(x)))))
  rows <- list()
  idx <- 1L
  for (i in seq_len(k)) {
    for (j in seq(i, k)) {
      a <- sets[[i]]
      b <- sets[[j]]
      inter <- length(intersect(a, b))
      uni   <- length(union(a, b))
      rows[[idx]] <- data.frame(
        ke_a = ids[i], ke_b = ids[j],
        n_a = length(a), n_b = length(b),
        n_shared = inter,
        jaccard = if (uni > 0L) round(inter / uni, 4) else 0.0,
        stringsAsFactors = FALSE
      )
      idx <- idx + 1L
    }
  }
  do.call(rbind, rows)
}

summarize_branches <- function(ke_activity_df, ke_gene_dfs, branch_map, de_univ,
                               rho = 0.01, min_genes = 5L, min_coverage = 50.0,
                               fdr_cutoff = 0.05) {
  branches <- unique(names(branch_map))
  if (length(branches) == 0L) {
    return(data.frame(stringsAsFactors = FALSE))
  }
  rows <- list()
  for (b_idx in seq_along(branches)) {
    bid <- branches[b_idx]
    node_ids <- branch_map[[bid]]
    sub_df <- ke_activity_df[ke_activity_df$node_id %in% node_ids, , drop = FALSE]
    n_assess <- sum(isTRUE_vec <- (!is.na(sub_df$assessable) & sub_df$assessable))
    n_active <- sum(isTRUE_vec & !is.na(sub_df$padj) & sub_df$padj <= fdr_cutoff)

    # Deduplicated branch union; preserve signed weights when KEs agree in sign
    # (fall back to +1.0 only if two KEs in the same branch assign opposite signs).
    union_dfs <- ke_gene_dfs[intersect(node_ids, names(ke_gene_dfs))]
    if (length(union_dfs) > 0L) {
      merged_all <- do.call(rbind, lapply(union_dfs, function(d) {
        w_col <- if ("weight" %in% colnames(d)) suppressWarnings(as.numeric(d$weight)) else rep(1.0, nrow(d))
        w_col[is.na(w_col) | !is.finite(w_col) | w_col == 0] <- 1.0
        data.frame(
          gene_symbol = toupper(trimws(as.character(d$gene_symbol))),
          ensembl_id  = if ("ensembl_id" %in% colnames(d)) strip_ensembl_version(d$ensembl_id) else rep("", nrow(d)),
          weight      = w_col,
          stringsAsFactors = FALSE
        )
      }))
      merged_all$ensembl_id[is.na(merged_all$ensembl_id)] <- ""
      m_key <- ifelse(nzchar(merged_all$ensembl_id), paste0("E:", merged_all$ensembl_id), paste0("S:", merged_all$gene_symbol))
      merged_all$m_key <- m_key
      uniq_keys <- unique(m_key)
      merged <- do.call(rbind, lapply(uniq_keys, function(k) {
        sub_k <- merged_all[merged_all$m_key == k, , drop = FALSE]
        signs_k <- unique(sign(sub_k$weight))
        w_eff <- if (length(signs_k) == 1L) sub_k$weight[1L] else 1.0
        data.frame(
          gene_symbol = sub_k$gene_symbol[1L],
          ensembl_id  = sub_k$ensembl_id[1L],
          weight      = w_eff,
          stringsAsFactors = FALSE
        )
      }))
      matched <- match_ke_genes(merged, de_univ)
      sc <- score_ke_camera_ols(
        de_univ$z_stat, matched$idx, matched$weights, matched$n_defined,
        rho = rho, min_genes = min_genes, min_coverage = min_coverage,
        gene_names = matched$gene_names
      )
    } else {
      sc <- list(
        n_defined = 0L, n_measured = 0L, coverage_pct = 0.0, assessable = FALSE,
        status = "no_measurable_kes", delta = NA_real_, t_stat = NA_real_,
        p_value = NA_real_, p_rho_0 = NA_real_, p_rho_005 = NA_real_
      )
    }

    max_abs_d <- if (any(isTRUE_vec & !is.na(sub_df$delta))) {
      max(abs(sub_df$delta[isTRUE_vec]), na.rm = TRUE)
    } else {
      NA_real_
    }

    rows[[b_idx]] <- data.frame(
      branch_id        = bid,
      n_kes_total      = length(node_ids),
      n_kes_assessable = as.integer(n_assess),
      n_kes_active     = as.integer(n_active),
      union_n_defined  = as.integer(sc$n_defined),
      union_n_measured = as.integer(sc$n_measured),
      union_cov_pct    = sc$coverage_pct,
      union_assessable = isTRUE(sc$assessable),
      union_delta      = sc$delta,
      union_t_stat     = sc$t_stat,
      union_p_value    = sc$p_value,
      union_p_rho_0    = sc$p_rho_0,
      union_p_rho_005  = sc$p_rho_005,
      max_abs_delta_ke = max_abs_d,
      stringsAsFactors = FALSE
    )
  }
  out <- do.call(rbind, rows)
  out$union_padj <- adjust_assessable_bh(out$union_p_value, out$union_assessable)
  out
}

.extract_bmd_lookup <- function(bmd_df, tested_genes_df = NULL) {
  empty_bmd <- data.frame(
    ensembl_id = character(0), mapped_ensembl_id = character(0),
    gene_symbol = character(0), bmd = numeric(0), bmdl = numeric(0), bmdu = numeric(0),
    stringsAsFactors = FALSE
  )
  if (!is.data.frame(bmd_df) || nrow(bmd_df) == 0L) return(empty_bmd)
  cn <- colnames(bmd_df)
  bmd_col <- if ("BMD.zSD" %in% cn) "BMD.zSD" else if ("bmd" %in% cn) "bmd" else NULL
  if (is.null(bmd_col)) return(empty_bmd)

  df <- bmd_df
  if ("ratio_pass" %in% cn) {
    rp <- as.logical(df$ratio_pass)
    df <- df[!is.na(rp) & rp, , drop = FALSE]
  }
  bmd_v <- suppressWarnings(as.numeric(df[[bmd_col]]))
  ok <- !is.na(bmd_v) & is.finite(bmd_v) & bmd_v > 0
  df <- df[ok, , drop = FALSE]
  bmd_v <- bmd_v[ok]
  if (nrow(df) == 0L) return(empty_bmd)

  raw_id <- if ("id" %in% cn) strip_ensembl_version(df$id) else rep("", nrow(df))
  ens <- if ("ensembl_id" %in% cn) strip_ensembl_version(df$ensembl_id) else raw_id
  ens[is.na(ens)] <- ""
  sym <- if ("gene_symbol" %in% cn) toupper(trimws(as.character(df$gene_symbol))) else rep("", nrow(df))
  sym[is.na(sym)] <- ""
  fill_sym <- !nzchar(sym) & nzchar(raw_id) & !grepl("^ENS[A-Z]*G[0-9]+$", raw_id)
  sym[fill_sym] <- toupper(raw_id[fill_sym])

  map_ens <- if ("mapped_ensembl_id" %in% cn) strip_ensembl_version(df$mapped_ensembl_id) else rep("", nrow(df))
  map_ens[is.na(map_ens)] <- ""
  if (!all(nzchar(map_ens)) && is.data.frame(tested_genes_df) && nrow(tested_genes_df) > 0L &&
      "mapped_ensembl_id" %in% colnames(tested_genes_df)) {
    tg_ens <- if ("ensembl_id" %in% colnames(tested_genes_df)) strip_ensembl_version(tested_genes_df$ensembl_id) else rep("", nrow(tested_genes_df))
    tg_sym <- if ("gene_symbol" %in% colnames(tested_genes_df)) toupper(trimws(as.character(tested_genes_df$gene_symbol))) else rep("", nrow(tested_genes_df))
    tg_map <- strip_ensembl_version(tested_genes_df$mapped_ensembl_id)
    tg_map[is.na(tg_map)] <- ""
    need <- !nzchar(map_ens)
    for (ri in which(need)) {
      hit <- integer(0)
      if (nzchar(ens[ri])) hit <- which(tg_ens == ens[ri])
      if (length(hit) == 0L && nzchar(sym[ri])) hit <- which(tg_sym == sym[ri])
      if (length(hit) > 0L && nzchar(tg_map[hit[1L]])) map_ens[ri] <- tg_map[hit[1L]]
    }
  }

  bmdl_v <- if ("BMDL" %in% cn) suppressWarnings(as.numeric(df$BMDL)) else rep(NA_real_, nrow(df))
  bmdu_v <- if ("BMDU" %in% cn) suppressWarnings(as.numeric(df$BMDU)) else rep(NA_real_, nrow(df))
  data.frame(ensembl_id = ens, mapped_ensembl_id = map_ens, gene_symbol = sym,
             bmd = bmd_v, bmdl = bmdl_v, bmdu = bmdu_v, stringsAsFactors = FALSE)
}

.match_gene_df_to_table <- function(ke_df, tbl_df) {
  if (!is.data.frame(ke_df) || nrow(ke_df) == 0L ||
      !is.data.frame(tbl_df) || nrow(tbl_df) == 0L) {
    return(integer(0))
  }
  k_sym <- toupper(trimws(as.character(ke_df$gene_symbol)))
  k_ens <- if ("ensembl_id" %in% colnames(ke_df)) strip_ensembl_version(ke_df$ensembl_id) else rep("", nrow(ke_df))
  k_ens[is.na(k_ens)] <- ""
  t_sym <- toupper(trimws(as.character(tbl_df$gene_symbol)))
  t_ens <- if ("ensembl_id" %in% colnames(tbl_df)) strip_ensembl_version(tbl_df$ensembl_id) else rep("", nrow(tbl_df))
  t_ens[is.na(t_ens)] <- ""
  t_map_ens <- if ("mapped_ensembl_id" %in% colnames(tbl_df)) strip_ensembl_version(tbl_df$mapped_ensembl_id) else rep("", nrow(tbl_df))
  t_map_ens[is.na(t_map_ens)] <- ""

  hits <- integer(0)
  for (i in seq_len(nrow(ke_df))) {
    h <- integer(0)
    if (nzchar(k_ens[i])) {
      h <- which(t_ens == k_ens[i] | t_map_ens == k_ens[i])
    }
    if (length(h) == 0L && nzchar(k_sym[i])) {
      h <- which(t_sym == k_sym[i])
    }
    if (length(h) > 0L) hits <- c(hits, h[1L])
  }
  unique(hits)
}

.bootstrap_median_ci <- function(vals, n_boot = 1000L, seed = 42L) {
  n <- length(vals)
  if (n < 2L || n_boot < 10L) return(c(NA_real_, NA_real_))
  set.seed(as.integer(seed))
  boots <- replicate(as.integer(n_boot), stats::median(sample(vals, size = n, replace = TRUE)))
  unname(stats::quantile(boots, probs = c(0.025, 0.975), names = FALSE))
}

.bootstrap_diff_medians_ci <- function(vals_a, vals_b, n_boot = 1000L, seed = 42L) {
  na <- length(vals_a)
  nb <- length(vals_b)
  if (na < 2L || nb < 2L || n_boot < 10L) return(c(NA_real_, NA_real_))
  set.seed(as.integer(seed))
  boots <- replicate(as.integer(n_boot), {
    stats::median(sample(vals_a, size = na, replace = TRUE)) -
      stats::median(sample(vals_b, size = nb, replace = TRUE))
  })
  unname(stats::quantile(boots, probs = c(0.025, 0.975), names = FALSE))
}

compute_ke_bmd_summary <- function(bmd_df, ke_gene_dfs, tested_genes_df = NULL,
                                   min_genes = 3L, min_coverage = 5.0,
                                   n_boot = 1000L, seed = 42L) {
  bmd_tbl <- .extract_bmd_lookup(bmd_df, tested_genes_df = tested_genes_df)
  ids <- names(ke_gene_dfs)
  rows <- list()
  for (i in seq_along(ids)) {
    nid <- ids[i]
    kdf <- ke_gene_dfs[[nid]]
    n_def <- nrow(kdf)
    n_tested <- if (!is.null(tested_genes_df) && is.data.frame(tested_genes_df) && nrow(tested_genes_df) > 0L) {
      length(.match_gene_df_to_table(kdf, tested_genes_df))
    } else {
      n_def
    }
    panel_cov_pct <- if (n_def > 0L) 100.0 * n_tested / n_def else 0.0
    hits <- .match_gene_df_to_table(kdf, bmd_tbl)
    n_bmd <- length(hits)
    cov_pct <- if (n_tested > 0L) 100.0 * n_bmd / n_tested else 0.0
    passes <- (n_tested >= as.integer(min_genes)) &&
              (n_bmd >= as.integer(min_genes)) &&
              (cov_pct >= as.numeric(min_coverage))

    if (n_bmd > 0L) {
      bvals <- bmd_tbl$bmd[hits]
      lbvals <- log10(bvals)
      ci_l <- .bootstrap_median_ci(lbvals, n_boot = n_boot, seed = seed + i)
      bmdls <- bmd_tbl$bmdl[hits]
      bmdus <- bmd_tbl$bmdu[hits]
      rows[[i]] <- data.frame(
        node_id            = nid,
        n_defined          = as.integer(n_def),
        n_tested           = as.integer(n_tested),
        panel_coverage_pct = round(panel_cov_pct, 2),
        n_bmd              = as.integer(n_bmd),
        bmd_coverage_pct   = round(cov_pct, 2),
        passes_gate        = isTRUE(passes),
        median_bmd         = if (passes) round(stats::median(bvals), 6) else NA_real_,
        q25_bmd            = if (passes) round(unname(stats::quantile(bvals, 0.25)), 6) else NA_real_,
        median_log10_bmd   = if (passes) round(stats::median(lbvals), 4) else NA_real_,
        iqr_log10_bmd      = if (passes) round(stats::IQR(lbvals), 4) else NA_real_,
        ci95_low_bmd       = if (passes && !is.na(ci_l[1L])) round(10^ci_l[1L], 6) else NA_real_,
        ci95_high_bmd      = if (passes && !is.na(ci_l[2L])) round(10^ci_l[2L], 6) else NA_real_,
        median_bmdl        = if (passes && any(!is.na(bmdls))) round(stats::median(bmdls, na.rm = TRUE), 6) else NA_real_,
        median_bmdu        = if (passes && any(!is.na(bmdus))) round(stats::median(bmdus, na.rm = TRUE), 6) else NA_real_,
        stringsAsFactors   = FALSE
      )
    } else {
      rows[[i]] <- data.frame(
        node_id = nid, n_defined = as.integer(n_def), n_tested = as.integer(n_tested),
        panel_coverage_pct = round(panel_cov_pct, 2),
        n_bmd = 0L, bmd_coverage_pct = 0.0, passes_gate = FALSE,
        median_bmd = NA_real_, q25_bmd = NA_real_, median_log10_bmd = NA_real_,
        iqr_log10_bmd = NA_real_, ci95_low_bmd = NA_real_, ci95_high_bmd = NA_real_,
        median_bmdl = NA_real_, median_bmdu = NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(rows) == 0L) return(data.frame(stringsAsFactors = FALSE))
  do.call(rbind, rows)
}

evaluate_direct_ker_concordance <- function(edges_df, measurable_ids, ke_gene_dfs, bmd_df,
                                            dose_values = NULL, min_disjoint = 3L,
                                            n_boot = 1000L, seed = 42L,
                                            tested_genes_df = NULL) {
  empty <- data.frame(
    edge_id = character(0), source = character(0), target = character(0),
    n_up_disjoint = integer(0), n_down_disjoint = integer(0), n_shared_excluded = integer(0),
    up_median_bmd = numeric(0), down_median_bmd = numeric(0),
    delta_log10 = numeric(0), ci95_low = numeric(0), ci95_high = numeric(0),
    tol_delta_log10 = numeric(0), status = character(0),
    stringsAsFactors = FALSE
  )
  if (!is.data.frame(edges_df) || nrow(edges_df) == 0L) return(empty)

  pos_doses <- if (!is.null(dose_values)) sort(unique(as.numeric(dose_values[dose_values > 0 & is.finite(dose_values)]))) else numeric(0)
  tol_delta <- if (length(pos_doses) >= 2L) 0.5 * stats::median(diff(log10(pos_doses))) else 0.15

  bmd_tbl <- .extract_bmd_lookup(bmd_df, tested_genes_df = tested_genes_df)
  rows <- list()
  r_idx <- 1L
  for (i in seq_len(nrow(edges_df))) {
    rel <- if ("relationship" %in% colnames(edges_df)) as.character(edges_df$relationship[i]) else "leads_to"
    if (rel != "leads_to") next
    u <- as.character(edges_df$source[i])
    v <- as.character(edges_df$target[i])
    if (!(u %in% measurable_ids) || !(v %in% measurable_ids)) next
    if (!(u %in% names(ke_gene_dfs)) || !(v %in% names(ke_gene_dfs))) next

    hits_u <- .match_gene_df_to_table(ke_gene_dfs[[u]], bmd_tbl)
    hits_v <- .match_gene_df_to_table(ke_gene_dfs[[v]], bmd_tbl)
    shared <- intersect(hits_u, hits_v)
    only_u <- setdiff(hits_u, hits_v)
    only_v <- setdiff(hits_v, hits_u)

    eid <- if ("id" %in% colnames(edges_df)) as.character(edges_df$id[i]) else paste0(u, "->", v)
    if (length(only_u) < as.integer(min_disjoint) || length(only_v) < as.integer(min_disjoint)) {
      rows[[r_idx]] <- data.frame(
        edge_id = eid, source = u, target = v,
        n_up_disjoint = length(only_u), n_down_disjoint = length(only_v),
        n_shared_excluded = length(shared),
        up_median_bmd = NA_real_, down_median_bmd = NA_real_,
        delta_log10 = NA_real_, ci95_low = NA_real_, ci95_high = NA_real_,
        tol_delta_log10 = round(tol_delta, 4), status = "insufficient_disjoint_genes",
        stringsAsFactors = FALSE
      )
      r_idx <- r_idx + 1L
      next
    }

    lu <- log10(bmd_tbl$bmd[only_u])
    lv <- log10(bmd_tbl$bmd[only_v])
    delta <- stats::median(lv) - stats::median(lu)
    ci <- .bootstrap_diff_medians_ci(lv, lu, n_boot = n_boot, seed = seed + i)
    st <- if (!is.na(ci[1L]) && !is.na(ci[2L]) && ci[1L] >= -tol_delta && ci[2L] >= 0) {
      "concordant"
    } else if (!is.na(ci[2L]) && ci[2L] < -tol_delta) {
      "discordant"
    } else {
      "equivocal"
    }
    rows[[r_idx]] <- data.frame(
      edge_id = eid, source = u, target = v,
      n_up_disjoint = length(only_u), n_down_disjoint = length(only_v),
      n_shared_excluded = length(shared),
      up_median_bmd = round(10^stats::median(lu), 6),
      down_median_bmd = round(10^stats::median(lv), 6),
      delta_log10 = round(delta, 4),
      ci95_low = round(ci[1L], 4),
      ci95_high = round(ci[2L], 4),
      tol_delta_log10 = round(tol_delta, 4),
      status = st,
      stringsAsFactors = FALSE
    )
    r_idx <- r_idx + 1L
  }
  if (length(rows) == 0L) return(empty)
  do.call(rbind, rows)
}

compute_specificity_margin <- function(branch_specific_df, stress_df, bmd_df,
                                       min_genes = 3L, n_boot = 1000L, seed = 42L,
                                       tested_genes_df = NULL) {
  bmd_tbl <- .extract_bmd_lookup(bmd_df, tested_genes_df = tested_genes_df)
  hits_spec   <- .match_gene_df_to_table(branch_specific_df, bmd_tbl)
  hits_stress <- .match_gene_df_to_table(stress_df, bmd_tbl)
  shared      <- intersect(hits_spec, hits_stress)
  only_spec   <- setdiff(hits_spec, hits_stress)
  only_stress <- setdiff(hits_stress, hits_spec)

  if (length(only_spec) < as.integer(min_genes) || length(only_stress) < as.integer(min_genes)) {
    return(list(
      n_specific = length(only_spec), n_stress = length(only_stress),
      n_shared_excluded = length(shared),
      specific_median_bmd = NA_real_, stress_median_bmd = NA_real_,
      margin_log10 = NA_real_, ci95_low = NA_real_, ci95_high = NA_real_,
      selective = FALSE, status = "insufficient_disjoint_genes"
    ))
  }
  lspec   <- log10(bmd_tbl$bmd[only_spec])
  lstress <- log10(bmd_tbl$bmd[only_stress])
  margin  <- stats::median(lstress) - stats::median(lspec)
  ci      <- .bootstrap_diff_medians_ci(lstress, lspec, n_boot = n_boot, seed = seed)
  list(
    n_specific = length(only_spec),
    n_stress = length(only_stress),
    n_shared_excluded = length(shared),
    specific_median_bmd = round(10^stats::median(lspec), 6),
    stress_median_bmd = round(10^stats::median(lstress), 6),
    margin_log10 = round(margin, 4),
    ci95_low = round(ci[1L], 4),
    ci95_high = round(ci[2L], 4),
    selective = isTRUE(!is.na(ci[1L]) && ci[1L] > 0),
    status = "ok"
  )
}
