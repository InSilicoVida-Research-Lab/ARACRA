#!/usr/bin/env Rscript
# ============================================================
#  run_aop.R — Generic Post-Hoc Multi-Endpoint AOP Engine
#
#  Works on any completed DESeq2 folder, DRomics folder (even in
#  separate <run> and <run>_dromics directories), or standalone DE
#  CSV/TSV table. Never sources utils.R (avoids Bioconductor load).
#  Requires only optparse + jsonlite (already bundled in ARACRA),
#  plus ggplot2 if installed (clean base-R PNG fallback otherwise).
# ============================================================

suppressPackageStartupMessages({
  library(optparse)
  library(jsonlite)
})

option_list <- list(
  make_option("--pack",            type = "character", help = "Path to .aop.json pack file"),
  make_option("--deg_dir",         type = "character", default = "", help = "DESeq2 deg_results directory"),
  make_option("--dromics_dir",     type = "character", default = "", help = "DRomics dromics_results directory"),
  make_option("--external_de",     type = "character", default = "", help = "Standalone DE CSV/TSV file"),
  make_option("--outdir",          type = "character", default = ".", help = "Output directory"),
  make_option("--rho",             type = "double",    default = 0.01, help = "Fixed inter-gene correlation (default: 0.01)"),
  make_option("--min_ke_genes",    type = "integer",   default = 5L, help = "Minimum measured genes for assessable KE"),
  make_option("--min_ke_coverage", type = "double",    default = 50.0, help = "Minimum % coverage for assessable KE"),
  make_option("--bmd_min_genes",   type = "integer",   default = 3L, help = "Minimum valid BMD genes per KE"),
  make_option("--bmd_min_coverage",type = "double",    default = 5.0, help = "Minimum % BMD coverage per KE"),
  make_option("--n_boot",          type = "integer",   default = 1000L, help = "Bootstrap iterations for descriptive BMD CIs"),
  make_option("--seed",            type = "integer",   default = 42L, help = "Random seed")
)

opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$pack) || !nzchar(opt$pack) || !file.exists(opt$pack)) {
  stop("Missing or non-existent --pack file: ", opt$pack)
}
if (!nzchar(opt$deg_dir) && !nzchar(opt$dromics_dir) && !nzchar(opt$external_de)) {
  stop("Provide at least one of --deg_dir, --dromics_dir, or --external_de.")
}

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1L]))) else getwd()
aop_utils_path <- file.path(script_dir, "aop_utils.R")
if (!file.exists(aop_utils_path)) stop("Cannot find aop_utils.R at ", aop_utils_path)
source(aop_utils_path)

if (!dir.exists(opt$outdir)) dir.create(opt$outdir, recursive = TRUE)

# Remove prior managed outputs so re-runs (e.g. dropping --dromics_dir) never leave stale files.
managed_outputs <- c(
  "aop_summary.json",
  "aop_ke_activity.csv",
  "aop_branch_activity.csv",
  "aop_ke_overlap.csv",
  "aop_ke_bmd_summary.csv",
  "aop_ker_concordance.csv",
  "aop_specificity_margin.csv",
  "aop_ke_dose_heatmap.png",
  "aop_ke_bmd_forest.png"
)
unlink(file.path(opt$outdir, managed_outputs), force = TRUE)

pack <- jsonlite::fromJSON(opt$pack, simplifyVector = FALSE)
if (is.null(pack$nodes) || length(pack$nodes) == 0L) {
  stop("AOP pack contains no nodes: ", opt$pack)
}

cat("=== ARACRA Generic AOP Interpretation Engine ===\n")
cat("Pack:   ", pack$pack_id, "(", pack$title, ")\n")
cat("rho:    ", opt$rho, "| min_ke_genes:", opt$min_ke_genes,
    "| min_ke_coverage:", opt$min_ke_coverage, "%\n\n")

# ── Unpack branches, measurable KE gene tables, and edges ─────────────────────
branch_labels <- list()
branch_roles  <- list()
branch_map    <- list()
for (b in pack$branches) {
  bid <- as.character(b$id)
  blbl <- if (!is.null(b$label) && nzchar(trimws(as.character(b$label)))) as.character(b$label) else bid
  branch_labels[[bid]] <- blbl
  branch_roles[[bid]]  <- if (!is.null(b$role) && nzchar(trimws(as.character(b$role)))) as.character(b$role) else "specific"
  branch_map[[bid]]    <- character(0)
}

node_meta <- list()
ke_gene_dfs <- list()
ke_gene_lists <- list()
stress_node_ids <- character(0)

for (nd in pack$nodes) {
  nid <- as.character(nd$id)
  if (is.null(nd$label) || length(nd$label) == 0L || is.na(nd$label[1L]) || !nzchar(trimws(as.character(nd$label[1L])))) {
    nd$label <- nid
  }
  if (is.null(nd$node_type) || length(nd$node_type) == 0L || is.na(nd$node_type[1L]) || !nzchar(trimws(as.character(nd$node_type[1L])))) {
    nd$node_type <- "KE"
  }
  if (is.null(nd$layer_role) || length(nd$layer_role) == 0L || is.na(nd$layer_role[1L]) || !nzchar(trimws(as.character(nd$layer_role[1L])))) {
    nd$layer_role <- "specific_mechanism"
  }
  if (is.null(nd$branch_id) || length(nd$branch_id) == 0L || is.na(nd$branch_id[1L]) || !nzchar(trimws(as.character(nd$branch_id[1L])))) {
    nd$branch_id <- "default"
  }
  node_meta[[nid]] <- nd
  bid <- as.character(nd$branch_id)
  if (is.null(branch_labels[[bid]])) branch_labels[[bid]] <- bid
  if (is.null(branch_roles[[bid]]))  branch_roles[[bid]]  <- "specific"
  if (is.null(branch_map[[bid]]))    branch_map[[bid]]    <- character(0)
  is_meas <- isTRUE(nd$transcriptomic_measurable)
  role <- as.character(nd$layer_role)
  if (is_meas) {
    gs <- nd$genes
    if (!is.null(gs) && length(gs) > 0L) {
      btype <- if (!is.null(nd$binding_type)) as.character(nd$binding_type) else "membership"
      rows_list <- lapply(gs, function(g) {
        if (!is.list(g) || is.null(g$gene_symbol) || length(g$gene_symbol) == 0L || is.na(g$gene_symbol[1L])) {
          return(NULL)
        }
        sym <- toupper(trimws(as.character(g$gene_symbol[1L])))
        if (!nzchar(sym)) return(NULL)
        w_raw <- if (!is.null(g$weight) && length(g$weight) > 0L && !is.na(g$weight[1L])) as.numeric(g$weight[1L]) else 1.0
        # Canonical membership sets are strictly unsigned two-sided shift tests.
        w_eff <- if (btype %in% c("regulon", "response_signature")) w_raw else 1.0
        ens_v <- if (!is.null(g$ensembl_id) && length(g$ensembl_id) > 0L &&
                     !is.na(g$ensembl_id[1L]) && nzchar(as.character(g$ensembl_id[1L]))) {
          as.character(g$ensembl_id[1L])
        } else {
          ""
        }
        data.frame(
          gene_symbol = sym,
          ensembl_id  = strip_ensembl_version(ens_v),
          weight      = w_eff,
          stringsAsFactors = FALSE
        )
      })
      rows_list <- Filter(Negate(is.null), rows_list)
      if (length(rows_list) > 0L) {
        gdf <- do.call(rbind, rows_list)
        ke_gene_dfs[[nid]] <- gdf
        ke_gene_lists[[nid]] <- unique(gdf$gene_symbol[nzchar(gdf$gene_symbol)])
        if (role == "general_stress_cytotoxicity") {
          stress_node_ids <- c(stress_node_ids, nid)
        }
        b_role <- branch_roles[[bid]]
        if (role != "general_stress_cytotoxicity" || b_role == "stress_reference") {
          branch_map[[bid]] <- c(branch_map[[bid]], nid)
        }
      }
    }
  }
}
measurable_ids <- names(ke_gene_dfs)

edges_df <- if (!is.null(pack$edges) && length(pack$edges) > 0L) {
  do.call(rbind, lapply(pack$edges, function(e) {
    rel_raw <- e$relationship
    rel_val <- if (!is.null(rel_raw) && length(rel_raw) > 0L && !is.na(rel_raw[1L]) && nzchar(trimws(as.character(rel_raw[1L])))) {
      trimws(as.character(rel_raw[1L]))
    } else {
      "leads_to"
    }
    data.frame(
      id           = if (!is.null(e$id)) as.character(e$id) else paste0(e$source, "->", e$target),
      source       = as.character(e$source),
      target       = as.character(e$target),
      relationship = rel_val,
      stringsAsFactors = FALSE
    )
  }))
} else {
  data.frame(id = character(0), source = character(0), target = character(0),
             relationship = character(0), stringsAsFactors = FALSE)
}

# ── KE overlap matrix (always computed) ───────────────────────────────────────
overlap_df <- compute_ke_overlap_matrix(ke_gene_lists)
utils::write.csv(overlap_df, file.path(opt$outdir, "aop_ke_overlap.csv"), row.names = FALSE)

# ── Load DE contrasts (from --deg_dir or --external_de) ───────────────────────
contrasts <- list()
if (nzchar(opt$deg_dir) && dir.exists(opt$deg_dir)) {
  sum_path <- file.path(opt$deg_dir, "analysis_summary.json")
  sum_obj <- if (file.exists(sum_path)) {
    tryCatch(jsonlite::fromJSON(sum_path, simplifyVector = FALSE), error = function(e) NULL)
  } else NULL

  if (!is.null(sum_obj) && !is.null(sum_obj$dose_contrasts) && length(sum_obj$dose_contrasts) > 0L) {
    for (dc in sum_obj$dose_contrasts) {
      f_cand <- if (!is.null(dc$full_file) && file.exists(file.path(opt$deg_dir, dc$full_file))) {
        file.path(opt$deg_dir, dc$full_file)
      } else if (!is.null(dc$file) && file.exists(file.path(opt$deg_dir, dc$file))) {
        file.path(opt$deg_dir, dc$file)
      } else ""
      if (nzchar(f_cand)) {
        d_num <- suppressWarnings(as.numeric(dc$dose))
        cid <- if (!is.null(dc$contrast_id)) as.character(dc$contrast_id) else as.character(dc$group)
        clbl <- if (!is.null(dc$dose_label)) as.character(dc$dose_label) else cid
        contrasts[[length(contrasts) + 1L]] <- list(
          contrast_id = cid, label = clbl, dose = d_num,
          df = read_delim_auto(f_cand), source_file = basename(f_cand)
        )
      }
    }
  }

  if (length(contrasts) == 0L) {
    full_dose_files <- sort(list.files(opt$deg_dir, pattern = "^Dose_Full_.*\\.csv$", full.names = TRUE))
    deg_dose_files  <- sort(list.files(opt$deg_dir, pattern = "^Dose_DEG_.*\\.csv$", full.names = TRUE))
    pick_files <- if (length(full_dose_files) > 0L) full_dose_files else deg_dose_files
    if (length(pick_files) > 0L) {
      for (fp in pick_files) {
        bn <- basename(fp)
        stem <- sub("^Dose_(Full|DEG)_", "", sub("\\.csv$", "", bn))
        num_str <- sub("uM$", "", sub("^Treated_", "", stem))
        d_num <- suppressWarnings(as.numeric(gsub("p", ".", num_str)))
        contrasts[[length(contrasts) + 1L]] <- list(
          contrast_id = stem, label = stem, dose = d_num,
          df = read_delim_auto(fp), source_file = bn
        )
      }
    } else {
      all_cand <- file.path(opt$deg_dir, "All_Results_Full.csv")
      if (!file.exists(all_cand)) all_cand <- file.path(opt$deg_dir, "All_Results.csv")
      if (file.exists(all_cand)) {
        contrasts[[1L]] <- list(
          contrast_id = "All_Results", label = "All_Results (overall)", dose = NA_real_,
          df = read_delim_auto(all_cand), source_file = basename(all_cand)
        )
      }
    }
  }
} else if (nzchar(opt$external_de) && file.exists(opt$external_de)) {
  ext_df <- read_delim_auto(opt$external_de)
  grp_col <- intersect(c("sample", "contrast_id", "contrast", "condition"), colnames(ext_df))
  if (length(grp_col) > 0L) {
    gc <- grp_col[1L]
    g_chr <- trimws(as.character(ext_df[[gc]]))
    valid_g <- unique(g_chr[!is.na(g_chr) & nzchar(g_chr)])
    for (gv in valid_g) {
      sub_e <- ext_df[which(g_chr == gv), , drop = FALSE]
      if (nrow(sub_e) == 0L) next
      d_val <- if ("dose" %in% colnames(sub_e)) suppressWarnings(as.numeric(sub_e$dose[1L])) else NA_real_
      contrasts[[length(contrasts) + 1L]] <- list(
        contrast_id = gv, label = gv, dose = d_val,
        df = sub_e, source_file = basename(opt$external_de)
      )
    }
  } else {
    contrasts[[1L]] <- list(
      contrast_id = "External_DE", label = basename(opt$external_de), dose = NA_real_,
      df = ext_df, source_file = basename(opt$external_de)
    )
  }
}

# Sort contrasts numerically by dose when available
if (length(contrasts) > 1L) {
  d_ord <- vapply(contrasts, function(x) if (is.na(x$dose)) Inf else x$dose, numeric(1))
  contrasts <- contrasts[order(d_ord)]
}

# ── Score KEs across contrasts ────────────────────────────────────────────────
ke_activity_df <- data.frame(stringsAsFactors = FALSE)
branch_activity_df <- data.frame(stringsAsFactors = FALSE)
de_performed <- FALSE

if (length(contrasts) > 0L && length(measurable_ids) > 0L) {
  cat("Scoring", length(measurable_ids), "measurable KEs across", length(contrasts), "contrast(s)...\n")
  all_rows <- list()
  univ_cache <- list()
  r_i <- 1L
  for (c_obj in contrasts) {
    if (!is.data.frame(c_obj$df) || nrow(c_obj$df) == 0L) {
      warning("Skipping empty DE contrast: ", c_obj$contrast_id)
      next
    }
    de_univ <- tryCatch(prepare_de_universe(c_obj$df), error = function(e) {
      warning("Skipping contrast '", c_obj$contrast_id, "': ", conditionMessage(e))
      NULL
    })
    if (is.null(de_univ) || nrow(de_univ) == 0L) next
    univ_cache[[c_obj$contrast_id]] <- de_univ
    for (nid in measurable_ids) {
      nd <- node_meta[[nid]]
      btype <- if (!is.null(nd$binding_type)) as.character(nd$binding_type) else "membership"
      matched <- match_ke_genes(ke_gene_dfs[[nid]], de_univ)
      sc <- score_ke_camera_ols(
        de_univ$z_stat, matched$idx, matched$weights, matched$n_defined,
        rho = opt$rho, min_genes = opt$min_ke_genes, min_coverage = opt$min_ke_coverage,
        gene_names = matched$gene_names
      )
      all_rows[[r_i]] <- data.frame(
        contrast_id   = c_obj$contrast_id,
        contrast_label = c_obj$label,
        dose          = c_obj$dose,
        node_id       = nid,
        node_label    = as.character(nd$label),
        node_type     = as.character(nd$node_type),
        branch_id     = as.character(nd$branch_id),
        layer_role    = as.character(nd$layer_role),
        binding_type  = btype,
        universe_size = nrow(de_univ),
        n_defined     = as.integer(sc$n_defined),
        n_measured    = as.integer(sc$n_measured),
        coverage_pct  = sc$coverage_pct,
        assessable    = isTRUE(sc$assessable),
        status        = sc$status,
        delta         = if (is.na(sc$delta)) NA_real_ else round(sc$delta, 5),
        se            = if (is.na(sc$se)) NA_real_ else round(sc$se, 5),
        t_stat        = if (is.na(sc$t_stat)) NA_real_ else round(sc$t_stat, 4),
        p_value       = sc$p_value,
        p_rho_0       = sc$p_rho_0,
        p_rho_005     = sc$p_rho_005,
        df            = sc$df,
        top_drivers   = sc$top_drivers,
        stringsAsFactors = FALSE
      )
      r_i <- r_i + 1L
    }
  }
  if (length(all_rows) > 0L) {
    ke_activity_df <- do.call(rbind, all_rows)
    # BH adjustment across ALL assessable (KE x contrast) tests in this pack
    ke_activity_df$padj <- adjust_assessable_bh(ke_activity_df$p_value, ke_activity_df$assessable)
    ke_activity_df$active <- !is.na(ke_activity_df$padj) & ke_activity_df$padj <= 0.05
    utils::write.csv(ke_activity_df, file.path(opt$outdir, "aop_ke_activity.csv"), row.names = FALSE)

    b_rows <- list()
    for (c_idx in seq_along(contrasts)) {
      c_obj <- contrasts[[c_idx]]
      if (!(c_obj$contrast_id %in% names(univ_cache))) next
      sub_ke <- ke_activity_df[ke_activity_df$contrast_id == c_obj$contrast_id, , drop = FALSE]
      bs <- summarize_branches(
        sub_ke, ke_gene_dfs, branch_map, univ_cache[[c_obj$contrast_id]],
        rho = opt$rho, min_genes = opt$min_ke_genes, min_coverage = opt$min_ke_coverage
      )
      if (nrow(bs) > 0L) {
        bs$contrast_id <- c_obj$contrast_id
        bs$dose <- c_obj$dose
        b_rows[[length(b_rows) + 1L]] <- bs
      }
    }
    if (length(b_rows) > 0L) {
      branch_activity_df <- do.call(rbind, b_rows)
      # Adjust across ALL (branch x contrast) tests, matching ke_activity_df$padj
      branch_activity_df$union_padj <- adjust_assessable_bh(
        branch_activity_df$union_p_value, branch_activity_df$union_assessable
      )
      utils::write.csv(branch_activity_df, file.path(opt$outdir, "aop_branch_activity.csv"), row.names = FALSE)
    }
    de_performed <- TRUE
  }
}

# ── DRomics KE BMD, Direct Disjoint KER Concordance & Specificity Margin ──────
bmd_performed <- FALSE
ke_bmd_df <- data.frame(stringsAsFactors = FALSE)
ker_df <- data.frame(stringsAsFactors = FALSE)
spec_df <- data.frame(stringsAsFactors = FALSE)

bmd_path <- if (nzchar(opt$dromics_dir)) file.path(opt$dromics_dir, "bmd_results.csv") else ""
if (nzchar(bmd_path) && file.exists(bmd_path) && length(measurable_ids) > 0L) {
  cat("Evaluating DRomics KE BMDs, direct disjoint KER concordance & specificity margins...\n")
  bmd_raw <- read_delim_auto(bmd_path)
  tg_path <- file.path(opt$dromics_dir, "tested_genes.csv")
  tested_df <- if (file.exists(tg_path)) read_delim_auto(tg_path) else NULL

  doses_val <- NULL
  dr_sum_path <- file.path(opt$dromics_dir, "dromics_summary.json")
  if (file.exists(dr_sum_path)) {
    dr_sum <- tryCatch(jsonlite::fromJSON(dr_sum_path, simplifyVector = TRUE), error = function(e) NULL)
    if (!is.null(dr_sum$tested_doses)) doses_val <- as.numeric(dr_sum$tested_doses)
  }

  ke_bmd_df <- compute_ke_bmd_summary(
    bmd_raw, ke_gene_dfs, tested_genes_df = tested_df,
    min_genes = opt$bmd_min_genes, min_coverage = opt$bmd_min_coverage,
    n_boot = opt$n_boot, seed = opt$seed
  )
  ke_bmd_df$node_label <- vapply(ke_bmd_df$node_id, function(x) as.character(node_meta[[x]]$label), character(1))
  ke_bmd_df$branch_id  <- vapply(ke_bmd_df$node_id, function(x) as.character(node_meta[[x]]$branch_id), character(1))
  ke_bmd_df$layer_role <- vapply(ke_bmd_df$node_id, function(x) as.character(node_meta[[x]]$layer_role), character(1))
  utils::write.csv(ke_bmd_df, file.path(opt$outdir, "aop_ke_bmd_summary.csv"), row.names = FALSE)

  ker_df <- evaluate_direct_ker_concordance(
    edges_df, measurable_ids, ke_gene_dfs, bmd_raw,
    dose_values = doses_val, min_disjoint = opt$bmd_min_genes,
    n_boot = opt$n_boot, seed = opt$seed + 100L,
    tested_genes_df = tested_df
  )
  utils::write.csv(ker_df, file.path(opt$outdir, "aop_ker_concordance.csv"), row.names = FALSE)

  # Specificity margin per non-stress branch against the pre-declared stress union
  if (length(stress_node_ids) > 0L) {
    stress_union <- unique(do.call(rbind, lapply(stress_node_ids, function(sid) {
      d <- ke_gene_dfs[[sid]]
      d[, c("gene_symbol", "ensembl_id"), drop = FALSE]
    })))
    sp_rows <- list()
    for (bid in names(branch_map)) {
      b_role <- branch_roles[[bid]]
      if (!is.null(b_role) && b_role == "stress_reference") next
      spec_nodes <- setdiff(branch_map[[bid]], stress_node_ids)
      spec_nodes <- spec_nodes[vapply(spec_nodes, function(nid) {
        r <- node_meta[[nid]]$layer_role
        !is.null(r) && as.character(r) %in% c("specific_mechanism", "adaptive_response")
      }, logical(1))]
      if (length(spec_nodes) == 0L) next
      spec_union <- unique(do.call(rbind, lapply(spec_nodes, function(nid) {
        d <- ke_gene_dfs[[nid]]
        d[, c("gene_symbol", "ensembl_id"), drop = FALSE]
      })))
      sm <- compute_specificity_margin(
        spec_union, stress_union, bmd_raw,
        min_genes = opt$bmd_min_genes, n_boot = opt$n_boot, seed = opt$seed + 200L + length(sp_rows),
        tested_genes_df = tested_df
      )
      sp_rows[[length(sp_rows) + 1L]] <- data.frame(
        branch_id = bid,
        branch_label = as.character(branch_labels[[bid]]),
        n_specific = as.integer(sm$n_specific),
        n_stress = as.integer(sm$n_stress),
        n_shared_excluded = as.integer(sm$n_shared_excluded),
        specific_median_bmd = sm$specific_median_bmd,
        stress_median_bmd = sm$stress_median_bmd,
        margin_log10 = sm$margin_log10,
        ci95_low = sm$ci95_low,
        ci95_high = sm$ci95_high,
        selective = isTRUE(sm$selective),
        status = sm$status,
        stringsAsFactors = FALSE
      )
    }
    if (length(sp_rows) > 0L) {
      spec_df <- do.call(rbind, sp_rows)
      utils::write.csv(spec_df, file.path(opt$outdir, "aop_specificity_margin.csv"), row.names = FALSE)
    }
  }
  bmd_performed <- TRUE
}

# ── Publication PNG Plots (ggplot2 preferred, base-R fallback) ────────────────
has_gg <- requireNamespace("ggplot2", quietly = TRUE)

if (de_performed && nrow(ke_activity_df) > 0L) {
  hm_path <- file.path(opt$outdir, "aop_ke_dose_heatmap.png")
  tryCatch({
    df_p <- ke_activity_df
    # Disambiguate duplicate contrast labels or node labels so tiles never collide
    uniq_c <- unique(df_p[, c("contrast_id", "contrast_label"), drop = FALSE])
    dup_cl <- duplicated(uniq_c$contrast_label) | duplicated(uniq_c$contrast_label, fromLast = TRUE)
    c_disp <- setNames(
      ifelse(dup_cl, paste0(uniq_c$contrast_label, " [", uniq_c$contrast_id, "]"), uniq_c$contrast_label),
      uniq_c$contrast_id
    )
    uniq_n <- unique(df_p[, c("node_id", "node_label"), drop = FALSE])
    dup_nl <- duplicated(uniq_n$node_label) | duplicated(uniq_n$node_label, fromLast = TRUE)
    n_disp <- setNames(
      ifelse(dup_nl, paste0(uniq_n$node_label, " [", uniq_n$node_id, "]"), uniq_n$node_label),
      uniq_n$node_id
    )
    df_p$c_plot <- unname(c_disp[df_p$contrast_id])
    df_p$n_plot <- unname(n_disp[df_p$node_id])

    if (has_gg) {
      df_p$c_plot_f <- factor(df_p$c_plot, levels = unique(df_p$c_plot))
      df_p$n_plot_f <- factor(df_p$n_plot, levels = rev(unique(df_p$n_plot)))
      df_p$fill_val <- ifelse(df_p$assessable, df_p$delta, NA_real_)
      df_p$mark <- ifelse(!df_p$assessable, "NA",
                          ifelse(!is.na(df_p$padj) & df_p$padj <= 0.05, "*", ""))
      p_hm <- ggplot2::ggplot(df_p, ggplot2::aes(x = c_plot_f, y = n_plot_f, fill = fill_val)) +
        ggplot2::geom_tile(color = "white", linewidth = 0.5) +
        ggplot2::geom_text(ggplot2::aes(label = mark), size = 4, color = "#111827") +
        ggplot2::scale_fill_gradient2(low = "#2563eb", mid = "#f8fafc", high = "#dc2626",
                                      midpoint = 0, na.value = "#e5e7eb", name = "Delta (z)") +
        ggplot2::labs(
          title = paste("AOP Key Event Activity —", pack$title),
          subtitle = sprintf("Competitive VIF-adjusted OLS/cameraPR (rho = %.3f) | * BH padj <= 0.05 | NA = unassessable", opt$rho),
          x = "Contrast / Dose", y = ""
        ) +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
                       panel.grid = ggplot2::element_blank())
      ggplot2::ggsave(hm_path, p_hm, width = 10, height = max(4.5, 0.45 * length(measurable_ids) + 2.0), dpi = 200)
    } else {
      grDevices::png(hm_path, width = 1200, height = 700, res = 130)
      c_ids <- unique(df_p$c_plot)
      n_ids <- unique(df_p$n_plot)
      mat <- matrix(NA_real_, nrow = length(n_ids), ncol = length(c_ids), dimnames = list(n_ids, c_ids))
      for (i in seq_len(nrow(df_p))) {
        if (isTRUE(df_p$assessable[i])) {
          mat[df_p$n_plot[i], df_p$c_plot[i]] <- df_p$delta[i]
        }
      }
      lim <- max(abs(mat), na.rm = TRUE)
      if (!is.finite(lim) || lim == 0) lim <- 1.0
      cols <- grDevices::colorRampPalette(c("#2563eb", "#f8fafc", "#dc2626"))(61)
      graphics::par(mar = c(6, 14, 4, 2))
      graphics::image(seq_len(ncol(mat)), seq_len(nrow(mat)), t(mat[nrow(mat):1, , drop = FALSE]),
                      col = cols, zlim = c(-lim, lim), axes = FALSE, xlab = "", ylab = "",
                      main = paste("AOP Key Event Activity —", pack$title))
      graphics::axis(1, at = seq_len(ncol(mat)), labels = colnames(mat), las = 2, cex.axis = 0.8)
      graphics::axis(2, at = seq_len(nrow(mat)), labels = rev(rownames(mat)), las = 1, cex.axis = 0.8)
      grDevices::dev.off()
    }
  }, error = function(e) {
    warning("Heatmap plot failed: ", conditionMessage(e))
    if (grDevices::dev.cur() > 1L) grDevices::dev.off()
    if (file.exists(hm_path)) unlink(hm_path)
  })
}

if (bmd_performed && nrow(ke_bmd_df) > 0L) {
  bmd_plot_df <- ke_bmd_df[ke_bmd_df$passes_gate & !is.na(ke_bmd_df$median_bmd), , drop = FALSE]
  if (nrow(bmd_plot_df) > 0L) {
    fp_path <- file.path(opt$outdir, "aop_ke_bmd_forest.png")
    tryCatch({
      bmd_plot_df <- bmd_plot_df[order(bmd_plot_df$median_bmd), , drop = FALSE]
      dup_bl <- duplicated(bmd_plot_df$node_label) | duplicated(bmd_plot_df$node_label, fromLast = TRUE)
      bmd_plot_df$plot_label <- ifelse(dup_bl, paste0(bmd_plot_df$node_label, " [", bmd_plot_df$node_id, "]"), bmd_plot_df$node_label)
      bmd_plot_df$node_label_f <- factor(bmd_plot_df$plot_label, levels = rev(unique(bmd_plot_df$plot_label)))
      if (has_gg) {
        p_fp <- ggplot2::ggplot(bmd_plot_df, ggplot2::aes(x = median_bmd, y = node_label_f, color = branch_id)) +
          ggplot2::geom_errorbar(
            ggplot2::aes(xmin = ifelse(is.na(ci95_low_bmd), median_bmd, ci95_low_bmd),
                         xmax = ifelse(is.na(ci95_high_bmd), median_bmd, ci95_high_bmd)),
            width = 0.25, linewidth = 0.8, orientation = "y"
          ) +
          ggplot2::geom_point(size = 3.2) +
          ggplot2::scale_x_log10() +
          ggplot2::labs(
            title = paste("AOP Key Event BMD Progression —", pack$title),
            subtitle = "Median BMD (ratio_pass genes) with descriptive gene-bootstrap 95% CI",
            x = "BMD (log10 scale)", y = "", color = "Branch"
          ) +
          ggplot2::theme_minimal(base_size = 11)
        ggplot2::ggsave(fp_path, p_fp, width = 10, height = max(4.2, 0.45 * nrow(bmd_plot_df) + 1.8), dpi = 200)
      } else {
        grDevices::png(fp_path, width = 1100, height = 650, res = 130)
        graphics::par(mar = c(5, 14, 4, 2))
        y_pos <- rev(seq_len(nrow(bmd_plot_df)))
        x_lo <- ifelse(is.na(bmd_plot_df$ci95_low_bmd), bmd_plot_df$median_bmd, bmd_plot_df$ci95_low_bmd)
        x_hi <- ifelse(is.na(bmd_plot_df$ci95_high_bmd), bmd_plot_df$median_bmd, bmd_plot_df$ci95_high_bmd)
        graphics::plot(bmd_plot_df$median_bmd, y_pos, log = "x",
                       xlim = range(c(x_lo, x_hi), na.rm = TRUE),
                       ylim = c(0.5, nrow(bmd_plot_df) + 0.5),
                       pch = 19, cex = 1.4, yaxt = "n", ylab = "", xlab = "BMD (log10 scale)",
                       main = paste("AOP Key Event BMD Progression —", pack$title))
        graphics::segments(x_lo, y_pos, x_hi, y_pos, lwd = 2)
        graphics::axis(2, at = y_pos, labels = bmd_plot_df$plot_label, las = 1, cex.axis = 0.8)
        grDevices::dev.off()
      }
    }, error = function(e) {
      warning("BMD forest plot failed: ", conditionMessage(e))
      if (grDevices::dev.cur() > 1L) grDevices::dev.off()
      if (file.exists(fp_path)) unlink(fp_path)
    })
  }
}

# ── Summary JSON ──────────────────────────────────────────────────────────────
summary_obj <- list(
  pack_id           = as.character(pack$pack_id),
  pack_version      = if (!is.null(pack$pack_version)) as.character(pack$pack_version) else "1.0.0",
  pack_title        = as.character(pack$title),
  endpoint_category = as.character(pack$endpoint_category),
  is_template       = isTRUE(pack$is_template),
  inputs = list(
    deg_dir     = opt$deg_dir,
    dromics_dir = opt$dromics_dir,
    external_de = opt$external_de
  ),
  disclaimer        = paste(
    "Exploratory mechanistic interpretation only.",
    "Does not establish causal Key Event occurrence, shared mode of action, or regulatory classification.",
    "Activity statistics depend on curated gene sets and fixed inter-gene correlation rho."
  ),
  parameters = list(
    rho              = opt$rho,
    min_ke_genes     = as.integer(opt$min_ke_genes),
    min_ke_coverage  = opt$min_ke_coverage,
    bmd_min_genes    = as.integer(opt$bmd_min_genes),
    bmd_min_coverage = opt$bmd_min_coverage,
    n_boot           = as.integer(opt$n_boot),
    seed             = as.integer(opt$seed)
  ),
  de_performed       = de_performed,
  bmd_performed      = bmd_performed,
  n_contrasts        = length(contrasts),
  n_nodes_total      = length(pack$nodes),
  n_nodes_measurable = length(measurable_ids),
  n_kes_assessable   = if (de_performed) sum(ke_activity_df$assessable, na.rm = TRUE) else 0L,
  n_kes_active       = if (de_performed) sum(ke_activity_df$active, na.rm = TRUE) else 0L,
  n_kes_bmd_pass     = if (bmd_performed) sum(ke_bmd_df$passes_gate, na.rm = TRUE) else 0L,
  n_kers_concordant  = if (bmd_performed && nrow(ker_df) > 0L) sum(ker_df$status == "concordant", na.rm = TRUE) else 0L,
  n_kers_discordant  = if (bmd_performed && nrow(ker_df) > 0L) sum(ker_df$status == "discordant", na.rm = TRUE) else 0L,
  n_branches_selective = if (bmd_performed && nrow(spec_df) > 0L) sum(spec_df$selective, na.rm = TRUE) else 0L,
  doses              = if (de_performed) as.list(unname(vapply(contrasts, function(x) x$dose, numeric(1)))) else list(),
  specificity_margins = if (bmd_performed && nrow(spec_df) > 0L) lapply(seq_len(nrow(spec_df)), function(i) as.list(spec_df[i, ])) else list()
)

jsonlite::write_json(
  summary_obj, file.path(opt$outdir, "aop_summary.json"),
  pretty = TRUE, auto_unbox = TRUE, na = "null"
)

cat("\n=== AOP Analysis Complete ===\n")
cat("Outputs written to:", opt$outdir, "\n")
