#!/usr/bin/env Rscript
# ============================================================
#  run_dromics.R — DRomics/BMD dose-response analysis (Phase 2)
#  Runs AFTER user reviews QC and confirms exclusions.
#
#  IMPORTANT — batch correction policy:
#    Batch correction is applied ONLY for PCA visualisation.
#    DRomics always receives RAW integer counts and performs
#    its own VST/rlog transformation internally via RNAseqdata().
# ============================================================

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option("--counts",          type = "character", help = "Count matrix file"),
  make_option("--metadata",        type = "character", help = "Metadata file"),
  make_option("--treatment",       type = "character", help = "Treatment name"),
  make_option("--control",         type = "character", help = "Control name"),
  make_option("--outdir",          type = "character", default = "."),
  make_option("--fdr",             type = "double",    default = 0.05),
  make_option("--criterion",       type = "character", default = "AICc"),
  make_option("--bmd",             type = "logical",   default = TRUE),
  make_option("--bootstrap",       type = "logical",   default = FALSE),
  make_option("--select_method",   type = "character", default = "quadratic",
              help = "Gene selection method: quadratic, linear, or ANOVA"),
  make_option("--transfo_method",  type = "character", default = "auto",
              help = "Transformation: auto (vst/rlog by sample count), vst, or rlog"),
  make_option("--bmd_z",           type = "double",    default = 1.0,
              help = "BMD z-value (signal-to-noise ratio threshold)"),
  make_option("--bmd_x",           type = "double",    default = 10.0,
              help = "BMD x-value (percent change threshold)"),
  make_option("--niter",           type = "integer",   default = 1000L,
              help = "Bootstrap iterations for BMD confidence intervals (matches app/README default)"),
  make_option("--exclude_samples", type = "character", default = NULL),
  make_option("--bmdu_bmdl_ratio", type = "double",    default = 40,
              help = "BMDU/BMDL ratio threshold (NTP=40, EFSA=50)"),
  make_option("--fold_change_min", type = "double",    default = 0,
              help = "Min absolute VST/rlog difference (approx log2FC) for gene pre-filter (0=disabled, NTP recommends ~1.5 FC = 0.585)"),
  make_option("--bmd_max_dose_filter", type = "logical", default = TRUE,
              help = "Remove genes with BMD > highest tested dose (NTP 2018)"),
  make_option("--bmd_extrap_factor",   type = "double",  default = 10,
              help = "Flag genes with BMD < lowest_dose / this factor (NTP 2018)"),
  make_option("--bmd_extrap_filter",   type = "logical", default = FALSE,
              help = paste("Also REMOVE extrapolated genes from the tPOD gene set.",
                           "FALSE (default) = flag only, matching published ARACRA runs;",
                           "TRUE = drop them, which raises the low-end tPOD estimates.")),
  make_option("--pathway_min_coverage", type = "double", default = 20.0,
              help = paste("Minimum coverage (%) a gene set must have to be eligible for the",
                           "coverage-gated tPOD (a second method reported alongside the NTP",
                           "2018 one, not a replacement for it -- see pathway_credible in",
                           "tpod_methods). Does not affect the primary NTP 2018 tPOD.")),
  make_option("--cpm_thresh",          type = "double",   default = 1.0,
              help = "Minimum CPM per gene in at least min_prop of a dose group"),
  make_option("--min_prop",            type = "double",   default = 0.75,
              help = "Minimum proportion of samples in a dose group meeting cpm_thresh"),
  make_option("--read_thresh",         type = "integer",  default = 0L,
              help = "Min total reads per sample (0=disabled; default 0 for TempO-Seq compatibility)"),
  make_option("--use_msigdb",          type = "logical",  default = TRUE,
              help = "Include MSigDB collections (Hallmark + C2) in pathway tPOD"),
  make_option("--include_c2_cgp",      type = "logical",  default = FALSE,
              help = "Include MSigDB C2:CGP perturbation sets in pathway tPOD (default FALSE)"),
  make_option("--pathway_universe",    type = "character", default = "measured",
              help = "Pathway size denominator: 'measured' (genes present in the input count matrix/panel) or 'genome'"),
  make_option("--batch_adjust",        type = "logical",  default = FALSE,
              help = "Apply VST + limma::removeBatchEffect before DRomics continuousomicdata()"),
  make_option("--n_cores",             type = "integer",  default = 0L,
              help = "CPU cores for parallel bootstrap (0 = auto-detect)")
)

opt <- parse_args(OptionParser(option_list = option_list))
if (!(opt$pathway_universe %in% c("measured", "genome"))) {
  stop("Invalid --pathway_universe '", opt$pathway_universe, "'. Must be 'measured' or 'genome'.")
}

# Source shared utilities
script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
utils_path <- file.path(script_dir, "utils.R")
if (!file.exists(utils_path)) utils_path <- file.path(getwd(), "utils.R")
if (!file.exists(utils_path)) stop("Cannot find utils.R")
source(utils_path)

suppressPackageStartupMessages({
  library(ggplot2); library(ggrepel); library(org.Hs.eg.db)
  library(DRomics); library(parallel); library(AnnotationDbi)
  if (requireNamespace("GO.db", quietly = TRUE)) library(GO.db)
})

# ── DRomics defensive patch: NA-safe Gaussian out-of-range checks ───────────
# DRomics 2.6.3's f{L}Gauss{4,5}poutofrange() helpers divide by the fitted
# model's 'f' parameter to locate the curve's extremum. When f ~= 0 — which
# DRomics itself fits as a normal, enabled-by-default candidate model
# (enablesfequal0inGP/enablesfequal0inLGP) — that division produces NaN,
# which becomes a bare NA "success" flag and crashes drcfit() outright for
# the WHOLE gene set: "Error in if ((!Gauss4psucces) && (!Gauss5psucces)) :
# missing value where TRUE/FALSE needed". Reproduced deterministically on
# real hg38 RNA-seq data (2026-09-17) — same gene, same model, every run;
# confirmed present in the current CRAN release (2.6.3 is both installed
# and latest), so there is no version bump that fixes it.
#
# Fix: wrap the four helpers so a NaN/NA result is treated as "out of range"
# — the conservative reading already implied by the function's job: an
# indeterminate check can't certify the fit is IN range, so reject that one
# candidate model for that one gene instead of crashing every gene's fit.
# No other behavior changes; every gene that fit fine before still does.
.na_safe_outofrange <- function(fn) {
  force(fn)  # must force here: an unforced promise re-evaluates get(nm, ...)
             # using nm's value AFTER the loop below finishes, not per-iteration
             # — every patched function ends up calling the last one, which
             # calls itself, infinitely. (Caught by testing before this shipped.)
  function(fit, signalmin, signalmax) {
    out <- fn(fit, signalmin, signalmax)
    if (length(out) != 1 || is.na(out)) TRUE else out
  }
}
for (.nm in c("fGauss4poutofrange", "fGauss5poutofrange",
              "fLGauss4poutofrange", "fLGauss5poutofrange")) {
  if (exists(.nm, envir = asNamespace("DRomics"), inherits = FALSE)) {
    assignInNamespace(.nm, .na_safe_outofrange(get(.nm, envir = asNamespace("DRomics"),
                                                     inherits = FALSE)),
                       ns = "DRomics")
  }
}
rm(.nm)

if (!dir.exists(opt$outdir)) dir.create(opt$outdir, recursive = TRUE)

cat("=== DRomics/BMD Analysis ===\n")
cat("Treatment:", opt$treatment, "\n")
cat("Control:  ", opt$control, "\n\n")

# ── Load & prepare ─────────────────────────────────────────────────────────────
counts_mat    <- read_count_matrix(opt$counts)
metadata_full <- load_metadata(opt$metadata)
metadata_full <- validate_metadata_columns(metadata_full, require_dose = TRUE)

trt_name  <- trimws(as.character(opt$treatment))
ctrl_name <- trimws(as.character(opt$control))

meta_sub <- metadata_full[metadata_full$Treatment %in% c(trt_name, ctrl_name), , drop = FALSE]
if (nrow(meta_sub) == 0) {
  stop("No metadata rows matched treatment='", trt_name, "' or control='", ctrl_name, "'.")
}

is_ctrl <- classify_control(meta_sub, ctrl_name)
meta_sub$dose_numeric <- ifelse(is_ctrl, 0, suppressWarnings(as.numeric(as.character(meta_sub$Dose))))
if (any(is.na(meta_sub$dose_numeric))) {
  stop("Non-numeric or missing Dose values found for treated samples in DRomics metadata.")
}
meta_sub$dose_group <- paste0("dose_", meta_sub$dose_numeric)
meta_sub$condition  <- ifelse(is_ctrl, "Control", paste0("Dose_", as.character(meta_sub$Dose)))
rownames(meta_sub)  <- meta_sub$Sample_Name

# ── Step 1: align & filter on RAW counts ──────────────────────────────────────
aligned  <- align_samples(counts_mat, meta_sub, opt$exclude_samples)
filtered <- filter_samples_and_genes(
  aligned$counts, aligned$meta,
  read_thresh = opt$read_thresh,
  group_col   = "dose_group",
  cpm_thresh  = opt$cpm_thresh,
  min_prop    = opt$min_prop
)

# ── Step 2: batch correction FOR PCA VISUALISATION ONLY ───────────────────────
# bc$counts must NEVER be passed to DRomics.
# RNAseqdata() expects raw integer counts and applies VST/rlog internally
# (unless --batch_adjust TRUE requests VST + limma::removeBatchEffect -> continuousomicdata).
has_batch           <- "Batch" %in% colnames(filtered$meta) &&
                        nlevels(as.factor(filtered$meta$Batch)) > 1
batch_corrected_pca <- FALSE

if (has_batch) {
  bc <- apply_batch_correction(filtered$counts, filtered$meta,
                                group_col = "dose_group")
  batch_corrected_pca <- bc$corrected
  # PCA outlier detection on batch-corrected data (visualisation clarity only)
  pca_result <- detect_pca_outliers(
    bc$counts, filtered$meta, opt$outdir,
    group_col       = "condition",
    batch_corrected = batch_corrected_pca
  )
  if (batch_corrected_pca) {
    cat("Note: PCA used batch-corrected counts for visualisation only.\n")
    cat("DRomics will receive RAW counts (or VST+limma if --batch_adjust TRUE).\n\n")
  }
} else {
  # No batch — PCA on raw counts directly
  pca_result <- detect_pca_outliers(
    filtered$counts, filtered$meta, opt$outdir,
    group_col       = "condition",
    batch_corrected = FALSE
  )
}

# ── Step 3: RAW counts → DRomics ──────────────────────────────────────────────
final_counts <- filtered$counts   # always raw integer counts
final_meta   <- filtered$meta

cat("Final:", ncol(final_counts), "samples |", nrow(final_counts), "genes\n")
cat("Doses:", paste(sort(unique(final_meta$dose_numeric)), collapse = ", "), "\n")
cat("Confirming: DRomics input is RAW counts (", nrow(final_counts), "genes x",
    ncol(final_counts), "samples)\n\n")

# Gene symbol mapping
gene_ids     <- rownames(final_counts)
gene_symbols <- resolve_gene_symbols(gene_ids, count_matrix = counts_mat)
mapped_ens   <- gene_ids
non_ensg_all <- !grepl("^ENSG", gene_ids)
if (any(non_ensg_all) && requireNamespace("AnnotationDbi", quietly = TRUE) &&
    requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  sym_map_all <- tryCatch(
    AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
                          keys = unique(gene_ids[non_ensg_all]),
                          column = "ENSEMBL", keytype = "SYMBOL", multiVals = "first"),
    error = function(e) NULL
  )
  if (!is.null(sym_map_all)) {
    hit_m <- sym_map_all[gene_ids[non_ensg_all]]
    mapped_ens[non_ensg_all] <- ifelse(!is.na(hit_m) & nzchar(hit_m), as.character(hit_m), gene_ids[non_ensg_all])
  }
}
gene_map     <- data.frame(ensembl_id        = gene_ids,
                           mapped_ensembl_id = mapped_ens,
                           gene_symbol       = gene_symbols,
                           stringsAsFactors  = FALSE)
write.csv(gene_map, file.path(opt$outdir, "tested_genes.csv"), row.names = FALSE)

# ── DRomics ────────────────────────────────────────────────────────────────────
# Verify sample ordering is consistent between counts and metadata
stopifnot("Column/row order mismatch before DRomics" =
            identical(colnames(final_counts), rownames(final_meta)))

dose_vec   <- as.numeric(as.character(final_meta$dose_numeric))
samp_names <- rownames(final_meta)

cat("dose_vec length:", length(dose_vec), "| ncol:", ncol(final_counts), "\n")
stopifnot(length(dose_vec) == ncol(final_counts))
cat("Selection method:", opt$select_method, "\n")

batch_adjusted_dromics <- FALSE
o <- NULL

if (isTRUE(opt$batch_adjust) && has_batch) {
  batch_chk <- check_batch_confounding(final_meta, "dose_group")
  if (!batch_chk$usable) {
    warning(sprintf(
      "Cannot apply limma::removeBatchEffect for DRomics: %s — falling back to unadjusted RNAseqdata()",
      batch_chk$reason
    ))
  } else if (!requireNamespace("limma", quietly = TRUE)) {
    warning("limma package not installed — cannot apply --batch_adjust; falling back to unadjusted RNAseqdata()")
  } else {
    cat("Applying VST + limma::removeBatchEffect() -> DRomics::continuousomicdata()...\n")
    o_adj <- tryCatch({
      dds_vst <- DESeqDataSetFromMatrix(countData = final_counts, colData = final_meta, design = ~1)
      vst_mat <- assay(safe_vst(dds_vst, blind = TRUE))
      design_dose <- model.matrix(~ factor(dose_vec))
      adj_mat <- limma::removeBatchEffect(vst_mat, batch = factor(final_meta$Batch), design = design_dose)
      cont_df <- formatdata4DRomics(signalmatrix = adj_mat, dose = dose_vec, samplenames = samp_names)
      DRomics::continuousomicdata(file = cont_df, check = TRUE)
    }, error = function(e) {
      warning("DRomics batch adjustment failed: ", conditionMessage(e),
              " — falling back to unadjusted RNAseqdata()")
      NULL
    })
    if (!is.null(o_adj)) {
      o <- o_adj
      batch_adjusted_dromics <- TRUE
      cat("DRomics batch-adjusted continuousomicdata created successfully.\n")
    }
  }
}

if (is.null(o)) {
  dromics_data <- formatdata4DRomics(signalmatrix = final_counts,
                                      dose = dose_vec, samplenames = samp_names)
  # Auto-select transformation based on sample count (30 is DESeq2's own threshold)
  transfo <- if (opt$transfo_method == "auto") {
    if (ncol(final_counts) < 30) "rlog" else "vst"
  } else {
    opt$transfo_method
  }
  cat("Transformation:", transfo, "\n")
  # RNAseqdata() applies VST/rlog to RAW counts internally
  o <- RNAseqdata(file = dromics_data, check = TRUE,
                  transfo.method = transfo, transfo.blind = TRUE,
                  round.counts = FALSE)
}

png(file.path(opt$outdir, "DRomics_QC.png"),  width = 800, height = 600); plot(o);             dev.off()
png(file.path(opt$outdir, "DRomics_PCA.png"), width = 800, height = 600); PCAdataplot(o, label = TRUE); dev.off()

s <- itemselect(omicdata = o, select.method = opt$select_method, FDR = opt$fdr)
n_selected <- length(s$selectindex)
cat("Dose-responsive genes (trend test):", n_selected, "\n")

# ── Gap 7: Compute fold-change for post-fit filtering (NTP 2018) ──────────
# NTP recommends combining trend test with fold-change filter for reproducibility.
# We compute FC here but apply the filter AFTER drcfit() to avoid modifying
# the itemselect object (which has internal consistency requirements).
fc_filter_genes <- NULL  # will hold gene IDs that PASS the FC filter
n_fc_filtered <- 0
if (opt$fold_change_min > 0 && n_selected > 0) {
  cat("Computing fold-change for post-fit filter: min |log2FC| >=", opt$fold_change_min, "\n")
  transfo_data <- o$data  # transformed expression matrix (genes x samples)
  ctrl_cols <- which(dose_vec == 0)
  if (length(ctrl_cols) > 0) {
    ctrl_mean <- rowMeans(transfo_data[, ctrl_cols, drop = FALSE])
    non_zero_doses <- sort(unique(dose_vec[dose_vec > 0]))
    # Compute max |log2FC| for each selected gene
    sel_indices <- s$selectindex
    max_abs_fc <- sapply(sel_indices, function(idx) {
      gene_vals <- transfo_data[idx, ]
      max(sapply(non_zero_doses, function(d) {
        dose_cols <- which(dose_vec == d)
        abs(mean(gene_vals[dose_cols]) - ctrl_mean[idx])
      }))
    })
    fc_pass <- max_abs_fc >= opt$fold_change_min
    fc_filter_genes <- rownames(transfo_data)[sel_indices[fc_pass]]
    n_fc_filtered <- sum(!fc_pass)
    cat("  Genes passing FC filter:", sum(fc_pass), "of", length(sel_indices),
        "| Will be applied after model fitting\n")
  }
}

bmd_performed <- FALSE
bmd_summary   <- list()
n_fitted      <- 0

if (n_selected > 0) {
  sel_genes <- rownames(o$data)[s$selectindex]
  sel_df    <- data.frame(
    ensembl_id  = sel_genes,
    gene_symbol = gene_map$gene_symbol[match(sel_genes, gene_map$ensembl_id)]
  )
  write.csv(sel_df, file.path(opt$outdir, "selected_responding_genes.csv"), row.names = FALSE)

  n_cores <- if (!is.null(opt$n_cores) && !is.na(opt$n_cores) && opt$n_cores > 0L) {
    as.integer(opt$n_cores)
  } else {
    max(1L, parallel::detectCores() - 1L)
  }

  # Deliberately serial (parallel = "no"), not "snow": drcfit()'s PSOCK
  # cluster workers are fresh R processes that reload DRomics unpatched, so
  # the NA-safe fix above (applied only in this session) would not reach
  # them there, and this step has no fallback-on-failure — it would crash
  # the whole analysis exactly as before. Serial fitting measured at a few
  # minutes for ~1500 genes on real data; acceptable within a multi-hour
  # pipeline, and correct beats fast here.
  cat("Fitting dose-response models (serial — see comment above)...\n")
  f <- drcfit(itemselect = s, information.criterion = opt$criterion,
               progressbar = FALSE, parallel = "no")
  n_fitted <- nrow(f$fitres)
  cat("Models fitted (before FC filter):", n_fitted, "\n")

  # Apply fold-change filter on fitted results
  if (!is.null(fc_filter_genes) && n_fitted > 0) {
    fc_keep <- f$fitres$id %in% fc_filter_genes
    n_fc_removed_from_fits <- sum(!fc_keep)
    if (n_fc_removed_from_fits > 0) {
      f$fitres <- f$fitres[fc_keep, ]
      if (!is.null(f$fits)) f$fits <- f$fits[fc_keep]
      n_fitted <- nrow(f$fitres)
      cat("  FC filter removed:", n_fc_removed_from_fits, "fitted genes |",
          n_fitted, "remaining\n")
    }
  }

  if (n_fitted > 0) {
    f$fitres$gene_symbol <- gene_map$gene_symbol[match(f$fitres$id, gene_map$ensembl_id)]
    write.csv(f$fitres, file.path(opt$outdir, "dose_response_models.csv"), row.names = FALSE)

    # ── Model quality metrics: pseudo-R² and SNR ───────────────────────────
    cat("Computing model quality metrics...\n")
    transfo_data <- o$data
    quality_metrics <- data.frame(
      id          = f$fitres$id,
      gene_symbol = f$fitres$gene_symbol,
      model       = f$fitres$model,
      trend       = if ("trend" %in% colnames(f$fitres)) f$fitres$trend else NA,
      SDres       = f$fitres$SDres,
      stringsAsFactors = FALSE
    )

    # Compute total variance per gene and pseudo-R²
    gene_var_total <- sapply(f$fitres$id, function(gid) {
      if (gid %in% rownames(transfo_data)) {
        var(as.numeric(transfo_data[gid, ]))
      } else NA
    })
    quality_metrics$var_total  <- round(gene_var_total, 6)
    quality_metrics$pseudo_R2  <- round(1 - (f$fitres$SDres^2 / gene_var_total), 4)
    quality_metrics$pseudo_R2[quality_metrics$pseudo_R2 < 0] <- 0  # floor at 0

    # Signal-to-noise ratio = maxychange / SDres
    if ("maxychange" %in% colnames(f$fitres)) {
      quality_metrics$maxychange <- round(f$fitres$maxychange, 4)
      quality_metrics$SNR        <- round(abs(f$fitres$maxychange) / f$fitres$SDres, 3)
    } else {
      quality_metrics$maxychange <- NA
      quality_metrics$SNR        <- NA
    }

    # yrange as fraction of y0 (effect size relative to control)
    if (all(c("yrange", "y0") %in% colnames(f$fitres))) {
      quality_metrics$effect_pct <- round(100 * f$fitres$yrange / abs(f$fitres$y0), 2)
    }

    write.csv(quality_metrics, file.path(opt$outdir, "model_quality_metrics.csv"),
              row.names = FALSE)

    # Aggregate quality stats for JSON summary
    model_quality_summary <- list(
      n_fitted             = n_fitted,
      median_pseudo_R2     = round(median(quality_metrics$pseudo_R2, na.rm = TRUE), 3),
      mean_pseudo_R2       = round(mean(quality_metrics$pseudo_R2, na.rm = TRUE), 3),
      median_SNR           = round(median(quality_metrics$SNR, na.rm = TRUE), 3),
      mean_SNR             = round(mean(quality_metrics$SNR, na.rm = TRUE), 3),
      pct_R2_above_0.5     = round(100 * mean(quality_metrics$pseudo_R2 >= 0.5, na.rm = TRUE), 1),
      pct_R2_above_0.3     = round(100 * mean(quality_metrics$pseudo_R2 >= 0.3, na.rm = TRUE), 1),
      pct_SNR_above_1      = round(100 * mean(quality_metrics$SNR >= 1, na.rm = TRUE), 1),
      pct_SNR_above_2      = round(100 * mean(quality_metrics$SNR >= 2, na.rm = TRUE), 1),
      median_SDres         = round(median(f$fitres$SDres, na.rm = TRUE), 4),
      model_distribution   = as.list(table(f$fitres$model)),
      trend_distribution   = as.list(table(if ("trend" %in% colnames(f$fitres)) f$fitres$trend else c()))
    )

    cat("  Median pseudo-R²:", model_quality_summary$median_pseudo_R2, "\n")
    cat("  Median SNR:", model_quality_summary$median_SNR, "\n")
    cat("  Genes with R² >= 0.5:", model_quality_summary$pct_R2_above_0.5, "%\n")
    cat("  Genes with SNR >= 2:", model_quality_summary$pct_SNR_above_2, "%\n")

    # ── Keep unique original IDs (ensembl_id) everywhere in o$data and f$fitres ──
    # NEVER overwrite rownames(o$data) or f$fitres$id with gene symbols (symbols
    # are not 1:1 with Ensembl IDs). gene_symbol is kept strictly as a display column.

    # Helper to evaluate DRomics' 5 parametric models directly on dose x
    .eval_dromics_curve <- function(fit_row, x) {
      mdl <- as.character(fit_row$model[1])
      b   <- as.numeric(fit_row$b[1])
      c_p <- if ("c" %in% colnames(fit_row)) as.numeric(fit_row$c[1]) else NA_real_
      d   <- as.numeric(fit_row$d[1])
      e   <- if ("e" %in% colnames(fit_row)) as.numeric(fit_row$e[1]) else NA_real_
      f_p <- if ("f" %in% colnames(fit_row)) as.numeric(fit_row$f[1]) else NA_real_

      y <- switch(mdl,
        "linear" = {
          if (is.na(d) || is.na(b)) return(NULL)
          d + b * x
        },
        "exponential" = {
          if (is.na(d) || is.na(b) || is.na(e) || e == 0) return(NULL)
          d + b * (exp(x / e) - 1)
        },
        "Hill" = {
          if (is.na(c_p) || is.na(d) || is.na(e) || e <= 0 || is.na(b)) return(NULL)
          out <- c_p + (d - c_p) / (1 + (x / e)^b)
          out[x == 0] <- d
          out
        },
        "Gauss-probit" = {
          if (is.na(b) || b == 0 || is.na(d) || is.na(e)) return(NULL)
          c_val <- if (is.na(c_p)) d else c_p
          f_val <- if (is.na(f_p)) 0 else f_p
          z <- (x - e) / b
          f_val * exp(-0.5 * z^2) + d + (c_val - d) * pnorm(z)
        },
        "log-Gauss-probit" = {
          if (is.na(b) || b == 0 || is.na(d) || is.na(e) || e <= 0) return(NULL)
          c_val <- if (is.na(c_p)) d else c_p
          f_val <- if (is.na(f_p)) 0 else f_p
          out <- rep(d, length(x))
          pos <- x > 0
          if (any(pos)) {
            z <- (log(x[pos]) - log(e)) / b
            out[pos] <- f_val * exp(-0.5 * z^2) + d + (c_val - d) * pnorm(z)
          }
          out
        },
        NULL
      )
      if (is.null(y) || length(y) != length(x) || !all(is.finite(y))) return(NULL)
      y
    }

    # ── Publishable dose-response plot ──────────────────────────────────────
    # Evaluate DRomics' 5 parametric models directly from f$fitres parameters on
    # a linear dose grid from 0 -> max; display gene_symbol in facet titles while
    # indexing o$data by unique f$fitres$id. Fall back to DRomics::curvesplot().
    cat("Generating publishable dose-response plot...\n")

    # Save DRomics default plot as reference (linear dose scale so dose=0 is visible)
    png(file.path(opt$outdir, "dose_response_curves_dromics.png"),
        width = 1200, height = 800)
    plot(f, items = min(12, n_fitted), dose_log_transfo = FALSE); dev.off()

    tryCatch({
      transfo_data <- o$data
      dose_raw     <- final_meta$dose_numeric

      n_plot      <- min(12, n_fitted)
      plot_ids    <- as.character(f$fitres$id[seq_len(n_plot)])
      plot_syms   <- as.character(f$fitres$gene_symbol[seq_len(n_plot)])
      plot_models <- as.character(f$fitres$model[seq_len(n_plot)])
      plot_trends <- if ("trend" %in% colnames(f$fitres)) as.character(f$fitres$trend[seq_len(n_plot)]) else rep("", n_plot)

      # Build unique display labels (disambiguate duplicate symbols with ID)
      base_disp <- ifelse(!is.na(plot_syms) & nzchar(plot_syms), plot_syms, plot_ids)
      dup_disp  <- duplicated(base_disp) | duplicated(base_disp, fromLast = TRUE)
      disp_name <- ifelse(dup_disp, paste0(base_disp, " [", plot_ids, "]"), base_disp)
      trend_sfx <- ifelse(!is.na(plot_trends) & nzchar(plot_trends), paste0(", ", plot_trends), "")
      facet_lbl <- paste0(disp_name, " (", plot_models, trend_sfx, ")")

      # ── Observation data on linear dose scale ──
      obs_list <- list()
      for (k in seq_len(n_plot)) {
        gid <- plot_ids[k]
        if (!(gid %in% rownames(transfo_data))) next
        obs_list[[k]] <- data.frame(
          gene_label = facet_lbl[k],
          dose       = dose_raw,
          signal     = as.numeric(transfo_data[gid, ]),
          is_control = (dose_raw == 0),
          stringsAsFactors = FALSE
        )
      }
      obs_data <- do.call(rbind, obs_list)
      obs_data$gene_label <- factor(obs_data$gene_label, levels = unique(obs_data$gene_label))

      # ── Evaluate fitted parametric curves directly on dose x ──
      dose_min  <- min(dose_raw[dose_raw > 0])
      dose_max  <- max(dose_raw)
      dose_grid <- c(0, seq(dose_min / 5, dose_max * 1.02, length.out = 500))

      curve_list <- list()
      for (k in seq_len(n_plot)) {
        pred_y <- tryCatch(
          .eval_dromics_curve(f$fitres[k, , drop = FALSE], dose_grid),
          error = function(e) NULL
        )
        if (!is.null(pred_y)) {
          curve_list[[k]] <- data.frame(
            gene_label = facet_lbl[k],
            dose       = dose_grid,
            signal     = pred_y,
            stringsAsFactors = FALSE
          )
        }
      }

      has_curves <- !sapply(curve_list, is.null)
      if (!any(has_curves)) {
        stop("Parametric curve evaluation produced no finite curves; falling back to DRomics::curvesplot()")
      }

      curve_data <- do.call(rbind, curve_list[has_curves])
      curve_data$gene_label <- factor(curve_data$gene_label,
                                       levels = levels(obs_data$gene_label))

      # ── Build plot ──
      dose_breaks <- sort(unique(c(0, dose_raw[dose_raw > 0])))
      jitter_w <- dose_max * 0.012

      p_dr <- ggplot() +
        geom_point(data = obs_data,
                   aes(x = dose, y = signal, shape = is_control),
                   size = 2, alpha = 0.7,
                   position = position_jitter(width = jitter_w, seed = 42)) +
        scale_shape_manual(values = c("TRUE" = 1, "FALSE" = 16),
                           labels = c("TRUE" = "Control", "FALSE" = "Treated"),
                           name = NULL) +
        geom_line(data = curve_data, aes(x = dose, y = signal),
                  color = "#cc0000", linewidth = 0.9) +
        facet_wrap(~gene_label, scales = "free_y", ncol = 4) +
        scale_x_continuous(breaks = dose_breaks, labels = dose_breaks,
                           expand = expansion(mult = c(0.02, 0.05))) +
        labs(
          x = expression(paste("Dose (", mu, "M)")),
          y = "Normalized Expression (VST/rlog)",
          title = paste("Dose-Response Curves \u2014", opt$treatment),
          subtitle = paste0(n_selected, " responsive genes (FDR<", opt$fdr,
                            ") | top ", n_plot, " parametric fits shown")
        ) +
        theme_bw(base_size = 11) +
        theme(
          strip.text       = element_text(size = 8.5, face = "bold"),
          strip.background = element_rect(fill = "#f0f4f8", color = "grey80"),
          panel.grid.minor = element_blank(),
          plot.title       = element_text(size = 13, face = "bold"),
          plot.subtitle    = element_text(size = 9, color = "grey40"),
          axis.text.x      = element_text(size = 8),
          legend.position  = "bottom"
        )

      ggsave(file.path(opt$outdir, "dose_response_curves.png"), p_dr,
             width = 14, height = max(6, 3.5 * ceiling(n_plot / 4)), dpi = 300)
      cat("Publishable dose-response plot saved (parametric fits on linear axis from 0)\n")

    }, error = function(e) {
      cat("Custom parametric plot failed:", conditionMessage(e), "\n")
      cat("Falling back to DRomics::curvesplot()...\n")
      fb_ok <- tryCatch({
        n_fb <- min(12, n_fitted)
        p_fb <- DRomics::curvesplot(
          f$fitres[seq_len(n_fb), , drop = FALSE],
          xmax = max(final_meta$dose_numeric),
          dose_log_transfo = FALSE
        ) +
          labs(
            title = paste("Dose-Response Curves \u2014", opt$treatment),
            subtitle = paste0("DRomics parametric curves (top ", n_fb, ")")
          )
        ggsave(file.path(opt$outdir, "dose_response_curves.png"), p_fb,
               width = 12, height = 7, dpi = 300)
        TRUE
      }, error = function(e2) {
        cat("DRomics::curvesplot() fallback failed:", conditionMessage(e2), "\n")
        FALSE
      })
      if (!isTRUE(fb_ok)) {
        cat("Copying DRomics default plot to dose_response_curves.png\n")
        file.copy(file.path(opt$outdir, "dose_response_curves_dromics.png"),
                  file.path(opt$outdir, "dose_response_curves.png"),
                  overwrite = TRUE)
      }
    })

    # ── Model fit summary table (with quality metrics) ─────────────────────
    model_summary <- merge(
      f$fitres[, intersect(c("id", "gene_symbol", "model", "SDres", "trend"),
                            colnames(f$fitres)), drop = FALSE],
      quality_metrics[, intersect(c("id", "pseudo_R2", "SNR", "effect_pct"),
                                   colnames(quality_metrics)), drop = FALSE],
      by = "id", all.x = TRUE
    )
    write.csv(model_summary, file.path(opt$outdir, "model_fit_summary.csv"), row.names = FALSE)

    cat("\nModel type distribution:\n"); print(table(f$fitres$model))
    cat("\nTrend distribution:\n");      print(table(f$fitres$trend))

    # ── BMD Analysis ────────────────────────────────────────────────────────
    if (opt$bmd) {
      cat("\n=== BMD Analysis ===\n")
      cat("z =", opt$bmd_z, "| x =", opt$bmd_x, "| bootstrap:", opt$bootstrap, "\n")
      r_bmd <- tryCatch(
        bmdcalc(f = f, z = opt$bmd_z, x = opt$bmd_x),
        error = function(e) {
          cat("ERROR: bmdcalc() failed:", conditionMessage(e), "\n")
          NULL
        }
      )

      if (!is.null(r_bmd)) {
        if (opt$bootstrap) {
          cat("Bootstrap (", opt$niter, " iterations) on", n_cores, "cores...\n")
          b_bmd <- NULL
          bmdboot_fmls <- names(formals(DRomics::bmdboot))

          if ("cl" %in% bmdboot_fmls && n_cores > 1L) {
            cl <- NULL
            tryCatch({
              cl <- parallel::makeCluster(n_cores)
              parallel::clusterEvalQ(cl, library(DRomics))
              # Same NA-safe patch as above (applied per-worker for fresh PSOCK sessions)
              parallel::clusterEvalQ(cl, {
                .na_safe_outofrange <- function(fn) {
                  force(fn)
                  function(fit, signalmin, signalmax) {
                    out <- fn(fit, signalmin, signalmax)
                    if (length(out) != 1 || is.na(out)) TRUE else out
                  }
                }
                for (.nm in c("fGauss4poutofrange", "fGauss5poutofrange",
                              "fLGauss4poutofrange", "fLGauss5poutofrange")) {
                  if (exists(.nm, envir = asNamespace("DRomics"), inherits = FALSE)) {
                    assignInNamespace(.nm, .na_safe_outofrange(get(.nm, envir = asNamespace("DRomics"),
                                                                    inherits = FALSE)),
                                       ns = "DRomics")
                  }
                }
                NULL
              })
              parallel::clusterExport(cl, "r_bmd", envir = environment())
              b_bmd <- bmdboot(r = r_bmd, niter = opt$niter, progressbar = FALSE, cl = cl)
              cat("Bootstrap completed successfully (cl cluster)\n")
            }, error = function(e) {
              cat("Parallel bootstrap (cl) failed:", conditionMessage(e), "\n")
            }, finally = {
              if (!is.null(cl)) parallel::stopCluster(cl)
            })
          } else if (n_cores > 1L && all(c("parallel", "ncpus") %in% bmdboot_fmls)) {
            boot_parallel <- if (.Platform$OS.type == "unix") "multicore" else "snow"
            b_bmd <- tryCatch({
              res_boot <- bmdboot(r = r_bmd, niter = opt$niter, progressbar = FALSE,
                                  parallel = boot_parallel, ncpus = n_cores)
              cat("Bootstrap completed successfully (parallel = '", boot_parallel,
                  "', ncpus =", n_cores, ")\n", sep = "")
              res_boot
            }, error = function(e) {
              cat("Parallel bootstrap (", boot_parallel, ") failed:", conditionMessage(e), "\n")
              NULL
            })
          }

          if (is.null(b_bmd)) {
            cat("Running bootstrap without parallelization (parallel = 'no')...\n")
            b_bmd <- tryCatch(
              bmdboot(r = r_bmd, niter = opt$niter, progressbar = FALSE, parallel = "no"),
              error = function(e) {
                cat("ERROR: Serial bootstrap (bmdboot) failed:", conditionMessage(e), "\n")
                NULL
              }
            )
          }

          filtered_bmd <- if (!is.null(b_bmd))
            bmdfilter(b_bmd$res, BMDfilter = "definedCI",  BMDtype = "zSD")
          else
            bmdfilter(r_bmd$res, BMDfilter = "definedBMD", BMDtype = "zSD")
        } else {
          filtered_bmd <- bmdfilter(r_bmd$res, BMDfilter = "definedBMD", BMDtype = "zSD")
        }

        if (nrow(filtered_bmd) > 0) {
          # filtered_bmd$id is always the unique original ID (ensembl_id); attach symbol separately
          filtered_bmd$gene_symbol <- gene_map$gene_symbol[match(filtered_bmd$id, gene_map$ensembl_id)]
          na_sym <- is.na(filtered_bmd$gene_symbol) | !nzchar(filtered_bmd$gene_symbol)
          filtered_bmd$gene_symbol[na_sym] <- filtered_bmd$id[na_sym]
          filtered_bmd <- filtered_bmd[order(filtered_bmd$BMD.zSD, na.last = TRUE), , drop = FALSE]
          valid <- filtered_bmd[!is.na(filtered_bmd$BMD.zSD) & filtered_bmd$BMD.zSD > 0, , drop = FALSE]

          if (nrow(valid) > 0) {
            bmd_performed <- TRUE

            # ── Dose range for NTP quality filters ───────────────────────────
            max_dose <- max(dose_vec[dose_vec > 0])
            min_dose <- min(dose_vec[dose_vec > 0])

            # ── Gap 2: Remove BMD > highest tested dose (NTP 2018) ───────────
            n_above_max <- 0
            if (opt$bmd_max_dose_filter) {
              above_max <- valid$BMD.zSD > max_dose
              n_above_max <- sum(above_max, na.rm = TRUE)
              if (n_above_max > 0) {
                cat("NTP max-dose filter: removed", n_above_max, "genes with BMD >",
                    round(max_dose, 4), "(highest tested dose)\n")
                valid <- valid[!above_max, , drop = FALSE]
              }
            }

            # ── Gap 3: BMD < lowest_dose / extrap_factor (NTP 2018) ──────────
            # Flagging is always performed. Removal is opt-in via
            # --bmd_extrap_filter so that the default reproduces published runs.
            extrap_threshold <- min_dose / opt$bmd_extrap_factor
            valid$bmd_extrapolated <- valid$BMD.zSD < extrap_threshold
            valid$bmd_extrapolated[is.na(valid$bmd_extrapolated)] <- FALSE
            n_extrapolated <- sum(valid$bmd_extrapolated)
            n_removed_extrap <- 0
            if (n_extrapolated > 0) {
              cat("NTP extrapolation flag:", n_extrapolated, "genes with BMD <",
                  round(extrap_threshold, 6), "(lowest dose /", opt$bmd_extrap_factor, ")\n")
            }
            if (isTRUE(opt$bmd_extrap_filter)) {
              n_removed_extrap <- n_extrapolated
              if (n_extrapolated > 0) {
                cat("  --bmd_extrap_filter=TRUE: removing", n_extrapolated,
                    "extrapolated genes from the tPOD gene set\n")
                valid <- valid[!valid$bmd_extrapolated, , drop = FALSE]
              }
            } else if (n_extrapolated > 0) {
              cat("  Flagged but NOT removed (default; --bmd_extrap_filter=TRUE to remove).\n")
              cat("  These genes remain in the gene-level and pathway tPOD gene set,\n")
              cat("  so low-end tPODs (rank25, perc05) may sit below the tested range.\n")
            }

            # ── Gap 1: BMDU/BMDL ratio filter (configurable threshold) ───────
            # NTP 2018: ratio < 40 | EFSA 2022: ratio < 50
            has_ci <- ("BMD.zSD.lower" %in% colnames(valid)) &&
                      ("BMD.zSD.upper" %in% colnames(valid)) &&
                      any(is.finite(valid$BMD.zSD.lower) & is.finite(valid$BMD.zSD.upper))
            bmdu_bmdl_filter_applied <- isTRUE(has_ci)
            ratio_threshold <- opt$bmdu_bmdl_ratio
            n_before_ratio <- nrow(valid)
            n_ratio_filtered <- 0L

            if (has_ci) {
              valid$BMDL <- valid$BMD.zSD.lower
              valid$BMDU <- valid$BMD.zSD.upper
              valid$BMDU_BMDL_ratio <- ifelse(
                !is.na(valid$BMDL) & !is.na(valid$BMDU) &
                is.finite(valid$BMDL) & is.finite(valid$BMDU) &
                valid$BMDL > 0,
                valid$BMDU / valid$BMDL, NA)

              ratio_fail <- !is.na(valid$BMDU_BMDL_ratio) &
                             valid$BMDU_BMDL_ratio > ratio_threshold
              n_ratio_filtered <- sum(ratio_fail, na.rm = TRUE)

              cat("BMDU/BMDL ratio filter (>", ratio_threshold, "):",
                  n_ratio_filtered, "of", n_before_ratio, "genes removed\n")

              valid$ratio_pass <- !ratio_fail | is.na(ratio_fail)
              valid_efsa <- valid[valid$ratio_pass, , drop = FALSE]
            } else {
              cat("No bootstrap CI available — skipping BMDU/BMDL ratio filter\n")
              valid$BMDL <- NA_real_
              valid$BMDU <- NA_real_
              valid$BMDU_BMDL_ratio <- NA_real_
              valid$ratio_pass <- TRUE
              valid_efsa <- valid
            }

            # ── NTP quality filter summary ───────────────────────────────────
            ntp_summary <- list(
              max_dose_filter          = opt$bmd_max_dose_filter,
              n_removed_maxdose        = n_above_max,
              max_dose                 = max_dose,
              extrap_factor            = opt$bmd_extrap_factor,
              extrap_threshold         = extrap_threshold,
              n_extrapolated           = n_extrapolated,
              extrap_filter            = isTRUE(opt$bmd_extrap_filter),
              n_removed_extrap         = n_removed_extrap,
              ratio_threshold          = ratio_threshold,
              n_removed_ratio          = n_ratio_filtered,
              has_bootstrap_ci         = has_ci,
              bmdu_bmdl_filter_applied = bmdu_bmdl_filter_applied,
              n_fold_change_removed    = n_fc_filtered,
              fold_change_min          = opt$fold_change_min,
              select_method            = opt$select_method
            )

            # ── Distribution-based tPOD methods ──────────────────────────────
            # Use EFSA/NTP-filtered genes (valid_efsa) consistently across tPODs, summaries, and plots
            efsa_bmds <- sort(valid_efsa$BMD.zSD)
            n_efsa <- length(efsa_bmds)

            tpod_methods <- list()

            # Method 1: 25th ranked gene BMD (Reardon et al. 2021)
            if (n_efsa >= 25) {
              tpod_methods$rank25 <- list(
                value = round(efsa_bmds[25], 6),
                label = "25th Ranked Gene BMD",
                ref   = "Reardon et al. 2021",
                n_genes_used = n_efsa
              )
            }

            # Method 2: 5th percentile (Farmahin et al. 2017)
            if (n_efsa >= 25) {
              tpod_methods$perc05 <- list(
                value = round(unname(quantile(efsa_bmds, 0.05)), 6),
                label = "5th Percentile BMD",
                ref   = "Farmahin et al. 2017",
                n_genes_used = n_efsa
              )
            }

            # Method 3: 10th percentile
            if (n_efsa >= 10) {
              tpod_methods$perc10 <- list(
                value = round(unname(quantile(efsa_bmds, 0.10)), 6),
                label = "10th Percentile BMD",
                ref   = "Johnson et al. 2022",
                n_genes_used = n_efsa
              )
            }

            # Method 4: ECDF knee (max distance from diagonal) — simplified kneedle
            if (n_efsa >= 25) {
              log_bmds <- log10(efsa_bmds)
              ecdf_y   <- seq_along(log_bmds) / n_efsa
              # Normalize to [0,1]
              xn <- (log_bmds - min(log_bmds)) / max(1e-12, max(log_bmds) - min(log_bmds))
              yn <- ecdf_y
              # Kneedle: max distance from diagonal
              dists <- abs(yn - xn)
              knee_idx <- which.max(dists)
              tpod_methods$first_mode <- list(
                value = round(efsa_bmds[knee_idx], 6),
                label = "ECDF knee (max distance from diagonal)",
                ref   = "Pagé-Larivière et al. 2019",
                n_genes_used = n_efsa
              )
            }

            # Method 5: Median BMD of all filtered genes
            if (n_efsa > 0) {
              tpod_methods$median_all <- list(
                value = round(median(efsa_bmds), 6),
                label = "Median BMD (All Genes)",
                ref   = "Thomas et al. 2013",
                n_genes_used = n_efsa
              )
            }

            cat("Distribution-based tPOD methods computed:", length(tpod_methods), "\n")
            for (nm in names(tpod_methods)) {
              cat("  ", tpod_methods[[nm]]$label, ":", tpod_methods[[nm]]$value, "uM\n")
            }

            bmd_summary <- list(
              total_bmds               = nrow(valid),
              total_bmds_filtered      = n_efsa,
              ntp_quality_filters      = ntp_summary,
              has_bootstrap_ci         = has_ci,
              bmdu_bmdl_filter_applied = bmdu_bmdl_filter_applied,
              min_bmd                  = if (n_efsa > 0) min(efsa_bmds) else NA_real_,
              max_bmd                  = if (n_efsa > 0) max(efsa_bmds) else NA_real_,
              median_bmd               = if (n_efsa > 0) median(efsa_bmds) else NA_real_,
              mean_bmd                 = if (n_efsa > 0) mean(efsa_bmds) else NA_real_,
              tpod_methods             = tpod_methods
            )
            cat("Valid BMDs:", nrow(valid),
                "| After quality filters:", n_efsa,
                "| Median:", if (n_efsa > 0) round(bmd_summary$median_bmd, 4) else "NA", "uM\n")

            # Attach quality flags & mapped_ensembl_id onto filtered_bmd for bmd_results.csv (unique IDs preserved)
            q_idx <- match(filtered_bmd$id, valid$id)
            filtered_bmd$bmd_extrapolated <- ifelse(!is.na(q_idx), valid$bmd_extrapolated[q_idx], NA)
            filtered_bmd$BMDL             <- ifelse(!is.na(q_idx), valid$BMDL[q_idx], NA_real_)
            filtered_bmd$BMDU             <- ifelse(!is.na(q_idx), valid$BMDU[q_idx], NA_real_)
            filtered_bmd$BMDU_BMDL_ratio  <- ifelse(!is.na(q_idx), valid$BMDU_BMDL_ratio[q_idx], NA_real_)
            filtered_bmd$ratio_pass       <- ifelse(!is.na(q_idx), valid$ratio_pass[q_idx], FALSE)
            gm_idx <- match(filtered_bmd$id, gene_map$ensembl_id)
            filtered_bmd$mapped_ensembl_id <- ifelse(!is.na(gm_idx), gene_map$mapped_ensembl_id[gm_idx], as.character(filtered_bmd$id))

            write.csv(filtered_bmd, file.path(opt$outdir, "bmd_results.csv"), row.names = FALSE)
            write.csv(head(valid_efsa, 50), file.path(opt$outdir, "top50_sensitive_genes.csv"), row.names = FALSE)

            if (nrow(valid_efsa) > 0) {
              p_bmd <- ggplot(valid_efsa, aes(x = BMD.zSD)) +
                geom_histogram(bins = 30, fill = "#1a6b3a", alpha = 0.8, color = "white") +
                geom_vline(xintercept = median(valid_efsa$BMD.zSD), color = "red", linetype = "dashed") +
                labs(title = "BMD Distribution",
                     subtitle = paste0("Median BMD = ", round(bmd_summary$median_bmd, 3), " \u03bcM (n = ",
                                       nrow(valid_efsa), " quality-filtered genes)"),
                     x = expression(paste("BMD (", mu, "M)")), y = "Count") +
                theme_minimal()
              ggsave(file.path(opt$outdir, "bmd_distribution.png"), p_bmd,
                     width = 10, height = 6, dpi = 300)
            }

            if (nrow(valid_efsa) >= 10) {
              top25  <- head(valid_efsa, 25)
              p_sens <- ggplot(top25, aes(x = reorder(gene_symbol, -BMD.zSD), y = BMD.zSD)) +
                geom_col(fill = "#2196F3", alpha = 0.8) + coord_flip() +
                labs(title    = paste("Top 25 Most Sensitive Genes \u2014", opt$treatment),
                     subtitle = "Ordered by BMD (lower = more sensitive; quality-filtered)",
                     x = "", y = expression(paste("BMD (", mu, "M)"))) +
                theme_minimal()
              ggsave(file.path(opt$outdir, "top25_sensitive_genes.png"), p_sens,
                     width = 10, height = 8, dpi = 300)
            }
          }
        }
      }
    }
  }
}

# ══════════════════════════════════════════════════════════════════════════════
#  PATHWAY-LEVEL tPOD (NTP 2018 / EPA 2024 gene set-based approach)
# ══════════════════════════════════════════════════════════════════════════════

tpod_performed <- FALSE
tpod_summary   <- list()
n_pathways_pass <- 0

if (bmd_performed && exists("valid_efsa") && nrow(valid_efsa) >= 5) {
  cat("\n=== Pathway-level tPOD Analysis (NTP 2018) ===\n")
  cat("Valid BMD genes (EFSA-filtered):", nrow(valid_efsa), "\n")
  cat("Pathway universe:", opt$pathway_universe,
      "| MSigDB:", isTRUE(opt$use_msigdb),
      "| C2:CGP:", isTRUE(opt$include_c2_cgp), "\n")

  # valid_efsa$id retains unique original IDs; map non-ENSG symbols to ENSEMBL
  # when needed so symbol-only TempO-Seq/uploaded matrices can reach pathway tPOD.
  raw_bmd_ids    <- as.character(valid_efsa$id)
  bmd_gene_ids   <- raw_bmd_ids
  measured_genes <- rownames(counts_mat)
  non_ensg_bmd   <- !grepl("^ENSG", raw_bmd_ids)
  if (any(non_ensg_bmd)) {
    sym_keys <- unique(c(raw_bmd_ids[non_ensg_bmd],
                         measured_genes[!grepl("^ENSG", measured_genes)]))
    sym_to_ens <- tryCatch(
      AnnotationDbi::mapIds(org.Hs.eg.db, keys = sym_keys, column = "ENSEMBL",
                            keytype = "SYMBOL", multiVals = "first"),
      error = function(e) {
        cat("  SYMBOL->ENSEMBL fallback mapping failed:", conditionMessage(e), "\n")
        setNames(rep(NA_character_, length(sym_keys)), sym_keys)
      }
    )
    mapped_bmd <- unname(sym_to_ens[raw_bmd_ids[non_ensg_bmd]])
    has_map    <- !is.na(mapped_bmd) & nzchar(mapped_bmd)
    bmd_gene_ids[non_ensg_bmd][has_map] <- mapped_bmd[has_map]
    # Also map measured_genes for consistent --pathway_universe=measured denominators
    non_ensg_m <- !grepl("^ENSG", measured_genes)
    if (any(non_ensg_m)) {
      mapped_m <- unname(sym_to_ens[measured_genes[non_ensg_m]])
      has_m    <- !is.na(mapped_m) & nzchar(mapped_m)
      measured_genes[non_ensg_m][has_m] <- mapped_m[has_m]
    }
    cat("Mapped non-ENSEMBL symbols to ENSEMBL for pathway tPOD:",
        sum(has_map), "/", sum(non_ensg_bmd), "\n")
  }
  cat("ENSEMBL IDs available for pathway mapping:", sum(grepl("^ENSG", bmd_gene_ids)),
      "/", length(bmd_gene_ids), "\n")

  # ── Step 1: Map ALL human ENSEMBL genes to GO BP via GOALL/ONTOLOGYALL ────
  # GOALL propagates annotations up the GO DAG (standard for GO enrichment / NTP 2018).
  cat("Step 1: Mapping genes to GO Biological Process (GOALL/ONTOLOGYALL)...\n")

  all_go <- tryCatch({
    all_ensembl <- keys(org.Hs.eg.db, keytype = "ENSEMBL")
    cat("  Total ENSEMBL IDs in org.Hs.eg.db:", length(all_ensembl), "\n")

    raw <- AnnotationDbi::select(org.Hs.eg.db,
                                  keys    = all_ensembl,
                                  columns = c("ENSEMBL", "GOALL", "ONTOLOGYALL"),
                                  keytype = "ENSEMBL")
    bp <- raw[!is.na(raw$GOALL) & !is.na(raw$ONTOLOGYALL) & raw$ONTOLOGYALL == "BP",
              c("ENSEMBL", "GOALL"), drop = FALSE]
    colnames(bp) <- c("ENSEMBL", "GO")
    bp <- unique(bp)
    cat("  GO BP mappings (propagated GOALL):", nrow(bp), "(", length(unique(bp$GO)), "GO terms )\n")
    bp
  }, error = function(e) {
    cat("  GO mapping FAILED:", conditionMessage(e), "\n")
    NULL
  })

  # ── Step 1b: KEGG mapping (prefer KEGGREST -> msigdbr KEGG -> org.Hs.eg.db fallback) ──
  cat("Step 1b: Mapping genes to KEGG pathways...\n")
  kegg_source <- "none"
  all_kegg    <- NULL

  # Priority 1: live KEGG REST via KEGGREST
  if (requireNamespace("KEGGREST", quietly = TRUE)) {
    all_kegg <- tryCatch({
      klinks <- KEGGREST::keggLink("pathway", "hsa")
      if (length(klinks) == 0) stop("Empty response from KEGGREST::keggLink")
      entrez_ids <- sub("^hsa:", "", names(klinks))
      path_ids   <- sub("^path:", "", unname(klinks))
      e2ens <- AnnotationDbi::select(org.Hs.eg.db,
                                      keys    = unique(entrez_ids),
                                      columns = c("ENTREZID", "ENSEMBL"),
                                      keytype = "ENTREZID")
      e2ens <- unique(e2ens[!is.na(e2ens$ENSEMBL), c("ENTREZID", "ENSEMBL"), drop = FALSE])
      kp <- merge(
        data.frame(ENTREZID = entrez_ids, PATH = path_ids, stringsAsFactors = FALSE),
        e2ens, by = "ENTREZID"
      )[, c("ENSEMBL", "PATH"), drop = FALSE]
      kp <- unique(kp)
      kegg_source <<- "KEGGREST"
      cat("  KEGG mappings (KEGGREST):", nrow(kp), "(", length(unique(kp$PATH)), "pathways )\n")
      kp
    }, error = function(e) {
      cat("  KEGGREST lookup unavailable:", conditionMessage(e), "\n")
      NULL
    })
  }

  # Priority 2: msigdbr KEGG subcollection (CP:KEGG_MEDICUS / CP:KEGG_LEGACY / CP:KEGG)
  if (is.null(all_kegg) && requireNamespace("msigdbr", quietly = TRUE)) {
    for (sub_k in c("CP:KEGG_MEDICUS", "CP:KEGG_LEGACY", "CP:KEGG")) {
      k_msig <- tryCatch(fetch_msigdbr_sets("C2", sub_k), error = function(e) NULL)
      if (!is.null(k_msig) && nrow(k_msig) > 0 && "ensembl_gene" %in% colnames(k_msig)) {
        kp <- unique(data.frame(
          ENSEMBL = as.character(k_msig$ensembl_gene),
          PATH    = as.character(k_msig$gs_name),
          stringsAsFactors = FALSE
        ))
        kp <- kp[!is.na(kp$ENSEMBL) & nzchar(kp$ENSEMBL), , drop = FALSE]
        if (nrow(kp) > 0) {
          all_kegg    <- kp
          kegg_source <- paste0("msigdbr:", sub_k)
          cat("  KEGG mappings (", kegg_source, "):", nrow(kp),
              "(", length(unique(kp$PATH)), "pathways )\n")
          break
        }
      }
    }
  }

  # Priority 3: legacy org.Hs.eg.db PATH fallback (explicit warning)
  if (is.null(all_kegg)) {
    warning("KEGGREST and msigdbr KEGG unavailable — falling back to legacy org.Hs.eg.db PATH mappings (outdated KEGG freeze).")
    all_kegg <- tryCatch({
      all_ensembl <- keys(org.Hs.eg.db, keytype = "ENSEMBL")
      raw_k <- AnnotationDbi::select(org.Hs.eg.db,
                                      keys    = all_ensembl,
                                      columns = c("ENSEMBL", "PATH"),
                                      keytype = "ENSEMBL")
      kp <- raw_k[!is.na(raw_k$PATH), c("ENSEMBL", "PATH"), drop = FALSE]
      kp$PATH <- paste0("hsa", kp$PATH)
      kp <- unique(kp)
      kegg_source <<- "org.Hs.eg.db_legacy"
      cat("  KEGG mappings (org.Hs.eg.db legacy fallback):", nrow(kp),
          "(", length(unique(kp$PATH)), "pathways )\n")
      kp
    }, error = function(e) {
      cat("  KEGG mapping FAILED:", conditionMessage(e), "\n")
      NULL
    })
  }

  # ── Step 1c: MSigDB Hallmark (H) + C2 (curated) gene sets ────────────────
  # Gated on --use_msigdb; C2:CGP excluded unless --include_c2_cgp TRUE.
  all_hallmark <- NULL
  all_c2       <- NULL

  if (isTRUE(opt$use_msigdb)) {
    if (requireNamespace("msigdbr", quietly = TRUE)) {
      cat("Step 1c: Loading MSigDB gene sets via fetch_msigdbr_sets()...\n")

      # Hallmark (H) — 50 curated, non-redundant gene sets
      tryCatch({
        h_sets <- fetch_msigdbr_sets("H")
        h_map  <- unique(data.frame(
          ENSEMBL = as.character(h_sets$ensembl_gene),
          PATHWAY = as.character(h_sets$gs_name),
          stringsAsFactors = FALSE
        ))
        h_map <- h_map[!is.na(h_map$ENSEMBL) & nzchar(h_map$ENSEMBL), , drop = FALSE]
        all_hallmark <- h_map
        cat("  Hallmark mappings:", nrow(h_map), "(",
            length(unique(h_map$PATHWAY)), "gene sets )\n")
      }, error = function(e) {
        cat("  Hallmark loading FAILED:", conditionMessage(e), "\n")
      })

      # C2 (curated gene sets) — canonical pathways (CP) + optional CGP
      tryCatch({
        c2_sets <- fetch_msigdbr_sets("C2")
        sub_vec <- if ("gs_subcat" %in% colnames(c2_sets)) as.character(c2_sets$gs_subcat) else rep("", nrow(c2_sets))
        c2_map  <- unique(data.frame(
          ENSEMBL = as.character(c2_sets$ensembl_gene),
          PATHWAY = as.character(c2_sets$gs_name),
          SUBCAT  = sub_vec,
          stringsAsFactors = FALSE
        ))
        c2_map <- c2_map[!is.na(c2_map$ENSEMBL) & nzchar(c2_map$ENSEMBL), , drop = FALSE]

        is_cp  <- grepl("^CP(:|$)", c2_map$SUBCAT)
        if (!isTRUE(opt$include_c2_cgp)) {
          c2_map <- c2_map[is_cp, , drop = FALSE]
          cat("  C2:CGP excluded (--include_c2_cgp FALSE); keeping C2:CP only\n")
        }
        all_c2 <- c2_map
        n_cp  <- length(unique(c2_map$PATHWAY[grepl("^CP(:|$)", c2_map$SUBCAT)]))
        n_cgp <- length(unique(c2_map$PATHWAY[c2_map$SUBCAT == "CGP"]))
        cat("  C2 mappings:", nrow(c2_map), "(",
            length(unique(c2_map$PATHWAY)), "gene sets:",
            n_cp, "CP +", n_cgp, "CGP )\n")
      }, error = function(e) {
        cat("  C2 loading FAILED:", conditionMessage(e), "\n")
      })
    } else {
      cat("  msigdbr package not available — skipping MSigDB collections\n")
      cat("  Install with: install.packages('msigdbr')\n")
    }
  } else {
    cat("Step 1c: MSigDB collections disabled (--use_msigdb FALSE)\n")
  }

  # ── Step 2: Compute pathway sizes (both genome-wide and measured universe) ──
  pathway_genome_sizes   <- integer(0)
  pathway_measured_sizes <- integer(0)

  add_pw_sizes <- function(df, id_col, pw_col, label) {
    if (is.null(df) || nrow(df) == 0) return(invisible(NULL))
    df_u <- unique(df[, c(id_col, pw_col), drop = FALSE])
    g_tab <- table(df_u[[pw_col]])
    pathway_genome_sizes[names(g_tab)] <<- as.integer(g_tab)

    df_m <- df_u[df_u[[id_col]] %in% measured_genes, , drop = FALSE]
    m_vals <- setNames(rep(0L, length(g_tab)), names(g_tab))
    if (nrow(df_m) > 0) {
      m_tab <- table(df_m[[pw_col]])
      m_vals[names(m_tab)] <- as.integer(m_tab)
    }
    pathway_measured_sizes[names(m_vals)] <<- m_vals
    cat(" ", label, "pathway sizes computed:", length(g_tab), "sets\n")
  }

  add_pw_sizes(all_go,       "ENSEMBL", "GO",      "GO")
  add_pw_sizes(all_kegg,     "ENSEMBL", "PATH",    "KEGG")
  add_pw_sizes(all_hallmark, "ENSEMBL", "PATHWAY", "Hallmark")
  add_pw_sizes(all_c2,       "ENSEMBL", "PATHWAY", "C2")

  # ── Step 3: Build gene-to-pathway mapping for BMD genes only ──────────────
  gene2pathway <- data.frame(gene_id = character(), pathway_id = character(),
                              category = character(), stringsAsFactors = FALSE)
  if (!is.null(all_go)) {
    bmd_go <- all_go[all_go$ENSEMBL %in% bmd_gene_ids, , drop = FALSE]
    if (nrow(bmd_go) > 0) {
      bmd_go_df <- data.frame(gene_id = bmd_go$ENSEMBL, pathway_id = bmd_go$GO,
                               category = "GO:BP", stringsAsFactors = FALSE)
      gene2pathway <- rbind(gene2pathway, bmd_go_df)
    }
  }
  if (!is.null(all_kegg)) {
    bmd_kegg <- all_kegg[all_kegg$ENSEMBL %in% bmd_gene_ids, , drop = FALSE]
    if (nrow(bmd_kegg) > 0) {
      bmd_kegg_df <- data.frame(gene_id = bmd_kegg$ENSEMBL, pathway_id = bmd_kegg$PATH,
                                 category = "KEGG", stringsAsFactors = FALSE)
      gene2pathway <- rbind(gene2pathway, bmd_kegg_df)
    }
  }
  if (!is.null(all_hallmark)) {
    bmd_h <- all_hallmark[all_hallmark$ENSEMBL %in% bmd_gene_ids, , drop = FALSE]
    if (nrow(bmd_h) > 0) {
      bmd_h_df <- data.frame(gene_id = bmd_h$ENSEMBL, pathway_id = bmd_h$PATHWAY,
                              category = "Hallmark", stringsAsFactors = FALSE)
      gene2pathway <- rbind(gene2pathway, bmd_h_df)
    }
  }
  if (!is.null(all_c2)) {
    bmd_c2 <- all_c2[all_c2$ENSEMBL %in% bmd_gene_ids, , drop = FALSE]
    if (nrow(bmd_c2) > 0) {
      bmd_c2$cat_label <- ifelse(grepl("^CP(:|$)", bmd_c2$SUBCAT), "C2:CP", "C2:CGP")
      bmd_c2_df <- data.frame(gene_id = bmd_c2$ENSEMBL, pathway_id = bmd_c2$PATHWAY,
                               category = bmd_c2$cat_label, stringsAsFactors = FALSE)
      gene2pathway <- rbind(gene2pathway, bmd_c2_df)
    }
  }

  gene2pathway <- unique(gene2pathway)
  cat("BMD gene-pathway mappings:", nrow(gene2pathway),
      "(", length(unique(gene2pathway$pathway_id)), "unique pathways )\n")

  if (nrow(gene2pathway) > 0) {

    # ── Step 4: Merge BMD values (keyed by pathway-lookup IDs, preserving unique origin) ──
    bmd_lookup <- setNames(valid_efsa$BMD.zSD, bmd_gene_ids)
    sym_lookup <- setNames(valid_efsa$gene_symbol, bmd_gene_ids)
    bmd_lookup <- bmd_lookup[!duplicated(names(bmd_lookup))]
    sym_lookup <- sym_lookup[!duplicated(names(sym_lookup))]
    gene2pathway$bmd         <- bmd_lookup[gene2pathway$gene_id]
    gene2pathway$gene_symbol <- sym_lookup[gene2pathway$gene_id]
    gene2pathway <- gene2pathway[!is.na(gene2pathway$bmd), , drop = FALSE]

    # ── Step 5: Compute per-pathway statistics ──────────────────────────────
    pathway_ids <- unique(gene2pathway$pathway_id)
    cat("Computing pathway-level BMD summaries for", length(pathway_ids), "pathways...\n")

    pathway_results <- do.call(rbind, lapply(pathway_ids, function(pid) {
      members <- gene2pathway[gene2pathway$pathway_id == pid, , drop = FALSE]
      members <- members[!duplicated(members$gene_id), , drop = FALSE]
      n_genes <- nrow(members)

      genome_n   <- unname(pathway_genome_sizes[pid])
      if (length(genome_n) == 0 || is.na(genome_n)) genome_n <- 0L
      measured_n <- unname(pathway_measured_sizes[pid])
      if (length(measured_n) == 0 || is.na(measured_n)) measured_n <- 0L

      total_genes <- if (opt$pathway_universe == "measured") measured_n else genome_n
      coverage    <- if (total_genes > 0) n_genes / total_genes else 0

      data.frame(
        pathway_id   = pid,
        category     = members$category[1],
        n_genes_bmd  = n_genes,
        total_genes  = total_genes,
        genome_genes = genome_n,
        coverage_pct = round(coverage * 100, 1),
        median_bmd   = round(median(members$bmd), 6),
        mean_bmd     = round(mean(members$bmd), 6),
        q25_bmd      = round(unname(quantile(members$bmd, 0.25)), 6),
        min_bmd      = round(min(members$bmd), 6),
        gene_list    = paste(unique(members$gene_symbol), collapse = ";"),
        stringsAsFactors = FALSE
      )
    }))

    cat("Total pathways computed:", nrow(pathway_results), "\n")

    # ── Step 6: Apply NTP 2018 filter criteria + uniform [10, 2000] size bounds ──
    ntp_pass <- pathway_results[
      pathway_results$n_genes_bmd >= 3 &
      pathway_results$coverage_pct >= 5 &
      pathway_results$total_genes >= 10 &
      pathway_results$total_genes <= 2000, , drop = FALSE]

    ntp_pass <- ntp_pass[order(ntp_pass$median_bmd), , drop = FALSE]
    n_pathways_pass <- nrow(ntp_pass)

    # Marks which NTP-passing gene sets also clear the (stricter, optional)
    # coverage bar used by the coverage-gated tPOD below. Purely informational
    # here -- it does not filter ntp_pass or change the NTP 2018 tPOD.
    ntp_pass$credible <- ntp_pass$coverage_pct >= opt$pathway_min_coverage
    n_pathways_credible <- sum(ntp_pass$credible)

    cat("Pathways passing NTP criteria ([10, 2000] size, >=3 genes, >=5% cov):",
        n_pathways_pass, "(", n_pathways_credible, "also >=",
        opt$pathway_min_coverage, "% coverage )\n")

    if (n_pathways_pass > 0) {

      # ── Step 7: Get pathway names ────────────────────────────────────────
      go_names <- c()
      tryCatch({
        go_ids <- ntp_pass$pathway_id[ntp_pass$category == "GO:BP"]
        if (length(go_ids) > 0 && requireNamespace("GO.db", quietly = TRUE)) {
          terms <- AnnotationDbi::select(GO.db::GO.db, keys = go_ids,
                                          columns = "TERM", keytype = "GOID")
          go_names <- setNames(terms$TERM, terms$GOID)
          cat("  GO term names resolved:", length(go_names), "\n")
        }
      }, error = function(e) {
        cat("  GO name lookup failed:", conditionMessage(e), "\n")
      })

      kegg_names <- c()
      tryCatch({
        kegg_ids <- ntp_pass$pathway_id[ntp_pass$category == "KEGG"]
        hsa_kegg_ids <- kegg_ids[grepl("^hsa", kegg_ids)]
        if (length(hsa_kegg_ids) > 0 && requireNamespace("KEGGREST", quietly = TRUE)) {
          kinfo <- KEGGREST::keggList("pathway", "hsa")
          name_map <- setNames(sub(" - Homo sapiens \\(human\\)", "", kinfo),
                               names(kinfo))
          matched <- name_map[paste0("path:", hsa_kegg_ids)]
          kegg_names <- setNames(ifelse(is.na(matched), hsa_kegg_ids, matched), hsa_kegg_ids)
        }
      }, error = function(e) {
        cat("  KEGG name lookup failed:", conditionMessage(e), "\n")
      })

      all_names <- c(go_names, kegg_names)
      ntp_pass$pathway_name <- ntp_pass$pathway_id  # default: use ID
      for (i in seq_len(nrow(ntp_pass))) {
        nm <- all_names[ntp_pass$pathway_id[i]]
        if (!is.null(nm) && !is.na(nm) && nchar(nm) > 0) {
          ntp_pass$pathway_name[i] <- nm
        } else if (ntp_pass$category[i] %in% c("Hallmark", "C2:CP", "C2:CGP") ||
                   (ntp_pass$category[i] == "KEGG" && !grepl("^hsa", ntp_pass$pathway_id[i]))) {
          # MSigDB names: clean up HALLMARK_P53_PATHWAY → P53 pathway
          clean <- ntp_pass$pathway_id[i]
          clean <- sub("^(HALLMARK|KEGG_MEDICUS|KEGG)_", "", clean)
          clean <- gsub("_", " ", clean)
          clean <- paste0(toupper(substr(clean, 1, 1)),
                          tolower(substr(clean, 2, nchar(clean))))
          ntp_pass$pathway_name[i] <- clean
        }
      }

      # ── Per-collection tPOD summary ──────────────────────────────────────
      collection_tpod <- list()
      for (cat_name in unique(ntp_pass$category)) {
        cat_rows <- ntp_pass[ntp_pass$category == cat_name, , drop = FALSE]
        if (nrow(cat_rows) > 0) {
          top_row <- cat_rows[1, ]  # already sorted by median_bmd
          collection_tpod[[cat_name]] <- list(
            category     = cat_name,
            tpod_value   = top_row$median_bmd,
            pathway_name = top_row$pathway_name,
            pathway_id   = top_row$pathway_id,
            n_genes      = top_row$n_genes_bmd,
            coverage_pct = top_row$coverage_pct,
            n_pathways   = nrow(cat_rows)
          )
          cat("  ", cat_name, ": tPOD =", round(top_row$median_bmd, 4), "uM (",
              top_row$pathway_name, ",", nrow(cat_rows), "pathways passed)\n")
        }
      }

      # ── Step 8: tPOD = lowest pathway median BMD ─────────────────────────
      tpod_row       <- ntp_pass[1, ]
      tpod_value     <- tpod_row$median_bmd
      tpod_performed <- TRUE

      # Add pathway methods to the distribution-based tpod_methods
      tpod_methods$pathway_ntp <- list(
        value = round(tpod_value, 6),
        label = "Lowest Pathway Median BMD (NTP 2018)",
        ref   = "NTP 2018; Thomas et al. 2013",
        n_genes_used = tpod_row$n_genes_bmd,
        pathway_name = tpod_row$pathway_name,
        pathway_id   = tpod_row$pathway_id,
        coverage_pct = tpod_row$coverage_pct
      )

      # ── Coverage-gated tPOD (ARACRA extension, not part of NTP 2018) ───────
      credible_rows <- ntp_pass[ntp_pass$credible, , drop = FALSE]
      if (nrow(credible_rows) > 0) {
        cred_row <- credible_rows[1, ]  # already sorted by median_bmd
        tpod_methods$pathway_credible <- list(
          value = round(cred_row$median_bmd, 6),
          label = paste0("Lowest Pathway Median BMD, >=", opt$pathway_min_coverage, "% coverage"),
          ref   = "ARACRA extension -- not part of NTP 2018",
          n_genes_used = cred_row$n_genes_bmd,
          pathway_name = cred_row$pathway_name,
          pathway_id   = cred_row$pathway_id,
          coverage_pct = cred_row$coverage_pct
        )
        cat("  Coverage-gated tPOD:", round(cred_row$median_bmd, 4), "uM (",
            cred_row$pathway_name, ",", cred_row$coverage_pct, "% coverage )\n")
      } else {
        tpod_methods$pathway_credible <- list(
          value = NA, label = paste0("Lowest Pathway Median BMD, >=", opt$pathway_min_coverage, "% coverage"),
          ref = "ARACRA extension -- not part of NTP 2018",
          n_genes_used = NA, pathway_name = NA, pathway_id = NA, coverage_pct = NA
        )
        cat("  Coverage-gated tPOD: no gene set reached", opt$pathway_min_coverage, "% coverage\n")
      }

      # Re-assign into bmd_summary AFTER appending pathway_ntp and pathway_credible
      # (R lists have value semantics, so bmd_summary$tpod_methods was a stale copy before this!)
      bmd_summary$tpod_methods <- tpod_methods

      tpod_summary <- list(
        tpod_value           = tpod_value,
        tpod_pathway         = tpod_row$pathway_name,
        tpod_pathway_id      = tpod_row$pathway_id,
        tpod_category        = tpod_row$category,
        tpod_n_genes         = tpod_row$n_genes_bmd,
        tpod_coverage        = tpod_row$coverage_pct,
        tpod_method          = "NTP2018_gene_set",
        pathway_universe     = opt$pathway_universe,
        kegg_source          = kegg_source,
        n_pathways_tested    = n_pathways_pass,
        n_pathways_credible  = n_pathways_credible,
        pathway_min_coverage = opt$pathway_min_coverage,
        gene_level_median    = bmd_summary$median_bmd,
        gene_level_q25       = round(unname(quantile(valid_efsa$BMD.zSD, 0.25)), 6),
        tpod_methods         = tpod_methods,
        collection_tpod      = collection_tpod,
        top5_pathways        = lapply(seq_len(min(5, nrow(ntp_pass))), function(i) {
          list(name = ntp_pass$pathway_name[i], id = ntp_pass$pathway_id[i],
               category = ntp_pass$category[i], median_bmd = ntp_pass$median_bmd[i],
               n_genes = ntp_pass$n_genes_bmd[i], coverage = ntp_pass$coverage_pct[i],
               credible = ntp_pass$credible[i])
        })
      )

      cat("\n--- tPOD Result ---\n")
      cat("  tPOD:", tpod_value, "uM\n")
      cat("  Pathway:", tpod_row$pathway_name, "(", tpod_row$pathway_id, ")\n")
      cat("  Genes:", tpod_row$n_genes_bmd, "| Coverage:", tpod_row$coverage_pct, "%\n")

      # Save pathway results (includes both total_genes and genome_genes)
      out_cols <- intersect(c("pathway_id", "pathway_name", "category", "n_genes_bmd",
                               "total_genes", "genome_genes", "coverage_pct", "credible",
                               "median_bmd", "mean_bmd", "q25_bmd", "min_bmd", "gene_list"),
                             colnames(ntp_pass))
      write.csv(ntp_pass[, out_cols, drop = FALSE],
                file.path(opt$outdir, "pathway_bmd_summary.csv"), row.names = FALSE)

      # Pathway sensitivity bar plot
      n_plot_pw <- min(20, nrow(ntp_pass))
      top_pw    <- ntp_pass[seq_len(n_plot_pw), , drop = FALSE]
      top_pw$plot_label <- ifelse(nchar(top_pw$pathway_name) > 45,
        paste0(substr(top_pw$pathway_name, 1, 42), "..."), top_pw$pathway_name)
      top_pw$plot_label <- paste0(top_pw$plot_label, " (", top_pw$n_genes_bmd, ")")
      top_pw$is_tpod    <- seq_len(n_plot_pw) == 1

      p_pathway <- ggplot(top_pw,
                           aes(x = reorder(plot_label, -median_bmd),
                               y = median_bmd, fill = is_tpod)) +
        geom_col(alpha = 0.85, show.legend = FALSE) +
        scale_fill_manual(values = c("FALSE" = "#2196F3", "TRUE" = "#FF5722")) +
        coord_flip() +
        geom_hline(yintercept = tpod_value, linetype = "dashed",
                   color = "#FF5722", linewidth = 0.7) +
        labs(title = paste("Pathway Sensitivity \u2014", opt$treatment),
             subtitle = paste0("NTP 2018 | tPOD = ", round(tpod_value, 4),
                               " \u03bcM (", tpod_row$pathway_name, ")"),
             x = "", y = expression(paste("Median BMD (", mu, "M)"))) +
        theme_bw(base_size = 11) +
        theme(plot.title = element_text(size = 13, face = "bold"),
              plot.subtitle = element_text(size = 9, color = "grey40"),
              axis.text.y = element_text(size = 8))
      ggsave(file.path(opt$outdir, "pathway_sensitivity.png"), p_pathway,
             width = 12, height = max(6, 0.35 * n_plot_pw), dpi = 300)

      # ── Per-pathway dose-response curves (top N pathways) ───────────────────
      # gene2pathway$gene_id holds ENSEMBL IDs; bmd_gene_ids aligns row-for-row with valid_efsa
      # (mapping symbol-only matrices to ENSEMBL so pathway curve plots work for them too).
      cat("\nGenerating per-pathway dose-response curve plots...\n")
      N_PATHWAY_CURVES <- min(10, nrow(ntp_pass))
      dose_max_pw <- max(final_meta$dose_numeric)

      plot_one_pathway_curve <- function(pw_row) {
        pid <- pw_row$pathway_id
        members <- gene2pathway[gene2pathway$pathway_id == pid, , drop = FALSE]
        members <- members[!duplicated(members$gene_id), , drop = FALSE]
        subset_res <- valid_efsa[bmd_gene_ids %in% members$gene_id, , drop = FALSE]
        if (nrow(subset_res) == 0) return(NULL)

        p <- tryCatch(
          curvesplot(subset_res, xmax = dose_max_pw, dose_log_transfo = FALSE,
                     addBMD = TRUE, BMDtype = "zSD",
                     line.size = 0.6, line.alpha = 0.6,
                     point.size = 1.2, point.alpha = 0.6) +
            geom_vline(xintercept = pw_row$median_bmd, linetype = "dashed",
                       color = "#FF5722", linewidth = 0.6) +
            labs(
              title = paste0(pw_row$pathway_name, " (", pid, ")"),
              subtitle = paste0(nrow(subset_res), "/", pw_row$total_genes, " genes (",
                                 pw_row$coverage_pct, "% coverage) — median BMD = ",
                                 round(pw_row$median_bmd, 4),
                                 " \u03bcM (dashed line) — points = each gene's own BMD")
            ) +
            theme(plot.title = element_text(size = 12, face = "bold"),
                  plot.subtitle = element_text(size = 8.5, color = "grey40")),
          error = function(e) { cat("  curvesplot failed for", pid, ":", conditionMessage(e), "\n"); NULL }
        )
        if (is.null(p)) return(NULL)

        safe_id <- gsub("[^A-Za-z0-9_.-]", "_", pid)
        fname <- paste0("pathway_curve_", safe_id, ".png")
        ggsave(file.path(opt$outdir, fname), p, width = 8, height = 6, dpi = 300)
        list(pathway_id = pid, file = fname, n_curves = nrow(subset_res))
      }

      pathway_curve_files <- list()
      for (i in seq_len(N_PATHWAY_CURVES)) {
        res <- tryCatch(plot_one_pathway_curve(ntp_pass[i, , drop = FALSE]), error = function(e) {
          cat("  curve plot failed for", ntp_pass$pathway_id[i], ":", conditionMessage(e), "\n")
          NULL
        })
        if (!is.null(res)) pathway_curve_files[[length(pathway_curve_files) + 1]] <- res
      }
      cat("  Pathway curve plots written:", length(pathway_curve_files), "/",
          N_PATHWAY_CURVES, "\n")
      tpod_summary$pathway_curve_files <- pathway_curve_files

      write_json(tpod_summary, file.path(opt$outdir, "tpod_summary.json"),
                 pretty = TRUE, auto_unbox = TRUE, na = "null")
      cat("tPOD outputs saved\n")

    } else {
      cat("No pathways passed NTP criteria\n")
    }
  } else {
    cat("No gene-pathway mappings found\n")
  }
} else if (bmd_performed) {
  cat("Too few valid BMDs for pathway analysis\n")
}

write_json(list(
  treatment              = opt$treatment,
  control                = opt$control,
  total_genes_final      = nrow(final_counts),
  total_samples_final    = ncol(final_counts),
  dose_levels            = length(unique(dose_vec)),
  tested_doses           = sort(unique(as.numeric(dose_vec))),
  genes_selected         = n_selected,
  models_fitted          = n_fitted,
  batch_corrected        = FALSE,
  batch_adjusted_dromics = batch_adjusted_dromics,
  batch_corrected_pca    = batch_corrected_pca,
  pca_outliers_flagged   = length(pca_result$outliers),
  pathway_universe       = opt$pathway_universe,
  use_msigdb             = isTRUE(opt$use_msigdb),
  include_c2_cgp         = isTRUE(opt$include_c2_cgp),
  bmd_performed          = bmd_performed,
  bmd_summary            = if (bmd_performed) bmd_summary else NULL,
  model_quality          = if (exists("model_quality_summary")) model_quality_summary else NULL,
  tpod_performed         = tpod_performed,
  tpod_summary           = if (tpod_performed) tpod_summary else NULL,
  n_pathways_tested      = n_pathways_pass
), file.path(opt$outdir, "dromics_summary.json"), pretty = TRUE, auto_unbox = TRUE, na = "null")

writeLines(capture.output(sessionInfo()), file.path(opt$outdir, "sessionInfo.txt"))

cat("\n=== DRomics Complete ===\n")
