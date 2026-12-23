#!/usr/bin/env Rscript
# ============================================================
#  run_deseq2.R — DESeq2 Differential Expression Analysis (Phase 2)
#  Runs AFTER user reviews QC and confirms exclusions.
#
#  IMPORTANT — batch correction policy:
#    Batch correction is applied ONLY for PCA visualisation.
#    DESeq2 always receives RAW integer counts.
#    If a non-confounded Batch column is present it is included
#    in the DESeq2 design formula as a covariate instead.
# ============================================================

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option("--counts",          type = "character", help = "Count matrix file"),
  make_option("--metadata",        type = "character", help = "Metadata file (CSV/XLSX)"),
  make_option("--treatment",       type = "character", help = "Treatment name"),
  make_option("--control",         type = "character", help = "Control name"),
  make_option("--outdir",          type = "character", default = "."),
  make_option("--fdr_strict",      type = "double",    default = 0.01),
  make_option("--fdr_relaxed",     type = "double",    default = 0.05),
  make_option("--log2fc",          type = "double",    default = 1.0),
  make_option("--cpm_thresh",      type = "double",    default = 1.0),
  make_option("--min_prop",        type = "double",    default = 0.75),
  make_option("--read_thresh",     type = "integer",   default = 1000000L),
  make_option("--design_mode",     type = "character", default = "auto",
              help = "Design mode: auto, pooled, or per_dose"),
  make_option("--shrink_lfc",      type = "logical",   default = FALSE,
              help = "Optional display-only ashr LFC shrinkage (default: FALSE; NA if ashr absent)"),
  make_option("--exclude_samples", type = "character", default = NULL)
)

opt <- parse_args(OptionParser(option_list = option_list))
if (!(opt$design_mode %in% c("auto", "pooled", "per_dose"))) {
  stop("Invalid --design_mode '", opt$design_mode, "'. Must be one of: auto, pooled, per_dose.")
}

# Source shared utilities (try scripts/ dir, then current dir)
script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
utils_path <- file.path(script_dir, "utils.R")
if (!file.exists(utils_path)) utils_path <- file.path(getwd(), "utils.R")
if (!file.exists(utils_path)) stop("Cannot find utils.R")
source(utils_path)

suppressPackageStartupMessages({
  library(ggplot2); library(ggrepel); library(org.Hs.eg.db)
})

if (!dir.exists(opt$outdir)) dir.create(opt$outdir, recursive = TRUE)

cat("=== DESeq2 Differential Expression Analysis ===\n")
cat("Treatment:", opt$treatment, "\n")
cat("Control:  ", opt$control, "\n")
cat("Design:   ", opt$design_mode, "\n")
cat("Output:   ", opt$outdir, "\n\n")

# ── Load & prepare ─────────────────────────────────────────────────────────────
counts_mat    <- read_count_matrix(opt$counts)
metadata_full <- load_metadata(opt$metadata)
metadata_full <- validate_metadata_columns(metadata_full, require_dose = FALSE)

trt_name  <- trimws(as.character(opt$treatment))
ctrl_name <- trimws(as.character(opt$control))

meta_sub <- metadata_full[metadata_full$Treatment %in% c(trt_name, ctrl_name), , drop = FALSE]
if (nrow(meta_sub) == 0) {
  stop("No metadata rows matched treatment='", trt_name, "' or control='", ctrl_name, "'.")
}

is_ctrl <- classify_control(meta_sub, ctrl_name)
has_dose_col <- "Dose" %in% colnames(meta_sub)
dose_chr <- if (has_dose_col) trimws(as.character(meta_sub$Dose)) else rep("1", nrow(meta_sub))
dose_slug <- gsub("[^A-Za-z0-9_]", "_", gsub("\\.", "p", dose_chr))

meta_sub$group     <- ifelse(is_ctrl, "Control", paste0("Treated_", dose_slug, "uM"))
meta_sub$condition <- ifelse(is_ctrl, "Control", "Treated")
rownames(meta_sub) <- meta_sub$Sample_Name

# ── Step 1: align & filter on RAW counts ──────────────────────────────────────
aligned  <- align_samples(counts_mat, meta_sub, opt$exclude_samples)
filtered <- filter_samples_and_genes(
  aligned$counts, aligned$meta,
  read_thresh = opt$read_thresh,
  group_col   = "group",
  cpm_thresh  = opt$cpm_thresh,
  min_prop    = opt$min_prop
)

n_ctrl_filt <- sum(filtered$meta$condition == "Control")
n_trt_filt  <- sum(filtered$meta$condition != "Control")
if (n_ctrl_filt < 2 || n_trt_filt < 2) {
  stop(sprintf(
    "Insufficient replicates after filtering: %d Control and %d Treated samples (need at least 2 of each).",
    n_ctrl_filt, n_trt_filt
  ))
}

# ── Step 2: batch correction FOR PCA VISUALISATION ONLY ───────────────────────
# bc$counts must NEVER be passed to DESeq2.
# If a Batch column exists we include it as a covariate in the design instead.
has_batch           <- "Batch" %in% colnames(filtered$meta) &&
                        nlevels(as.factor(filtered$meta$Batch)) > 1
batch_corrected_pca <- FALSE

pca_group_col <- if (length(unique(filtered$meta$group[filtered$meta$condition != "Control"])) > 1) {
  "group"
} else {
  "condition"
}

if (has_batch) {
  bc <- apply_batch_correction(filtered$counts, filtered$meta, group_col = pca_group_col)
  batch_corrected_pca <- bc$corrected
  # PCA outlier detection on batch-corrected data (visualisation clarity only)
  pca_result <- detect_pca_outliers(
    bc$counts, filtered$meta, opt$outdir,
    group_col       = pca_group_col,
    batch_corrected = batch_corrected_pca
  )
  if (batch_corrected_pca) {
    cat("Note: PCA used batch-corrected counts for visualisation only.\n")
    cat("DESeq2 will receive RAW counts with Batch as a design covariate (if not confounded).\n\n")
  }
} else {
  # No batch — PCA on raw counts directly
  pca_result <- detect_pca_outliers(
    filtered$counts, filtered$meta, opt$outdir,
    group_col       = pca_group_col,
    batch_corrected = FALSE
  )
}

# ── Step 3: RAW counts → DESeq2 ───────────────────────────────────────────────
final_counts <- filtered$counts   # always raw integer counts
final_meta   <- filtered$meta
cat("Final:", ncol(final_counts), "samples |", nrow(final_counts), "genes\n\n")

# Determine treated doses using condition != "Control" (not Type == "treatment")
unique_doses <- if ("Dose" %in% colnames(final_meta)) {
  d <- final_meta$Dose[final_meta$condition != "Control"]
  sort(unique(d[!is.na(d) & nzchar(trimws(as.character(d)))]))
} else {
  character(0)
}

# ── Final PCA plot ────────────────────────────────────────────────────────────
# Uses batch-corrected counts (if batch exists) for cleaner visualisation.
# DESeq2 still receives RAW counts — this PCA is for display only.
if (has_batch && batch_corrected_pca) {
  cat("Final PCA: using batch-corrected VST counts (visualisation only)\n")
  pca_counts_for_plot <- bc$counts  # batch-corrected from Step 2
  pca_title <- "PCA \u2014 batch-corrected VST (visualisation only)"
} else {
  cat("Final PCA: using raw VST counts (no batch correction)\n")
  pca_counts_for_plot <- final_counts
  pca_title <- "PCA \u2014 VST counts"
}

pca2     <- prcomp(t(assay(safe_vst(
  DESeqDataSetFromMatrix(pca_counts_for_plot, final_meta, ~1), blind = TRUE))))
pca_df           <- as.data.frame(pca2$x)
pca_df$condition <- final_meta$condition
pca_df$batch     <- as.factor(if (has_batch) final_meta$Batch else rep("1", nrow(pca_df)))
pct <- round(100 * pca2$sdev^2 / sum(pca2$sdev^2))

p_pca <- ggplot(pca_df, aes(PC1, PC2, color = condition, shape = batch,
                              label = rownames(pca_df))) +
  geom_point(size = 4, alpha = 0.8) +
  geom_text_repel(size = 3, max.overlaps = 15) +
  labs(title = pca_title,
       subtitle = if (has_batch && batch_corrected_pca)
         "Note: DESeq2 receives raw counts with Batch as design covariate" else NULL,
       x = paste0("PC1: ", pct[1], "%"),
       y = paste0("PC2: ", pct[2], "%")) +
  theme_bw()
ggsave(file.path(opt$outdir, "Final_PCA_Plot.png"), p_pca,
       width = 12, height = 8, dpi = 300)

# ── DESeq2 design — check batch confounding & choose per-dose vs pooled ───────
# IMPORTANT: DESeq2 always receives final_counts (RAW integer counts), never bc$counts
cat("Confirming: DESeq2 input is RAW counts (", nrow(final_counts), "genes x",
    ncol(final_counts), "samples)\n")
final_meta$condition <- relevel(droplevels(as.factor(final_meta$condition)), ref = "Control")
final_meta$group     <- relevel(droplevels(as.factor(final_meta$group)), ref = "Control")

# Gene symbol mapping
all_gene_symbols <- resolve_gene_symbols(rownames(final_counts), count_matrix = counts_mat)

use_per_dose_primary <- (length(unique_doses) > 1) && (opt$design_mode != "pooled")
primary_design_col   <- if (use_per_dose_primary) "group" else "condition"

batch_check <- if (has_batch) {
  check_batch_confounding(final_meta, primary_design_col)
} else {
  list(usable = FALSE, reason = "no_batch")
}

use_batch_in_design <- isTRUE(batch_check$usable)
if (has_batch && !use_batch_in_design) {
  warning(sprintf(
    "Batch column cannot be included in DESeq2 design (~ Batch + %s): %s — falling back to ~ %s",
    primary_design_col, batch_check$reason, primary_design_col
  ))
}
if (use_batch_in_design) {
  final_meta$Batch <- droplevels(as.factor(final_meta$Batch))
}

# Optional display-only ashr shrinkage (never falls back to type='normal',
# and always preserves unshrunk Wald 'stat' for downstream KE scoring).
attach_shrunk_lfc <- function(dds_obj, res_obj, res_df, do_shrink = FALSE) {
  res_df$shrunk_log2FC <- NA_real_
  shrunk_ok <- FALSE
  if (isTRUE(do_shrink)) {
    if (requireNamespace("ashr", quietly = TRUE)) {
      sh <- tryCatch(
        as.data.frame(DESeq2::lfcShrink(dds_obj, res = res_obj, type = "ashr")),
        error = function(e) {
          warning("ashr lfcShrink failed: ", conditionMessage(e), " — leaving shrunk_log2FC as NA")
          NULL
        }
      )
      if (!is.null(sh) && "log2FoldChange" %in% colnames(sh)) {
        m_idx <- match(res_df$ensembl_id, rownames(sh))
        res_df$shrunk_log2FC <- ifelse(!is.na(m_idx), sh$log2FoldChange[m_idx], NA_real_)
        shrunk_ok <- TRUE
      }
    } else {
      warning("--shrink_lfc TRUE requested, but 'ashr' is not installed — leaving shrunk_log2FC as NA")
    }
  }
  list(df = res_df, shrunk = shrunk_ok)
}

# Unified per-dose contrast writer (used by both per_dose and secondary pooled modes).
# Emits existing Dose_DEG_*.csv (!is.na(padj)) AND Dose_Full_*.csv (!is.na(pvalue),
# keeping independent-filtering padj=NA rows while dropping Cook's-outlier pvalue=NA rows),
# plus structured dose_contrasts metadata with exact numeric doses.
write_dose_contrasts <- function(dds_dose, final_meta, all_gene_symbols, outdir, shrink_lfc = FALSE) {
  treated_coefs <- resultsNames(dds_dose)[grepl("^group_Treated", resultsNames(dds_dose))]
  manifest <- list()
  any_shrunk <- FALSE
  n_ctrl <- sum(final_meta$condition == "Control")
  for (comp in treated_coefs) {
    res_c <- results(dds_dose, name = comp)
    r_full <- as.data.frame(res_c)
    r_full$ensembl_id  <- rownames(r_full)
    r_full$gene_symbol <- all_gene_symbols[r_full$ensembl_id]
    sh_out <- attach_shrunk_lfc(dds_dose, res_c, r_full, do_shrink = shrink_lfc)
    r_full <- sh_out$df
    if (isTRUE(sh_out$shrunk)) any_shrunk <- TRUE

    # Full table retains independent-filtering rows (padj = NA, valid pvalue)
    # and drops Cook's-outlier rows (pvalue = NA).
    r_full <- r_full[!is.na(r_full$pvalue), , drop = FALSE]
    r_deg  <- r_full[!is.na(r_full$padj), , drop = FALSE]

    clean_name <- gsub("group_|_vs_Control", "", comp)
    deg_file   <- paste0("Dose_DEG_", clean_name, ".csv")
    full_file  <- paste0("Dose_Full_", clean_name, ".csv")
    write.csv(r_deg,  file.path(outdir, deg_file),  row.names = FALSE)
    write.csv(r_full, file.path(outdir, full_file), row.names = FALSE)

    grp_rows <- final_meta[final_meta$group == clean_name, , drop = FALSE]
    d_val <- if (nrow(grp_rows) > 0 && "Dose" %in% colnames(grp_rows)) {
      suppressWarnings(as.numeric(as.character(grp_rows$Dose[1L])))
    } else NA_real_
    d_lbl <- if (!is.na(d_val)) paste0(d_val, " uM") else clean_name

    manifest[[length(manifest) + 1L]] <- list(
      contrast_id    = clean_name,
      group          = clean_name,
      dose           = d_val,
      dose_label     = d_lbl,
      file           = deg_file,
      full_file      = full_file,
      n_treated      = as.integer(nrow(grp_rows)),
      n_control      = as.integer(n_ctrl),
      n_genes_tested = as.integer(nrow(r_full))
    )
  }
  if (length(manifest) > 1L) {
    d_ord <- vapply(manifest, function(x) if (is.na(x$dose)) Inf else x$dose, numeric(1))
    manifest <- manifest[order(d_ord)]
  }
  list(manifest = manifest, any_shrunk = any_shrunk)
}

dose_contrasts_manifest <- list()
lfc_shrunk_flag <- FALSE

if (use_per_dose_primary) {
  design_formula <- if (use_batch_in_design) ~ Batch + group else ~ group
  cat("DESeq2 design (multi-dose within-dose dispersion):", deparse(design_formula), "\n")
  dds_dose <- DESeqDataSetFromMatrix(countData = final_counts, colData = final_meta,
                                     design = design_formula)
  dds_dose <- DESeq(dds_dose)

  treated_coefs <- resultsNames(dds_dose)[grepl("^group_Treated", resultsNames(dds_dose))]
  if (length(treated_coefs) == 0) {
    stop("No treated group coefficients found in DESeq2 model resultsNames().")
  }

  # Emit per-dose DEG + Full CSVs from the single within-dose fit
  cat("Writing per-dose DEG + Full tables (", length(treated_coefs), "doses)...\n")
  dc_out <- write_dose_contrasts(dds_dose, final_meta, all_gene_symbols, opt$outdir, shrink_lfc = opt$shrink_lfc)
  dose_contrasts_manifest <- dc_out$manifest
  if (isTRUE(dc_out$any_shrunk)) lfc_shrunk_flag <- TRUE

  # Primary All_Results.csv contrast: equal-weighted average of treated doses vs Control
  dds_primary <- dds_dose
  res <- results(
    dds_dose,
    contrast   = list(treated_coefs),
    listValues = c(1 / length(treated_coefs), -1)
  )
} else {
  design_formula <- if (use_batch_in_design) ~ Batch + condition else ~ condition
  cat("DESeq2 design:", deparse(design_formula), "\n")
  dds <- DESeqDataSetFromMatrix(countData = final_counts, colData = final_meta,
                                 design = design_formula)
  dds <- DESeq(dds)
  dds_primary <- dds
  res <- results(dds, name = "condition_Treated_vs_Control")
}

res_full_df             <- as.data.frame(res)
res_full_df$ensembl_id  <- rownames(res_full_df)
res_full_df$gene_symbol <- all_gene_symbols[res_full_df$ensembl_id]
sh_prim                 <- attach_shrunk_lfc(dds_primary, res, res_full_df, do_shrink = opt$shrink_lfc)
res_full_df             <- sh_prim$df
if (isTRUE(sh_prim$shrunk)) lfc_shrunk_flag <- TRUE
res_full_df             <- res_full_df[!is.na(res_full_df$pvalue), , drop = FALSE]
res_full_df             <- res_full_df[order(is.na(res_full_df$padj), res_full_df$padj, res_full_df$pvalue), , drop = FALSE]

res_df <- res_full_df[!is.na(res_full_df$padj), , drop = FALSE]
res_df <- res_df[order(res_df$padj), , drop = FALSE]

sig_df  <- res_df[res_df$padj < opt$fdr_relaxed & abs(res_df$log2FoldChange) > opt$log2fc, , drop = FALSE]
up_df   <- sig_df[sig_df$log2FoldChange >  opt$log2fc, , drop = FALSE]
down_df <- sig_df[sig_df$log2FoldChange < -opt$log2fc, , drop = FALSE]

cat("DEGs (FDR<", opt$fdr_relaxed, ", |log2FC|>", opt$log2fc, "):", nrow(sig_df), "\n")
cat("Up:", nrow(up_df), "| Down:", nrow(down_df), "\n\n")

write.csv(res_full_df, file.path(opt$outdir, "All_Results_Full.csv"),     row.names = FALSE)
write.csv(res_df,      file.path(opt$outdir, "All_Results.csv"),          row.names = FALSE)
write.csv(sig_df,      file.path(opt$outdir, "Custom_Filtered_DEGs.csv"), row.names = FALSE)
write.csv(up_df,       file.path(opt$outdir, "Upregulated_Genes.csv"),    row.names = FALSE)
write.csv(down_df,     file.path(opt$outdir, "Downregulated_Genes.csv"),  row.names = FALSE)

# ── Volcano ───────────────────────────────────────────────────────────────────
res_df$significance <- "Not significant"
res_df$significance[res_df$padj < opt$fdr_relaxed & res_df$log2FoldChange >  opt$log2fc] <- "Upregulated"
res_df$significance[res_df$padj < opt$fdr_relaxed & res_df$log2FoldChange < -opt$log2fc] <- "Downregulated"

top_genes <- res_df %>%
  filter(significance != "Not significant") %>% arrange(padj) %>% head(15)

p_vol <- ggplot(res_df, aes(log2FoldChange, -log10(padj), color = significance)) +
  geom_point(alpha = 0.5, size = 1) +
  scale_color_manual(values = c(Upregulated     = "red",
                                 Downregulated   = "blue",
                                 "Not significant" = "grey70")) +
  geom_vline(xintercept = c(-opt$log2fc, opt$log2fc), linetype = "dashed") +
  geom_hline(yintercept = -log10(opt$fdr_relaxed),     linetype = "dashed") +
  geom_text_repel(data = top_genes,
                  aes(label = ifelse(!is.na(gene_symbol), gene_symbol, ensembl_id)),
                  size = 3, max.overlaps = 10) +
  labs(title = paste("Volcano:", opt$treatment, "vs", opt$control),
       x = "log2FC", y = "-log10(padj)") +
  theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(opt$outdir, "Volcano_Plot.png"), p_vol,
       width = 10, height = 8, dpi = 300)

# ── Secondary per-dose DEG (only when pooled mode was explicitly requested on multi-dose) ──
if (!use_per_dose_primary && length(unique_doses) > 1) {
  cat("Dose-response DEG (secondary per-dose fit)...\n")
  dose_batch_chk <- if (has_batch) check_batch_confounding(final_meta, "group") else list(usable = FALSE, reason = "no_batch")
  if (has_batch && !dose_batch_chk$usable) {
    warning(sprintf(
      "Batch column cannot be included in per-dose DESeq2 design (~ Batch + group): %s — falling back to ~ group",
      dose_batch_chk$reason
    ))
  }
  dose_formula <- if (isTRUE(dose_batch_chk$usable)) ~ Batch + group else ~ group
  dds_dose <- DESeqDataSetFromMatrix(final_counts, final_meta, dose_formula)
  dds_dose <- DESeq(dds_dose)

  dc_out <- write_dose_contrasts(dds_dose, final_meta, all_gene_symbols, opt$outdir, shrink_lfc = opt$shrink_lfc)
  dose_contrasts_manifest <- dc_out$manifest
  if (isTRUE(dc_out$any_shrunk)) lfc_shrunk_flag <- TRUE
}

# ── Summary JSON ──────────────────────────────────────────────────────────────
write_json(list(
  treatment              = opt$treatment,
  control                = opt$control,
  design_mode            = opt$design_mode,
  design_formula         = paste(deparse(design_formula), collapse = ""),
  total_genes            = nrow(res_df),
  total_genes_full       = nrow(res_full_df),
  lfc_shrunk             = lfc_shrunk_flag,
  dose_contrasts         = dose_contrasts_manifest,
  sig_strict             = sum(res_df$padj < opt$fdr_strict & abs(res_df$log2FoldChange) > opt$log2fc, na.rm = TRUE),
  sig_relaxed            = nrow(sig_df),
  upregulated            = nrow(up_df),
  downregulated          = nrow(down_df),
  samples_analyzed       = ncol(final_counts),
  genes_analyzed         = nrow(final_counts),
  batch_corrected        = FALSE,                # DESeq2 always gets raw counts
  batch_as_covariate     = use_batch_in_design,  # TRUE if non-confounded Batch included in design
  batch_corrected_pca    = batch_corrected_pca,
  pca_outliers_flagged   = length(pca_result$outliers),
  doses_analyzed         = length(unique_doses)
), file.path(opt$outdir, "analysis_summary.json"), pretty = TRUE, auto_unbox = TRUE, na = "null")

writeLines(capture.output(sessionInfo()), file.path(opt$outdir, "sessionInfo.txt"))

cat("\n=== DESeq2 Complete ===\n")
