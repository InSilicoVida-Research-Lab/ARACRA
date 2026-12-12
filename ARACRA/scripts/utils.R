#!/usr/bin/env Rscript
# ============================================================
#  utils.R — Shared functions for DESeq2 and DRomics scripts
#  Source this from run_deseq2.R and run_dromics.R
# ============================================================

suppressPackageStartupMessages({
  library(DESeq2); library(edgeR); library(sva)
  library(dplyr); library(readxl); library(stringr)
  library(jsonlite); library(org.Hs.eg.db)
})

# ── Load metadata (CSV or XLSX) ───────────────────────────────────────────────
load_metadata <- function(path) {
  cat("Reading metadata:", path, "\n")
  if (grepl("\\.xlsx?$", path, ignore.case = TRUE))
    as.data.frame(readxl::read_excel(path))
  else
    read.csv(path, stringsAsFactors = FALSE)
}

# ── Load count matrix (featureCounts, CSV, TSV) ───────────────────────────────
read_count_matrix <- function(path) {
  cat("Reading counts:", path, "\n")
  first_lines <- readLines(path, n = 3)

  is_fc_format <- any(grepl("^#", first_lines)) ||
    any(grepl("Geneid.*Chr.*Start.*End.*Strand.*Length", first_lines))

  if (is_fc_format) {
    skip <- sum(grepl("^#", first_lines))
    raw <- tryCatch(
      read.table(path, header = TRUE, sep = "\t", comment.char = "",
                 stringsAsFactors = FALSE, skip = skip, check.names = FALSE),
      error = function(e)
        read.table(path, header = TRUE, sep = "\t", comment.char = "",
                   stringsAsFactors = FALSE, skip = skip, fill = TRUE,
                   check.names = FALSE)
    )
    len_idx <- if ("Length" %in% colnames(raw)) which(colnames(raw) == "Length") else 6
    mat <- raw[, (len_idx + 1):ncol(raw), drop = FALSE]
    rownames(mat) <- if ("Geneid" %in% colnames(raw)) raw$Geneid else raw[, 1]
  } else {
    sep <- if (grepl("\\.csv$", path, ignore.case = TRUE)) "," else "\t"
    # Auto-detect separator if ambiguous
    if (!grepl("\\.(csv|tsv|out)$", path, ignore.case = TRUE)) {
      if (grepl("\t", first_lines[1])) sep <- "\t" else sep <- ","
    }
    raw <- read.table(path, header = TRUE, sep = sep, stringsAsFactors = FALSE,
                      check.names = FALSE, row.names = 1)
    mat <- raw
  }

  # Clean column names: extract SRR/ERR/DRR IDs or use as-is
  clean <- str_extract(colnames(mat), "SRR[0-9]+|ERR[0-9]+|DRR[0-9]+")
  still_na <- is.na(clean)
  if (any(still_na)) {
    clean[still_na] <- ifelse(
      grepl("[/\\\\]", colnames(mat)[still_na]),
      gsub("\\.[^.]*$", "", basename(colnames(mat)[still_na])),
      colnames(mat)[still_na]
    )
  }
  colnames(mat) <- clean

  # Convert to integer matrix (critical for DESeq2 — salmon counts are floats)
  mat <- as.matrix(mat)
  mode(mat) <- "numeric"
  mat[is.na(mat)] <- 0
  mat <- round(mat)
  storage.mode(mat) <- "integer"

  # ── Parse gene IDs from rownames ──
  # Handle pipe-delimited salmon/GENCODE IDs:
  #   ENST...|ENSG...|OTTHUMG...|...|SYMBOL-NNN|SYMBOL|LENGTH|biotype|
  # Extract gene_symbol and ENSG from these, then aggregate to gene level
  raw_ids <- rownames(mat)

  if (any(grepl("\\|", raw_ids))) {
    cat("Detected pipe-delimited IDs (salmon/GENCODE format) — parsing...\n")
    # Parse: field 2 = ENSG, field 6 = gene symbol (in GENCODE format)
    parts <- strsplit(raw_ids, "\\|")
    n_fields <- sapply(parts, length)

    # Extract ENSG ID (field 2) and gene symbol (field 6)
    ensg_ids <- sapply(parts, function(p) if (length(p) >= 2) p[2] else p[1])
    gene_syms <- sapply(parts, function(p) if (length(p) >= 6) p[6] else "")

    # Strip version numbers from ENSG IDs
    ensg_ids <- sub("\\.\\d+$", "", ensg_ids)

    # Aggregate transcript counts to gene level using ENSG IDs
    cat("Aggregating", nrow(mat), "transcripts to gene level...\n")
    gene_counts <- list()
    for (i in seq_len(nrow(mat))) {
      gid <- ensg_ids[i]
      if (is.null(gene_counts[[gid]])) {
        gene_counts[[gid]] <- mat[i, , drop = FALSE]
      } else {
        gene_counts[[gid]] <- gene_counts[[gid]] + mat[i, , drop = FALSE]
      }
    }
    agg_mat <- do.call(rbind, gene_counts)
    rownames(agg_mat) <- names(gene_counts)
    storage.mode(agg_mat) <- "integer"

    # Build gene symbol lookup (ENSG -> symbol)
    sym_lookup <- setNames(gene_syms, ensg_ids)
    sym_lookup <- sym_lookup[!duplicated(names(sym_lookup))]
    # Remove empty/NA symbols
    sym_lookup <- sym_lookup[nchar(sym_lookup) > 0 & sym_lookup != ""]

    cat("Aggregated:", nrow(agg_mat), "genes from", nrow(mat), "transcripts\n")
    mat <- agg_mat
    attr(mat, "gene_symbol_lookup") <- sym_lookup
  } else if (any(grepl("^ENST", raw_ids))) {
    # Transcript-level ENST IDs without pipe delimiter — strip versions
    cat("Detected ENST IDs — stripping version numbers\n")
    rownames(mat) <- sub("\\.\\d+$", "", raw_ids)
  } else if (any(grepl("^ENSG", raw_ids))) {
    # Gene-level ENSG IDs — strip versions
    rownames(mat) <- sub("\\.\\d+$", "", raw_ids)
  }

  cat("Final matrix:", nrow(mat), "genes x", ncol(mat), "samples\n")
  mat
}

# ── Resolve gene symbols from IDs ─────────────────────────────────────────────
resolve_gene_symbols <- function(gene_ids, count_matrix = NULL) {
  # First try: use the lookup embedded in the count matrix (from pipe-delimited parsing)
  sym_lookup <- NULL
  if (!is.null(count_matrix)) {
    sym_lookup <- attr(count_matrix, "gene_symbol_lookup")
  }

  symbols <- rep(NA_character_, length(gene_ids))
  names(symbols) <- gene_ids

  # Apply embedded lookup first
  if (!is.null(sym_lookup)) {
    matched <- sym_lookup[gene_ids]
    valid <- !is.na(matched) & nchar(matched) > 0
    symbols[valid] <- matched[valid]
    cat("Gene symbols from embedded lookup:", sum(valid), "/", length(gene_ids), "\n")
  }

  # For remaining NAs, try org.Hs.eg.db
  still_na <- is.na(symbols)
  if (any(still_na)) {
    ensg_ids <- gene_ids[still_na]
    db_symbols <- tryCatch(
      mapIds(org.Hs.eg.db, keys = ensg_ids, column = "SYMBOL",
             keytype = "ENSEMBL", multiVals = "first"),
      error = function(e) {
        cat("org.Hs.eg.db lookup failed:", e$message, "\n")
        setNames(rep(NA_character_, length(ensg_ids)), ensg_ids)
      }
    )
    matched2 <- !is.na(db_symbols)
    symbols[still_na][matched2] <- db_symbols[matched2]
    cat("Gene symbols from org.Hs.eg.db:", sum(matched2), "/", sum(still_na), "\n")
  }

  # Final fallback: use the ID itself
  symbols[is.na(symbols)] <- gene_ids[is.na(symbols)]
  symbols
}

# ── Resolve ENSEMBL IDs from gene symbols (reverse of resolve_gene_symbols) ──
# Needed when the count matrix is already keyed by gene symbol rather than
# ENSEMBL ID (e.g. TempO-Seq / other targeted panels, where probe IDs are
# "SYMBOL_probeNum"). Pathway-mapping code downstream (GO/KEGG/MSigDB, all
# keyed by ENSEMBL) needs real ENSEMBL IDs to intersect against -- without
# this, every gene silently fails to map to any pathway (0 mappings), even
# though the genes themselves are perfectly valid, well-annotated symbols.
resolve_ensembl_ids <- function(gene_ids) {
  is_ensg <- grepl("^ENSG", gene_ids)
  ensembl <- rep(NA_character_, length(gene_ids))
  names(ensembl) <- gene_ids
  ensembl[is_ensg] <- gene_ids[is_ensg]

  need_lookup <- !is_ensg
  if (any(need_lookup)) {
    symbols <- gene_ids[need_lookup]
    db_ensembl <- tryCatch(
      mapIds(org.Hs.eg.db, keys = symbols, column = "ENSEMBL",
             keytype = "SYMBOL", multiVals = "first"),
      error = function(e) {
        cat("Symbol->ENSEMBL lookup failed:", e$message, "\n")
        setNames(rep(NA_character_, length(symbols)), symbols)
      }
    )
    matched <- !is.na(db_ensembl)
    ensembl[need_lookup][matched] <- db_ensembl[matched]
    cat("ENSEMBL IDs resolved from gene symbols:", sum(matched), "/", length(symbols), "\n")
  }
  ensembl
}

# ── Align samples between counts and metadata ─────────────────────────────────
align_samples <- function(counts_mat, meta_sub, exclude_samples_str = NULL) {
  common <- intersect(colnames(counts_mat), rownames(meta_sub))
  cat("Common samples between counts and metadata:", length(common), "\n")
  if (length(common) == 0) {
    cat("Count matrix columns (first 10):",
        paste(head(colnames(counts_mat), 10), collapse = ", "), "\n")
    cat("Metadata Sample_Names (first 10):",
        paste(head(rownames(meta_sub), 10), collapse = ", "), "\n")
    stop("No common samples found! Check that Sample_Name matches count matrix columns.")
  }

  # Apply user-confirmed exclusions
  if (!is.null(exclude_samples_str) && nchar(trimws(exclude_samples_str)) > 0) {
    user_excl <- trimws(strsplit(exclude_samples_str, ",")[[1]])
    user_excl <- user_excl[nchar(user_excl) > 0]
    if (length(user_excl) > 0) {
      cat("Excluding samples:", paste(user_excl, collapse = ", "), "\n")
      common <- setdiff(common, user_excl)
      cat("Remaining after exclusion:", length(common), "\n")
    }
  }

  # Ensure consistent ordering between counts and metadata
  counts_out <- counts_mat[, common, drop = FALSE]
  meta_out   <- meta_sub[common, , drop = FALSE]
  stopifnot("Sample order mismatch between counts and metadata" =
              identical(colnames(counts_out), rownames(meta_out)))

  list(counts = counts_out, meta = meta_out)
}

# ── Low-read and CPM filtering ────────────────────────────────────────────────
filter_samples_and_genes <- function(counts_sub, meta_sub, read_thresh = 1000000,
                                      group_col = "group", cpm_thresh = 1,
                                      min_prop = 0.75) {
  # Low-read filter
  lib_size <- colSums(counts_sub)
  keep_samp <- lib_size >= read_thresh
  cat("Samples passing read filter (>=", read_thresh, "):",
      sum(keep_samp), "/", length(keep_samp), "\n")
  counts_sub <- counts_sub[, keep_samp]
  meta_sub <- meta_sub[keep_samp, ]

  # CPM gene filter per group
  cpm_mat <- edgeR::cpm(counts_sub)
  keep_genes <- rep(FALSE, nrow(cpm_mat))
  grp_col <- if (group_col %in% colnames(meta_sub)) group_col else "condition"
  if (grp_col %in% colnames(meta_sub)) {
    meta_sub[[grp_col]] <- as.factor(meta_sub[[grp_col]])
    for (grp in levels(meta_sub[[grp_col]])) {
      samps <- intersect(
        rownames(meta_sub[meta_sub[[grp_col]] == grp, ]),
        colnames(cpm_mat)
      )
      if (!length(samps)) next
      prop <- rowSums(cpm_mat[, samps, drop = FALSE] >= cpm_thresh) / length(samps)
      keep_genes[prop >= min_prop] <- TRUE
    }
  } else {
    # Fallback: filter across all samples
    prop <- rowSums(cpm_mat >= cpm_thresh) / ncol(cpm_mat)
    keep_genes[prop >= min_prop] <- TRUE
  }
  cat("Genes after CPM filter:", sum(keep_genes), "/", nrow(counts_sub), "\n")
  counts_sub <- counts_sub[keep_genes, ]

  list(counts = counts_sub, meta = meta_sub)
}

# ── Batch-matched controls ────────────────────────────────────────────────────
# A chemical is often run on only a subset of the plates/batches in a study, while the metadata
# lists every control well. Filtering on Treatment alone therefore pulls in controls from batches
# the chemical was never on, which inflates the control group and makes the design unbalanced.
# This keeps only the control wells that share a Batch with the treated wells.
match_controls_to_batches <- function(meta_sub) {
  if (!"Batch" %in% colnames(meta_sub) || !"Type" %in% colnames(meta_sub)) {
    cat("No Batch/Type column - keeping all control samples\n")
    return(meta_sub)
  }
  is_ctrl <- meta_sub$Type == "control"
  trt_batches <- unique(meta_sub$Batch[!is_ctrl])
  if (!length(trt_batches)) return(meta_sub)

  keep <- !is_ctrl | meta_sub$Batch %in% trt_batches
  n_drop <- sum(!keep)
  meta_sub <- meta_sub[keep, , drop = FALSE]

  is_ctrl <- meta_sub$Type == "control"
  ctrl_batches <- unique(meta_sub$Batch[is_ctrl])
  cat("Batch-matched controls: treatment on", length(trt_batches), "batch(es) [",
      paste(sort(trt_batches), collapse = ", "), "]\n")
  cat("  controls kept:", sum(is_ctrl), "across", length(ctrl_batches),
      "batch(es); dropped", n_drop, "control(s) from batches with no treated wells\n")
  missing <- setdiff(trt_batches, ctrl_batches)
  if (length(missing)) {
    cat("  WARNING: no control wells in batch(es):", paste(sort(missing), collapse = ", "),
        "- those treated wells rely on the shared batch model\n")
  }
  meta_sub
}

# ── Batch correction ──────────────────────────────────────────────────────────
apply_batch_correction <- function(counts, metadata, group_col = "Type") {
  if (!"Batch" %in% colnames(metadata)) {
    cat("No Batch column — skipping batch correction\n")
    return(list(counts = counts, corrected = FALSE))
  }
  batch <- as.factor(metadata$Batch)
  if (nlevels(batch) < 2) {
    cat("Only 1 batch — skipping\n")
    return(list(counts = counts, corrected = FALSE))
  }

  grp <- as.factor(metadata[[group_col]])
  tryCatch({
    if (exists("ComBat_seq", mode = "function")) {
      corrected <- ComBat_seq(counts = counts, batch = batch,
                               group = grp, shrink = FALSE)
      # ComBat_seq can return non-integers — round them
      corrected <- round(corrected)
      # PATCH (GSE296254 analysis): ComBat_seq can extrapolate extreme values for genes with huge
      # between-batch variance (e.g. AFP); values beyond integer range become NA. Fall back to the
      # raw count for those cells. Only affects PCA/QC display; DESeq2 always gets raw counts.
      # A gene is treated as failed if any corrected value is non-finite, beyond integer range, or
      # more than 10x that gene's largest raw count; the whole gene then keeps its raw counts.
      row_max <- apply(counts, 1, max)
      bad <- apply(!is.finite(corrected) | abs(corrected) > .Machine$integer.max |
                     corrected > 10 * pmax(row_max, 1), 1, any)
      if (any(bad)) {
        cat("ComBat_seq extreme values in", sum(bad), "gene(s):",
            paste(head(rownames(corrected)[bad], 20), collapse = ", "), "- keeping raw counts for them\n")
        corrected[bad, ] <- counts[bad, ]
      }
      storage.mode(corrected) <- "integer"
      cat("ComBat_seq batch correction applied\n")
    } else {
      cpm_log <- edgeR::cpm(counts, log = TRUE, prior.count = 1)
      corr_log <- sva::ComBat(dat = cpm_log, batch = batch,
                               mod = model.matrix(~grp), par.prior = TRUE)
      corrected <- round(pmax(2^corr_log - 1, 0))
      storage.mode(corrected) <- "integer"
      cat("sva::ComBat batch correction applied\n")
    }
    list(counts = corrected, corrected = TRUE)
  }, error = function(e) {
    cat("Batch correction failed:", e$message, "— using original counts\n")
    list(counts = counts, corrected = FALSE)
  })
}

# ── VST with automatic fallback for small gene panels ─────────────────────────
# vst()'s default nsub=1000 subsampling assumes a whole-transcriptome dataset
# and errors below that many genes ("less than 'nsub' rows"). TempO-Seq panels
# (and this pipeline's own test fixture) routinely have far fewer — fall back
# to the exact, non-subsampled transformation DESeq2's own error message
# recommends, rather than crashing PCA/QC on every small-panel run.
safe_vst <- function(dds, blind = TRUE) {
  tryCatch(
    vst(dds, blind = blind),
    error = function(e) {
      if (grepl("nsub", conditionMessage(e), fixed = TRUE)) {
        varianceStabilizingTransformation(dds, blind = blind)
      } else {
        stop(e)
      }
    }
  )
}

# Format numbers for logs / plot labels in scientific notation (3 sig. digits).
# BMDs and tPODs span ~10 orders of magnitude, so fixed-decimal rounding
# (e.g. round(x, 4)) silently turns sub-nanomolar values into 0.
fmt_sci <- function(x, digits = 3) {
  ifelse(is.na(x), "NA", formatC(as.numeric(x), format = "e", digits = digits - 1))
}

# ── Study-wide QC reference (fences computed across all uploaded samples) ────
# Fences from a single run (~25 samples, one chemical) are unstable, and one
# strongly responding dose can dominate them. As in R-ODAF, Ncov5 / Nsig80 /
# replicate-correlation fences are computed over the whole study instead.
# Replicate groups are Treatment + Dose. Returns NULL if no reference given.
build_qc_reference <- function(ref_counts_path, ref_meta_path, read_thresh = 0) {
  if (is.null(ref_counts_path) || is.null(ref_meta_path) ||
      !nzchar(ref_counts_path) || !nzchar(ref_meta_path) ||
      !file.exists(ref_counts_path) || !file.exists(ref_meta_path)) {
    return(NULL)
  }
  rc <- read_count_matrix(ref_counts_path)
  rm <- load_metadata(ref_meta_path)
  keep <- intersect(as.character(rm$Sample_Name), colnames(rc))
  rc <- as.matrix(rc[, keep, drop = FALSE])
  rc <- rc[, colSums(rc) >= read_thresh, drop = FALSE]
  rm <- rm[match(colnames(rc), as.character(rm$Sample_Name)), , drop = FALSE]
  groups <- setNames(paste(rm$Treatment, rm$Dose, sep = "|"), colnames(rc))
  cat("QC reference: fences from", ncol(rc), "study samples in",
      length(unique(groups)), "treatment-dose groups\n")
  list(counts = rc, groups = groups)
}

# ── Expression + technical sample QC (writes JSON + PCA plot for app) ───────
# Technical metrics (R-ODAF, Verheijen et al. 2022), on raw counts of all genes:
#   Ncov5  = fraction of genes with >= 5 reads; fail below Q1 - iqr_k*IQR
#   Nsig80 = number of genes holding 80% of reads; fail below Q1 - iqr_k*IQR
#   Gini   = inequality of the read distribution; fail above gini_cutoff
#            (0.95 TempO-Seq, 0.99 RNA-seq)
# Replicate concordance (primary expression check), per dose group:
#   rep_cor = Pearson r of a sample's log2 CPM vs the mean of its replicates;
#   fail below Q1 - iqr_k*IQR of all rep_cor values in the run.
# Optional R-ODAF group dendrogram (group_tree_height > 0): 1 - Spearman on
#   log2 CPM, average linkage, cut at group_tree_height; samples outside the
#   largest cluster fail.
# The expression checks flag at most one sample per dose group (>= 3 samples).
# If two or more replicates of one dose fall below the limit, the dose is
# reported as a noisy group and none of its samples are flagged. Samples are
# never flagged for being far from OTHER doses: in a dose-response design the
# strongest responders are expected to separate on a global PCA.
detect_pca_outliers <- function(counts, meta, outdir,
                                 group_col = "condition",
                                 raw_counts = counts,
                                 iqr_k = 3,
                                 gini_cutoff = 0.95,
                                 group_tree_height = 0,
                                 reference = NULL,
                                 min_mean_count = 20,
                                 library_flags = TRUE) {
  suppressPackageStartupMessages({ library(ggplot2); library(ggrepel) })

  dds_qc <- DESeqDataSetFromMatrix(countData = counts, colData = meta, design = ~1)
  vst_qc <- safe_vst(dds_qc, blind = TRUE)
  pca_q <- prcomp(t(assay(vst_qc)))
  pca_data <- as.data.frame(pca_q$x[, 1:min(2, ncol(pca_q$x))])
  pct_var <- round(100 * pca_q$sdev^2 / sum(pca_q$sdev^2))

  samples <- colnames(counts)
  raw_counts <- as.matrix(raw_counts[, samples, drop = FALSE])
  lower_fence <- function(x) {
    q <- quantile(x, c(0.25, 0.75), na.rm = TRUE, names = FALSE)
    q[1] - iqr_k * (q[2] - q[1])
  }
  reasons <- setNames(vector("list", length(samples)), samples)
  add_reason <- function(s, why) reasons[[s]] <<- c(reasons[[s]], why)

  # ── Technical metrics ──────────────────────────────────────────────────────
  gini <- function(x) {
    x <- sort(as.numeric(x)); n <- length(x)
    sum((2 * seq_len(n) - n - 1) * x) / (n * sum(x))
  }
  nsig80 <- function(x) {
    x <- sort(x[x > 0], decreasing = TRUE)
    min(which(cumsum(as.numeric(x)) / sum(as.numeric(x)) > 0.8))
  }
  ncov5_v  <- colMeans(raw_counts >= 5)
  nsig80_v <- apply(raw_counts, 2, nsig80)
  gini_v   <- apply(raw_counts, 2, gini)
  if (!is.null(reference)) {
    ncov5_fence  <- lower_fence(colMeans(reference$counts >= 5))
    nsig80_fence <- lower_fence(apply(reference$counts, 2, nsig80))
  } else {
    ncov5_fence  <- lower_fence(ncov5_v)
    nsig80_fence <- lower_fence(nsig80_v)
  }
  # When the app's EPA library QC is on, it owns these three metrics; they are still
  # computed and reported here, but no longer flag samples, so each metric has one source.
  if (isTRUE(library_flags)) {
    for (s in samples) {
      if (ncov5_v[s]  < ncov5_fence)  add_reason(s, "Ncov5")
      if (nsig80_v[s] < nsig80_fence) add_reason(s, "Nsig80")
      if (gini_v[s]   > gini_cutoff)  add_reason(s, "Gini")
    }
  }

  # ── Replicate concordance (primary) ────────────────────────────────────────
  expr_genes <- rowMeans(counts) >= min_mean_count
  if (sum(expr_genes) < 50) expr_genes <- rep(TRUE, nrow(counts))
  logcpm <- log2(edgeR::cpm(counts[expr_genes, , drop = FALSE]) + 1)

  groups <- list()
  if (group_col %in% colnames(meta)) {
    for (grp in unique(as.character(meta[[group_col]]))) {
      groups[[grp]] <- intersect(rownames(meta)[as.character(meta[[group_col]]) == grp],
                                 samples)
    }
  }

  rep_cor <- setNames(rep(NA_real_, length(samples)), samples)
  for (samps in groups) {
    if (length(samps) < 2) next
    for (s in samps) {
      rep_cor[s] <- cor(logcpm[, s],
                        rowMeans(logcpm[, setdiff(samps, s), drop = FALSE]))
    }
  }
  rep_cor_fence <- lower_fence(rep_cor)

  if (!is.null(reference)) {
    rc <- reference$counts
    rg <- reference$groups
    ref_genes <- rowMeans(rc) >= min_mean_count
    if (sum(ref_genes) < 50) ref_genes <- rep(TRUE, nrow(rc))
    ref_logcpm <- log2(edgeR::cpm(rc[ref_genes, , drop = FALSE]) + 1)
    ref_cor <- setNames(rep(NA_real_, ncol(rc)), colnames(rc))
    for (g in unique(rg)) {
      gs <- names(rg)[rg == g]
      if (length(gs) < 2) next
      for (x in gs) {
        ref_cor[x] <- cor(ref_logcpm[, x],
                          rowMeans(ref_logcpm[, setdiff(gs, x), drop = FALSE]))
      }
    }
    rep_cor_fence <- lower_fence(ref_cor)
    # Use the study-wide values for run samples so they match the fence
    shared <- intersect(samples, names(ref_cor)[!is.na(ref_cor)])
    rep_cor[shared] <- ref_cor[shared]
  }

  noisy_groups <- list()
  flag_one_per_group <- function(grp, below, why) {
    if (length(below) == 1) {
      add_reason(below, why)
    } else if (length(below) > 1) {
      noisy_groups[[length(noisy_groups) + 1]] <<- list(
        group = grp, check = why, samples = as.list(below))
    }
  }
  for (grp in names(groups)) {
    samps <- groups[[grp]]
    if (length(samps) < 3) next
    below <- samps[!is.na(rep_cor[samps]) & rep_cor[samps] < rep_cor_fence]
    flag_one_per_group(grp, below, "replicate_correlation")
  }

  # ── Optional R-ODAF group dendrogram ───────────────────────────────────────
  use_tree <- !is.null(group_tree_height) && !is.na(group_tree_height) &&
              group_tree_height > 0
  if (use_tree) {
    lib <- colSums(raw_counts)
    rodaf_cpm <- log2(1e6 * sweep(raw_counts + 0.5, 2, lib + 1, "/"))
    for (grp in names(groups)) {
      samps <- groups[[grp]]
      if (length(samps) < 3) next
      hc <- hclust(as.dist(1 - cor(rodaf_cpm[, samps], method = "spearman")),
                   method = "average")
      cl <- cutree(hc, h = group_tree_height)
      sizes <- table(cl)
      if (max(sizes) < 2) {
        flag_one_per_group(grp, samps, "group_dendrogram")
        next
      }
      main <- as.integer(names(sizes)[which.max(sizes)])
      flag_one_per_group(grp, samps[cl != main], "group_dendrogram")
    }
  }

  pca_outliers <- samples[lengths(reasons) > 0]

  r4 <- function(x) round(unname(x), 4)
  pca_report <- lapply(rownames(pca_data), function(s) {
    grp_val <- if (group_col %in% colnames(meta)) meta[s, group_col] else ""
    list(
      sample    = s,
      pc1       = round(pca_data[s, 1], 3),
      pc2       = round(if (ncol(pca_data) >= 2) pca_data[s, 2] else 0, 3),
      condition = as.character(grp_val),
      rep_cor   = r4(rep_cor[s]),
      ncov5     = r4(ncov5_v[s]),
      nsig80    = unname(nsig80_v[s]),
      gini      = r4(gini_v[s]),
      reasons   = as.list(reasons[[s]]),
      flagged   = s %in% pca_outliers
    )
  })

  result <- list(
    layer   = "expression",
    method  = "technical_metrics+replicate_correlation",
    thresholds = list(
      fence_basis       = if (is.null(reference)) "run" else "study",
      fence_n_samples   = if (is.null(reference)) length(samples) else ncol(reference$counts),
      iqr_k             = iqr_k,
      ncov5_fence       = round(ncov5_fence, 4),
      nsig80_fence      = round(nsig80_fence, 1),
      gini_cutoff       = gini_cutoff,
      rep_cor_fence     = round(rep_cor_fence, 4),
      group_tree_height = if (use_tree) group_tree_height else 0
    ),
    status  = if (length(pca_outliers) > 0) "outliers_found" else "all_pass",
    flagged = as.list(pca_outliers),
    noisy_groups = noisy_groups,
    samples = pca_report
  )

  write_json(result, file.path(outdir, "pca_outlier_flag.json"), pretty = TRUE,
             auto_unbox = TRUE, na = "null", digits = NA)

  # ── Generate PCA scatter plot for the QC review UI ──────────────────────────
  plot_df <- pca_data
  plot_df$sample <- rownames(pca_data)
  plot_df$group  <- if (group_col %in% colnames(meta)) meta[rownames(pca_data), group_col] else "All"
  plot_df$status <- ifelse(plot_df$sample %in% pca_outliers, "Outlier", "Pass")

  has_batch_col <- "Batch" %in% colnames(meta)
  if (has_batch_col) {
    plot_df$batch <- as.factor(meta[rownames(pca_data), "Batch"])
  }

  p_qc <- ggplot(plot_df, aes(x = PC1, y = PC2, color = group, label = sample)) +
    geom_point(aes(shape = status), size = 4, alpha = 0.8) +
    scale_shape_manual(values = c("Pass" = 16, "Outlier" = 4),
                       name = "QC Status") +
    geom_text_repel(size = 2.8, max.overlaps = 20, show.legend = FALSE) +
    labs(
      title    = "PCA \u2014 Expression QC (Layer 2)",
      subtitle = paste0(
        length(pca_outliers), " sample(s) flagged by QC | ",
        nrow(pca_data), " samples | ",
        if (has_batch_col) "batch-corrected for visualisation" else "no batch correction"
      ),
      x = paste0("PC1 (", pct_var[1], "%)"),
      y = paste0("PC2 (", pct_var[2], "%)")
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title    = element_text(size = 13, face = "bold"),
      plot.subtitle = element_text(size = 9, color = "grey40"),
      legend.position = "bottom"
    )

  # Highlight outliers with red ring
  if (length(pca_outliers) > 0) {
    outlier_df <- plot_df[plot_df$status == "Outlier", , drop = FALSE]
    p_qc <- p_qc +
      geom_point(data = outlier_df, aes(x = PC1, y = PC2),
                 shape = 1, size = 7, color = "red", stroke = 1.5,
                 inherit.aes = FALSE)
  }

  tryCatch({
    ggsave(file.path(outdir, "pca_qc_plot.png"), p_qc,
           width = 10, height = 7, dpi = 200)
    cat("PCA QC plot saved:", file.path(outdir, "pca_qc_plot.png"), "\n")
  }, error = function(e) {
    cat("Warning: Could not save PCA QC plot:", e$message, "\n")
  })

  cat("Sample QC: Ncov5 fence", round(ncov5_fence, 3), "| Nsig80 fence",
      round(nsig80_fence, 1), "| Gini >", gini_cutoff, "| replicate r fence",
      round(rep_cor_fence, 4),
      if (use_tree) paste("| group dendrogram h =", group_tree_height) else "",
      "\n  flagged", length(pca_outliers), "sample(s)\n")
  for (s in pca_outliers) cat("   ", s, ":", paste(reasons[[s]], collapse = ", "), "\n")
  for (ng in noisy_groups) {
    cat("  Noisy group (not flagged):", ng$group, "-",
        paste(unlist(ng$samples), collapse = ", "), "(", ng$check, ")\n")
  }
  if (length(pca_outliers) > 0) {
    cat("  Flagged:", paste(pca_outliers, collapse = ", "), "\n")
  }

  list(
    outliers = pca_outliers,
    pca_data = pca_data,
    vst_obj  = vst_qc
  )
}
