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

# ── Load metadata (CSV, TSV, or XLSX/XLS) ─────────────────────────────────────
load_metadata <- function(path) {
  cat("Reading metadata:", path, "\n")
  if (grepl("\\.xlsx?$", path, ignore.case = TRUE)) {
    as.data.frame(readxl::read_excel(path))
  } else {
    is_tsv <- grepl("\\.tsv$", path, ignore.case = TRUE)
    if (!is_tsv) {
      lines <- readLines(path, n = 5, warn = FALSE)
      first <- lines[nzchar(trimws(lines))][1]
      if (!is.na(first)) {
        n_tabs   <- length(gregexpr("\t", first, fixed = TRUE)[[1]])
        n_commas <- length(gregexpr(",", first, fixed = TRUE)[[1]])
        if (!grepl("\t", first, fixed = TRUE)) n_tabs <- 0L
        if (!grepl(",", first, fixed = TRUE))  n_commas <- 0L
        is_tsv <- n_tabs > n_commas
      }
    }
    if (is_tsv) {
      read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    }
  }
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

  # Clean column names:
  # 1) Strip any directory path (POSIX or Windows separators)
  # 2) Strip common aligner/BAM suffixes for ALL columns (case-insensitive)
  # 3) Only extract an SRR/ERR/DRR token if embedded inside a longer filename;
  #    otherwise keep the cleaned stem so custom non-SRA sample names work cleanly.
  raw_cols  <- colnames(mat)
  base_cols <- basename(gsub("\\\\", "/", raw_cols))
  stems     <- sub("(_Aligned\\.sortedByCoord\\.out|_Aligned\\.out|_sorted)?\\.bam$",
                   "", base_cols, ignore.case = TRUE)
  sra_tok   <- str_extract(stems, "(SRR|ERR|DRR)[0-9]+")
  clean     <- ifelse(!is.na(sra_tok) & nchar(stems) > nchar(sra_tok), sra_tok, stems)
  colnames(mat) <- clean

  # Convert to integer matrix (critical for DESeq2 — salmon counts are floats)
  mat <- as.matrix(mat)
  if (!is.numeric(mat)) {
    was_na <- is.na(mat) | trimws(as.character(mat)) == ""
    suppressWarnings(mode(mat) <- "numeric")
    coerced_na <- sum(is.na(mat) & !was_na)
    if (coerced_na > 0) {
      warning(sprintf(
        "read_count_matrix: coerced %d non-numeric cell(s) to NA and replaced with 0",
        coerced_na
      ))
    }
  }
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

    # Extract ENSG ID (field 2) and gene symbol (field 6)
    ensg_ids <- sapply(parts, function(p) if (length(p) >= 2) p[2] else p[1])
    gene_syms <- sapply(parts, function(p) if (length(p) >= 6) p[6] else "")

    # Strip version numbers from ENSG IDs
    ensg_ids <- sub("\\.\\d+$", "", ensg_ids)

    # Aggregate transcript counts to gene level using vectorized rowsum()
    cat("Aggregating", nrow(mat), "transcripts to gene level...\n")
    agg_mat <- rowsum(mat, group = ensg_ids, reorder = FALSE)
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

# ── Metadata validation, control classification, batch & MSigDB helpers ───────
validate_metadata_columns <- function(metadata, require_dose = FALSE) {
  if (!is.data.frame(metadata) || nrow(metadata) == 0) {
    stop("Metadata table is empty or could not be parsed as a data frame.")
  }

  req_cols <- c("Sample_Name", "Treatment")
  if (isTRUE(require_dose)) {
    req_cols <- c(req_cols, "Dose")
  }
  missing_cols <- setdiff(req_cols, colnames(metadata))
  if (length(missing_cols) > 0) {
    stop(sprintf(
      "Metadata is missing required column(s): %s (found: %s)",
      paste(missing_cols, collapse = ", "),
      paste(colnames(metadata), collapse = ", ")
    ))
  }

  # Trim whitespace on all character columns
  for (col in colnames(metadata)) {
    if (is.character(metadata[[col]])) {
      metadata[[col]] <- trimws(metadata[[col]])
    }
  }

  metadata$Sample_Name <- trimws(as.character(metadata$Sample_Name))
  metadata$Treatment   <- trimws(as.character(metadata$Treatment))

  if (any(is.na(metadata$Sample_Name) | !nzchar(metadata$Sample_Name))) {
    stop("Metadata contains missing or blank Sample_Name entries.")
  }
  dups <- unique(metadata$Sample_Name[duplicated(metadata$Sample_Name)])
  if (length(dups) > 0) {
    stop(sprintf(
      "Metadata contains duplicate Sample_Name(s): %s",
      paste(head(dups, 10), collapse = ", ")
    ))
  }

  rownames(metadata) <- metadata$Sample_Name
  metadata
}

classify_control <- function(meta, control_name) {
  trt <- trimws(as.character(meta$Treatment))
  ctrl_clean <- if (!is.null(control_name) && length(control_name) == 1 && !is.na(control_name)) {
    trimws(as.character(control_name))
  } else {
    ""
  }
  if (nzchar(ctrl_clean) && ctrl_clean %in% trt) {
    res <- (trt == ctrl_clean)
  } else if ("Type" %in% colnames(meta)) {
    res <- (tolower(trimws(as.character(meta$Type))) == "control")
  } else {
    res <- rep(FALSE, nrow(meta))
  }
  res[is.na(res)] <- FALSE
  res
}

check_batch_confounding <- function(meta, design_col) {
  if (!("Batch" %in% colnames(meta))) {
    return(list(usable = FALSE, reason = "no_batch_column"))
  }
  batch <- droplevels(as.factor(meta$Batch))
  if (any(is.na(batch))) {
    return(list(usable = FALSE, reason = "missing_batch_values"))
  }
  if (nlevels(batch) <= 1) {
    return(list(usable = FALSE, reason = "single_batch"))
  }
  if (!(design_col %in% colnames(meta))) {
    return(list(usable = FALSE, reason = paste0("missing_design_col:", design_col)))
  }
  group <- droplevels(as.factor(meta[[design_col]]))
  if (nlevels(group) <= 1) {
    return(list(usable = FALSE, reason = "single_design_group"))
  }

  mm <- tryCatch(
    model.matrix(~ batch + group),
    error = function(e) NULL
  )
  if (is.null(mm)) {
    return(list(usable = FALSE, reason = "model_matrix_failed"))
  }
  qr_rank <- qr(mm)$rank
  if (qr_rank < ncol(mm)) {
    return(list(
      usable = FALSE,
      reason = sprintf("confounded_with_%s (rank %d < %d columns)",
                       design_col, qr_rank, ncol(mm))
    ))
  }
  if (nrow(mm) <= ncol(mm)) {
    return(list(
      usable = FALSE,
      reason = sprintf("insufficient_df (%d samples <= %d parameters)",
                       nrow(mm), ncol(mm))
    ))
  }
  list(usable = TRUE, reason = "ok")
}

fetch_msigdbr_sets <- function(collection, subcollection = NULL, species = "Homo sapiens") {
  fmls <- names(formals(msigdbr::msigdbr))
  args <- list(species = species)
  if ("collection" %in% fmls) {
    args$collection <- collection
    if (!is.null(subcollection)) args$subcollection <- subcollection
  } else {
    args$category <- collection
    if (!is.null(subcollection)) args$subcategory <- subcollection
  }
  df <- as.data.frame(do.call(msigdbr::msigdbr, args))
  # Normalize column aliases across msigdbr versions (<10 vs >=10)
  if (!("gs_subcat" %in% colnames(df)) && "gs_subcollection" %in% colnames(df)) {
    df$gs_subcat <- df$gs_subcollection
  }
  if (!("entrez_gene" %in% colnames(df)) && "ncbi_gene" %in% colnames(df)) {
    df$entrez_gene <- df$ncbi_gene
  }
  df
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
  if (sum(keep_samp) < 2) {
    stop(sprintf(
      "Fewer than 2 samples (%d/%d) passed the read-count threshold (>= %g). Lower --read_thresh or inspect sample library sizes.",
      sum(keep_samp), length(keep_samp), as.numeric(read_thresh)
    ))
  }
  counts_sub <- counts_sub[, keep_samp, drop = FALSE]
  meta_sub   <- meta_sub[keep_samp, , drop = FALSE]

  if (nrow(counts_sub) == 0) {
    stop("Count matrix has 0 genes before CPM filtering.")
  }

  # CPM gene filter per group
  cpm_mat <- edgeR::cpm(counts_sub)
  keep_genes <- rep(FALSE, nrow(cpm_mat))
  grp_col <- if (group_col %in% colnames(meta_sub)) group_col else "condition"
  if (grp_col %in% colnames(meta_sub)) {
    meta_sub[[grp_col]] <- as.factor(meta_sub[[grp_col]])
    for (grp in levels(meta_sub[[grp_col]])) {
      samps <- intersect(
        rownames(meta_sub[meta_sub[[grp_col]] == grp, , drop = FALSE]),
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
  if (sum(keep_genes) == 0) {
    stop(sprintf(
      "0 genes passed the CPM filter (CPM >= %g in >= %.0f%% of samples in at least one group). Lower --cpm_thresh or --min_prop.",
      cpm_thresh, min_prop * 100
    ))
  }
  counts_sub <- counts_sub[keep_genes, , drop = FALSE]

  list(counts = counts_sub, meta = meta_sub)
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

# ── Pure-numeric PCA coordinate outlier detection (testable without DESeq2) ───
flag_pca_outlier_coords <- function(pca_data, grp_vec, sd_threshold = 3.0, dist_floor = 1e-6) {
  pca_outliers    <- character(0)
  untested_groups <- character(0)
  unique_grps     <- unique(grp_vec)

  testable_groups <- list()
  for (grp in unique_grps) {
    samps <- rownames(pca_data)[grp_vec == grp]
    if (length(samps) < 3) {
      untested_groups <- c(untested_groups, grp)
    } else {
      testable_groups[[grp]] <- samps
    }
  }

  if (length(testable_groups) >= 2) {
    # Multi-group robust median + pooled MAD rule on PC1-PC2 Euclidean distances
    all_dists <- numeric(0)
    for (grp in names(testable_groups)) {
      samps    <- testable_groups[[grp]]
      gdat     <- as.matrix(pca_data[samps, c("PC1", "PC2"), drop = FALSE])
      centroid <- apply(gdat, 2, median, na.rm = TRUE)
      dists    <- sqrt(rowSums(sweep(gdat, 2, centroid, "-")^2))
      names(dists) <- samps
      all_dists <- c(all_dists, dists)
    }
    med_d <- median(all_dists, na.rm = TRUE)
    s     <- mad(all_dists, constant = 1.4826, na.rm = TRUE)
    if (!is.finite(s) || s <= 0) {
      s <- IQR(all_dists, na.rm = TRUE) / 1.349
    }
    if (!is.finite(s) || s <= 0) {
      s <- dist_floor
    }
    thr <- med_d + sd_threshold * s
    pca_outliers <- names(all_dists)[all_dists > thr]
  } else if (length(testable_groups) == 1) {
    # Single testable group (n >= 3): leave-one-out distance to median of remaining n-1
    samps <- testable_groups[[1]]
    gdat  <- as.matrix(pca_data[samps, c("PC1", "PC2"), drop = FALSE])
    for (i in seq_along(samps)) {
      others          <- gdat[-i, , drop = FALSE]
      centroid_others <- apply(others, 2, median, na.rm = TRUE)
      dist_i          <- sqrt(sum((gdat[i, ] - centroid_others)^2))
      dists_others    <- sqrt(rowSums(sweep(others, 2, centroid_others, "-")^2))
      median_others   <- median(dists_others, na.rm = TRUE)
      mad_others      <- mad(dists_others, constant = 1.4826, na.rm = TRUE)
      if (!is.finite(mad_others) || mad_others <= 0) {
        mad_others <- IQR(dists_others, na.rm = TRUE) / 1.349
      }
      if (!is.finite(mad_others))    mad_others    <- 0
      if (!is.finite(median_others)) median_others <- 0
      min_mult <- if (nrow(others) <= 2) 12.0 else if (nrow(others) == 3) 8.0 else if (nrow(others) == 4) 6.0 else 4.0
      thr_i <- max(median_others + sd_threshold * mad_others, min_mult * median_others, dist_floor)
      if (is.finite(dist_i) && dist_i > thr_i) {
        pca_outliers <- c(pca_outliers, samps[i])
      }
    }
  }

  list(outliers = pca_outliers, untested_groups = untested_groups)
}

# ── PCA outlier detection (writes JSON + plot for app) ────────────────────────
detect_pca_outliers <- function(counts, meta, outdir,
                                 group_col = "condition",
                                 sd_threshold = 3.0,
                                 batch_corrected = FALSE) {
  suppressPackageStartupMessages({ library(ggplot2); library(ggrepel) })

  dds_qc <- DESeqDataSetFromMatrix(countData = counts, colData = meta, design = ~1)
  vst_qc <- safe_vst(dds_qc, blind = TRUE)
  pca_q <- prcomp(t(assay(vst_qc)))
  pca_data <- as.data.frame(pca_q$x[, 1:min(2, ncol(pca_q$x)), drop = FALSE])
  if (ncol(pca_data) < 2) {
    pca_data$PC2 <- 0
  }
  pct_var <- round(100 * pca_q$sdev^2 / sum(pca_q$sdev^2))
  pct_var1 <- if (length(pct_var) >= 1) pct_var[1] else 0
  pct_var2 <- if (length(pct_var) >= 2) pct_var[2] else 0

  if (group_col %in% colnames(meta)) {
    grp_vec <- as.character(meta[rownames(pca_data), group_col])
  } else {
    grp_vec <- rep("All", nrow(pca_data))
  }

  flag_res        <- flag_pca_outlier_coords(pca_data, grp_vec, sd_threshold = sd_threshold)
  pca_outliers    <- flag_res$outliers
  untested_groups <- flag_res$untested_groups

  # Build per-sample report
  pca_report <- lapply(rownames(pca_data), function(s) {
    grp_val <- if (group_col %in% colnames(meta)) meta[s, group_col] else ""
    list(
      sample    = s,
      pc1       = round(pca_data[s, 1], 3),
      pc2       = round(if (ncol(pca_data) >= 2) pca_data[s, 2] else 0, 3),
      condition = as.character(grp_val),
      flagged   = s %in% pca_outliers
    )
  })

  result <- list(
    layer           = "expression",
    status          = if (length(pca_outliers) > 0) "outliers_found" else "all_pass",
    method          = "robust_median_mad_pca",
    flagged         = as.list(pca_outliers),
    untested_groups = as.list(untested_groups),
    samples         = pca_report
  )

  write_json(result, file.path(outdir, "pca_outlier_flag.json"), pretty = TRUE,
             auto_unbox = TRUE)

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
        length(pca_outliers), " outlier(s) flagged | ",
        nrow(pca_data), " samples | ",
        if (isTRUE(batch_corrected)) "batch-corrected for visualisation" else "no batch correction"
      ),
      x = paste0("PC1 (", pct_var1, "%)"),
      y = paste0("PC2 (", pct_var2, "%)")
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

  cat("PCA outlier check: flagged", length(pca_outliers), "sample(s)\n")
  if (length(untested_groups) > 0) {
    cat("  Untested groups (n < 3):", paste(untested_groups, collapse = ", "), "\n")
  }
  if (length(pca_outliers) > 0) {
    cat("  Flagged:", paste(pca_outliers, collapse = ", "), "\n")
  }

  list(
    outliers        = pca_outliers,
    untested_groups = untested_groups,
    pca_data        = pca_data,
    vst_obj         = vst_qc
  )
}
