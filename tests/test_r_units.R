#!/usr/bin/env Rscript
# =============================================================================
#  test_r_units.R — fast base-R unit tests (no Bioconductor packages required).
#
#  Extracts pure-R function definitions directly from ARACRA/scripts/utils.R
#  and ARACRA/scripts/run_dromics.R via parse() so these tests always verify
#  the real production code without needing DESeq2/DRomics installed.
# =============================================================================

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
here <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
root <- dirname(here)
scripts_dir <- file.path(root, "ARACRA", "scripts")

load_named_defs <- function(path, names_needed, env) {
  exprs <- parse(path, keep.source = FALSE)
  found <- character(0)
  walk <- function(node) {
    if (is.call(node)) {
      head_nm <- tryCatch(as.character(node[[1]]), error = function(e) "")
      if (length(head_nm) == 1L && head_nm %in% c("<-", "=") && length(node) >= 3L) {
        lhs <- node[[2]]
        if (is.symbol(lhs) && as.character(lhs) %in% names_needed) {
          eval(node, envir = env)
          found <<- unique(c(found, as.character(lhs)))
          return(invisible(NULL))
        }
      }
      for (i in seq_along(node)) {
        if (i >= 2L) walk(node[[i]])
      }
    } else if (is.expression(node) || is.pairlist(node)) {
      for (i in seq_along(node)) walk(node[[i]])
    }
  }
  walk(exprs)
  missing <- setdiff(names_needed, found)
  if (length(missing) > 0) {
    stop("Missing function definition(s) in ", path, ": ", paste(missing, collapse = ", "))
  }
}

env <- new.env(parent = globalenv())
load_named_defs(
  file.path(scripts_dir, "utils.R"),
  c("load_metadata", "validate_metadata_columns", "classify_control",
    "check_batch_confounding", "flag_pca_outlier_coords"),
  env
)
load_named_defs(
  file.path(scripts_dir, "run_dromics.R"),
  c(".eval_dromics_curve"),
  env
)

n_pass <- 0L
n_fail <- 0L

check <- function(name, expr) {
  ok <- tryCatch(isTRUE(expr), error = function(e) {
    cat(sprintf("  FAIL  %s: %s\n", name, conditionMessage(e)))
    FALSE
  })
  if (ok) {
    n_pass <<- n_pass + 1L
    cat(sprintf("  pass  %s\n", name))
  } else {
    if (!inherits(try(expr, silent = TRUE), "try-error")) {
      cat(sprintf("  FAIL  %s\n", name))
    }
    n_fail <<- n_fail + 1L
  }
}

# ── load_metadata() on CSV and TSV (with numeric 0 doses) ───────────────────
tmp_dir <- tempfile("aracra_r_units_")
dir.create(tmp_dir, recursive = TRUE)
on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

csv_path <- file.path(tmp_dir, "meta.csv")
tsv_path <- file.path(tmp_dir, "meta.tsv")
writeLines(c("Sample_Name,Treatment,Dose,Type", "S1,Control,0,control", "S2,BPA,1.5,treatment"), csv_path)
writeLines(c("Sample_Name\tTreatment\tDose\tType", "S1\tControl\t0\tcontrol", "S2\tBPA\t1.5\ttreatment"), tsv_path)

m_csv <- env$load_metadata(csv_path)
m_tsv <- env$load_metadata(tsv_path)
check("load_metadata parses CSV and preserves Dose=0",
      nrow(m_csv) == 2 && identical(colnames(m_csv), c("Sample_Name", "Treatment", "Dose", "Type")) && m_csv$Dose[1] == 0)
check("load_metadata parses TSV and preserves Dose=0",
      nrow(m_tsv) == 2 && identical(colnames(m_tsv), c("Sample_Name", "Treatment", "Dose", "Type")) && m_tsv$Dose[1] == 0)

# Also test tab-delimited .txt auto-detection
txt_path <- file.path(tmp_dir, "meta.txt")
writeLines(c("Sample_Name\tTreatment\tDose\tType", "S1\tControl\t0\tcontrol", "S2\tBPA\t2.5\ttreatment"), txt_path)
m_txt <- env$load_metadata(txt_path)
check("load_metadata auto-detects tab-delimited .txt",
      nrow(m_txt) == 2 && ncol(m_txt) == 4 && m_txt$Dose[1] == 0)

# ── validate_metadata_columns() ─────────────────────────────────────────────
vm <- env$validate_metadata_columns(
  data.frame(Sample_Name = c(" S1 ", "S2"), Treatment = c("Ctrl", "BPA"), Dose = c(0, 1), stringsAsFactors = FALSE),
  require_dose = TRUE
)
check("validate_metadata_columns trims whitespace", identical(vm$Sample_Name, c("S1", "S2")))
dup_err <- tryCatch({
  env$validate_metadata_columns(data.frame(Sample_Name = c("S1", "S1"), Treatment = c("A", "B"), stringsAsFactors = FALSE))
  FALSE
}, error = function(e) grepl("duplicate", conditionMessage(e), ignore.case = TRUE))
check("validate_metadata_columns rejects duplicates", dup_err)

# ── classify_control() ──────────────────────────────────────────────────────
meta_neg <- data.frame(
  Treatment = c("Media Negative", "Media Negative", "BPA", "BPA"),
  Type      = c("treatment", "treatment", "treatment", "treatment"),
  stringsAsFactors = FALSE
)
check("classify_control matches Treatment=='Media Negative' even if Type=='treatment'",
      identical(env$classify_control(meta_neg, "Media Negative"), c(TRUE, TRUE, FALSE, FALSE)))

meta_std <- data.frame(
  Treatment = c("DMSO", "DMSO", "BPA", "BPA"),
  Type      = c("control", "control", "treatment", "treatment"),
  stringsAsFactors = FALSE
)
check("classify_control matches standard Control",
      identical(env$classify_control(meta_std, "DMSO"), c(TRUE, TRUE, FALSE, FALSE)))
check("classify_control falls back to Type=='control' when control_name absent",
      identical(env$classify_control(meta_std, "MissingName"), c(TRUE, TRUE, FALSE, FALSE)))

# ── check_batch_confounding() ───────────────────────────────────────────────
bal <- data.frame(Batch = c(1, 1, 2, 2, 1, 1, 2, 2),
                  group = c("C", "C", "C", "C", "T", "T", "T", "T"))
conf <- data.frame(Batch = c(1, 1, 1, 2, 2, 2),
                   group = c("C", "C", "C", "T", "T", "T"))
check("check_batch_confounding accepts balanced batches", isTRUE(env$check_batch_confounding(bal, "group")$usable))
check("check_batch_confounding rejects fully confounded batches", isFALSE(env$check_batch_confounding(conf, "group")$usable))

# ── flag_pca_outlier_coords(): null calibration + planted outlier (n=3..5) ──
set.seed(42)
for (n in c(3L, 4L, 5L)) {
  fp_count <- 0L
  trials <- 500L
  for (tr in seq_len(trials)) {
    pts <- data.frame(PC1 = rnorm(n), PC2 = rnorm(n), row.names = paste0("S", seq_len(n)))
    res <- env$flag_pca_outlier_coords(pts, rep("Control", n), sd_threshold = 3.0)
    if (length(res$outliers) > 0) fp_count <- fp_count + 1L
  }
  fp_rate <- fp_count / trials
  check(sprintf("single-group PCA null FP rate at n=%d is %.3f (< 0.12)", n, fp_rate),
        fp_rate < 0.12)

  # Planted outlier at (25, 0) against tight cluster near origin
  pts_out <- data.frame(
    PC1 = c(seq(-0.5, 0.5, length.out = n - 1L), 25.0),
    PC2 = c(rep(c(-0.2, 0.2), length.out = n - 1L), 0.0),
    row.names = paste0("S", seq_len(n))
  )
  res_out <- env$flag_pca_outlier_coords(pts_out, rep("Control", n), sd_threshold = 3.0)
  check(sprintf("single-group PCA detects planted outlier at n=%d", n),
        identical(res_out$outliers, paste0("S", n)))
}

# Multi-group honors sd_threshold and records untested groups (n < 3)
mg <- data.frame(
  PC1 = c(0, 0.5, -0.5, 0.1,  10, 10.4, 9.6, 10.1,  50, 50.1),
  PC2 = c(0, -0.3, 0.2, 0.1,   0,  0.2, -0.2, 0.1,   0,  0.1),
  row.names = paste0("M", seq_len(10))
)
mg_grp <- c(rep("G1", 4), rep("G2", 4), rep("Small", 2))
mg_res <- env$flag_pca_outlier_coords(mg, mg_grp, sd_threshold = 3.0)
check("multi-group PCA records groups with n < 3 in untested_groups",
      identical(mg_res$untested_groups, "Small") && length(mg_res$outliers) == 0)

# ── .eval_dromics_curve() across all 5 parametric families ──────────────────
x_grid <- c(0, 0.5, 1.0, 2.0)

y_lin <- env$.eval_dromics_curve(data.frame(model = "linear", d = 2, b = 3, c = NA, e = NA, f = NA), x_grid)
check("eval_dromics_curve linear matches d + b*x",
      max(abs(y_lin - (2 + 3 * x_grid))) < 1e-12)

y_exp <- env$.eval_dromics_curve(data.frame(model = "exponential", d = 1, b = 2, c = NA, e = 4, f = NA), x_grid)
check("eval_dromics_curve exponential matches d + b*(exp(x/e)-1)",
      max(abs(y_exp - (1 + 2 * (exp(x_grid / 4) - 1)))) < 1e-12)

y_hill <- env$.eval_dromics_curve(data.frame(model = "Hill", d = 1, c = 5, b = 2, e = 1, f = NA), x_grid)
check("eval_dromics_curve Hill matches c + (d-c)/(1 + (x/e)^b)",
      max(abs(y_hill - (5 + (1 - 5) / (1 + (x_grid / 1)^2)))) < 1e-12)

y_gp <- env$.eval_dromics_curve(data.frame(model = "Gauss-probit", d = 1, c = 5, b = 1, e = 1, f = 2), x_grid)
exp_gp <- 1 + (5 - 1) * pnorm((x_grid - 1) / 1) + 2 * exp(-0.5 * ((x_grid - 1) / 1)^2)
check("eval_dromics_curve Gauss-probit matches formula",
      max(abs(y_gp - exp_gp)) < 1e-12)

y_lgp <- env$.eval_dromics_curve(data.frame(model = "log-Gauss-probit", d = 1, c = 5, b = 1, e = 1, f = 2), x_grid)
exp_lgp <- c(1, 1 + (5 - 1) * pnorm(log(x_grid[-1]) - log(1)) + 2 * exp(-0.5 * (log(x_grid[-1]) - log(1))^2))
check("eval_dromics_curve log-Gauss-probit matches formula and equals d at x=0",
      max(abs(y_lgp - exp_lgp)) < 1e-12)

cat(sprintf("\n────────────────────────────────────────────\n  %d passed   %d failed\n", n_pass, n_fail))
if (n_fail > 0L) quit(status = 1)
