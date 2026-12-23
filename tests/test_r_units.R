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
load_named_defs(
  file.path(scripts_dir, "aop_utils.R"),
  c("strip_ensembl_version", "read_delim_auto", "prepare_de_universe", "match_ke_genes",
    "score_ke_camera_ols", "adjust_assessable_bh", "compute_ke_overlap_matrix",
    "summarize_branches", ".extract_bmd_lookup", ".match_gene_df_to_table",
    ".bootstrap_median_ci", ".bootstrap_diff_medians_ci",
    "compute_ke_bmd_summary", "evaluate_direct_ker_concordance",
    "compute_specificity_margin"),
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

# ── aop_utils.R: competitive VIF-adjusted OLS / cameraPR & BMD topology ─────
set.seed(123)
G_syn <- 500L
z_syn <- rnorm(G_syn)
set_idx <- 1:20
z_syn[set_idx] <- z_syn[set_idx] + 2.5

# Exact equivalence with equal-variance two-sample t.test at rho = 0 (unsigned)
sc_unsigned <- env$score_ke_camera_ols(z_syn, set_idx, weights = rep(1.0, 20),
                                       total_defined = 20L, rho = 0.01,
                                       min_genes = 5L, min_coverage = 50.0)
tt_ref <- t.test(z_syn[set_idx], z_syn[-set_idx], var.equal = TRUE)
check("score_ke_camera_ols matches two-sample t.test p-value at rho=0 (unsigned)",
      abs(sc_unsigned$p_rho_0 - tt_ref$p.value) < 1e-10 &&
      abs(sc_unsigned$delta - (mean(z_syn[set_idx]) - mean(z_syn[-set_idx]))) < 1e-10)
check("score_ke_camera_ols VIF increases p monotonically across rho = 0 < 0.01 < 0.05",
      sc_unsigned$p_rho_0 < sc_unsigned$p_value && sc_unsigned$p_value < sc_unsigned$p_rho_005)

# Exact equivalence with OLS / decoupleR ULM on mixed-sign regulon at rho = 0
w_reg <- c(rep(1.0, 10), rep(-1.0, 10))
z_reg <- rnorm(G_syn)
z_reg[1:10]  <- z_reg[1:10] + 2.8
z_reg[11:20] <- z_reg[11:20] - 2.8
sc_reg <- env$score_ke_camera_ols(z_reg, 1:20, weights = w_reg, total_defined = 20L,
                                  rho = 0.01, min_genes = 5L, min_coverage = 50.0)
w_full <- numeric(G_syn); w_full[1:20] <- w_reg
lm_ref <- summary(lm(z_reg ~ w_full))$coefficients[2, ]
check("score_ke_camera_ols matches OLS/ULM agonist score & p at rho=0 (signed regulon)",
      sc_reg$delta > 2.0 &&
      abs(sc_reg$delta - lm_ref["Estimate"]) < 1e-10 &&
      abs(sc_reg$p_rho_0 - lm_ref["Pr(>|t|)"]) < 1e-10)

# Antagonist flips sign cleanly
sc_ant <- env$score_ke_camera_ols(-z_reg, 1:20, weights = w_reg, total_defined = 20L,
                                  rho = 0.01, min_genes = 5L, min_coverage = 50.0)
check("score_ke_camera_ols distinguishes antagonist (negative delta) from agonist",
      sc_ant$delta < -2.0 && abs(sc_ant$delta + sc_reg$delta) < 1e-10)

# Assessability gate excludes low-coverage / low-gene KEs from BH denominator
sc_low <- env$score_ke_camera_ols(z_syn, 1:4, weights = rep(1.0, 4), total_defined = 20L,
                                  min_genes = 5L, min_coverage = 50.0)
check("score_ke_camera_ols marks low-gene/low-coverage KE not assessable",
      isFALSE(sc_low$assessable) && is.na(sc_low$p_value))
padj_test <- env$adjust_assessable_bh(c(0.01, 0.02, 0.0001), c(TRUE, TRUE, FALSE))
check("adjust_assessable_bh excludes non-assessable KEs from BH denominator",
      is.na(padj_test[3]) && abs(padj_test[1] - 0.02) < 1e-12 && abs(padj_test[2] - 0.02) < 1e-12)

# prepare_de_universe retains independent-filtering padj=NA rows, drops Cook's pvalue=NA
de_raw <- data.frame(
  ensembl_id = c("ENSG000001.2", "ENSG000002.1", "ENSG000003.1"),
  gene_symbol = c("TP53", "BAX", "NOISE"),
  baseMean = c(500, 100, 5),
  log2FoldChange = c(2.0, 1.5, 4.0),
  stat = c(5.0, 3.0, 9.0),
  pvalue = c(1e-6, 0.003, NA_real_),
  padj = c(1e-4, NA_real_, NA_real_),
  stringsAsFactors = FALSE
)
de_u <- env$prepare_de_universe(de_raw)
check("prepare_de_universe keeps padj=NA with valid pvalue, drops Cook's pvalue=NA, strips version",
      identical(de_u$ensembl_id, c("ENSG000001", "ENSG000002")) && nrow(de_u) == 2L)

# C1: fallback qnorm handles extreme p-values (1e-50) without Inf overflow and keeps lfc=0 at 0
de_ext <- data.frame(
  gene_symbol = c("EXTREME_UP", "EXTREME_DN", "ZERO_LFC", "MOD"),
  log2FoldChange = c(3.0, -2.5, 0.0, 1.0),
  pvalue = c(1e-50, 1e-20, 0.01, 0.01),
  stringsAsFactors = FALSE
)
de_eu <- env$prepare_de_universe(de_ext)
check("prepare_de_universe fallback qnorm keeps pvalue=1e-50 finite and lfc=0 at z=0",
      nrow(de_eu) == 4L &&
      all(is.finite(de_eu$z_stat)) &&
      de_eu$z_stat[de_eu$gene_symbol == "EXTREME_UP"] > 14 &&
      de_eu$z_stat[de_eu$gene_symbol == "EXTREME_DN"] < -9 &&
      de_eu$z_stat[de_eu$gene_symbol == "ZERO_LFC"] == 0)

# H4: symbol-only DE table deduplicates duplicate gene_symbol keeping highest baseMean
de_dup <- data.frame(
  gene_symbol = c("TP53", "TP53", "BAX"),
  baseMean = c(50, 900, 120),
  stat = c(1.0, 6.0, 2.0),
  pvalue = c(0.3, 1e-9, 0.05),
  stringsAsFactors = FALSE
)
de_du <- env$prepare_de_universe(de_dup)
check("prepare_de_universe deduplicates symbol-only tables by highest baseMean",
      nrow(de_du) == 2L && de_du$z_stat[de_du$gene_symbol == "TP53"] == 6.0)

# M1: balanced signed regulon VIF is exact 1 + (m - 1)*rho even for small G
G_sm <- 40L
m_sm <- 10L
w_bal <- c(rep(1.0, 5), rep(-1.0, 5))
z_bal <- c(rep(2.0, 5), rep(-2.0, 5), rnorm(G_sm - m_sm))
sc_b0 <- env$score_ke_camera_ols(z_bal, 1:m_sm, weights = w_bal, total_defined = m_sm, rho = 0.0)
sc_b1 <- env$score_ke_camera_ols(z_bal, 1:m_sm, weights = w_bal, total_defined = m_sm, rho = 0.05)
check("score_ke_camera_ols balanced signed regulon VIF equals exactly 1 + (m-1)*rho",
      abs((sc_b0$t_stat / sc_b1$t_stat) - sqrt(1 + (m_sm - 1) * 0.05)) < 1e-10)

# H2: summarize_branches preserves signed regulon weights instead of cancelling
z_br <- rnorm(200L)
z_br[1:5]  <- z_br[1:5] + 4.0
z_br[6:10] <- z_br[6:10] - 4.0
de_br <- data.frame(
  ensembl_id = "", gene_symbol = paste0("G", seq_len(200L)),
  baseMean = 100, log2FoldChange = z_br * 0.5, z_stat = z_br,
  pvalue = 2 * pnorm(-abs(z_br)), padj = NA_real_, stringsAsFactors = FALSE
)
ke_br_df <- data.frame(
  gene_symbol = paste0("G", 1:10), ensembl_id = "",
  weight = c(rep(1.0, 5), rep(-1.0, 5)), stringsAsFactors = FALSE
)
ke_act_dummy <- data.frame(node_id = "REG1", assessable = TRUE, padj = 0.001, delta = 4.0, stringsAsFactors = FALSE)
br_sum <- env$summarize_branches(ke_act_dummy, list(REG1 = ke_br_df), list(B_REG = "REG1"), de_br, rho = 0.01)
check("summarize_branches preserves signed regulon weights without self-cancellation",
      br_sum$union_delta > 2.5 && br_sum$union_p_value < 1e-5)

# Direct disjoint KER concordance ignores shared genes and recovers dose ordering
bmd_syn <- data.frame(
  id = c("G1","G2","G3","G4","G5","G6","S1","G7","G8","G9","G10","ST1","ST2","ST3","ST4","ST5"),
  gene_symbol = c("G1","G2","G3","G4","G5","G6","S1","G7","G8","G9","G10","ST1","ST2","ST3","ST4","ST5"),
  BMD.zSD = c(0.4,0.5,0.55,0.6,0.45,0.52, 0.1, 2.0,2.2,2.4,2.1, 12.0,14.0,15.0,13.5,16.0),
  ratio_pass = TRUE,
  stringsAsFactors = FALSE
)
ke_g <- list(
  UP = data.frame(gene_symbol = c("G1","G2","G3","G4","G5","G6","S1"), ensembl_id = "", weight = 1.0, stringsAsFactors = FALSE),
  DN = data.frame(gene_symbol = c("S1","G7","G8","G9","G10"), ensembl_id = "", weight = 1.0, stringsAsFactors = FALSE),
  ST = data.frame(gene_symbol = c("ST1","ST2","ST3","ST4","ST5","S1"), ensembl_id = "", weight = 1.0, stringsAsFactors = FALSE)
)
edges_syn <- data.frame(id = "KER_1", source = "UP", target = "DN", relationship = "leads_to", stringsAsFactors = FALSE)
ker_res <- env$evaluate_direct_ker_concordance(edges_syn, names(ke_g), ke_g, bmd_syn, dose_values = c(0, 0.3, 1, 3, 10, 30), n_boot = 200L, seed = 7L)
check("evaluate_direct_ker_concordance excludes shared gene S1 and calls UP->DN concordant",
      ker_res$n_shared_excluded == 1L && ker_res$status == "concordant" && ker_res$delta_log10 > 0.5)

# H6: strictly negative CI inside (-tol_delta, 0) must be equivocal, never concordant
bmd_rev <- data.frame(
  id = paste0("R", 1:10), gene_symbol = paste0("R", 1:10),
  BMD.zSD = c(3.0, 3.1, 2.9, 3.05, 2.95, 1.5, 1.55, 1.45, 1.52, 1.48),
  ratio_pass = TRUE, stringsAsFactors = FALSE
)
ke_rev <- list(
  UP = data.frame(gene_symbol = paste0("R", 1:5), ensembl_id = "", weight = 1.0, stringsAsFactors = FALSE),
  DN = data.frame(gene_symbol = paste0("R", 6:10), ensembl_id = "", weight = 1.0, stringsAsFactors = FALSE)
)
ker_rev <- env$evaluate_direct_ker_concordance(edges_syn, c("UP", "DN"), ke_rev, bmd_rev, dose_values = c(0, 0.1, 1, 10, 30), n_boot = 200L, seed = 11L)
check("evaluate_direct_ker_concordance marks strictly negative CI within tolerance as equivocal",
      ker_rev$ci95_high < 0 && ker_rev$ci95_low >= -ker_rev$tol_delta_log10 && ker_rev$status == "equivocal")

# M2: mapped_ensembl_id joined from tested_genes_df aligns numerator & denominator
tg_alias <- data.frame(
  ensembl_id = c("H2AFX", "MRE11A", "XPC"),
  mapped_ensembl_id = c("ENSG00000188486", "ENSG00000020922", "ENSG00000154767"),
  gene_symbol = c("H2AFX", "MRE11A", "XPC"),
  stringsAsFactors = FALSE
)
bmd_alias <- data.frame(
  id = c("H2AFX", "MRE11A", "XPC"),
  gene_symbol = c("H2AFX", "MRE11A", "XPC"),
  BMD.zSD = c(1.0, 1.2, 1.4),
  ratio_pass = TRUE, stringsAsFactors = FALSE
)
ke_alias <- list(DSB = data.frame(
  gene_symbol = c("H2AX", "MRE11", "XPC"),
  ensembl_id = c("ENSG00000188486", "ENSG00000020922", "ENSG00000154767"),
  weight = 1.0, stringsAsFactors = FALSE
))
bs_alias <- env$compute_ke_bmd_summary(bmd_alias, ke_alias, tested_genes_df = tg_alias, min_genes = 3L, min_coverage = 5.0, n_boot = 100L)
check("compute_ke_bmd_summary joins mapped_ensembl_id from tested_genes_df",
      bs_alias$n_tested == 3L && bs_alias$n_bmd == 3L && isTRUE(bs_alias$passes_gate))

sm_res <- env$compute_specificity_margin(
  rbind(ke_g$UP[, c("gene_symbol", "ensembl_id")], ke_g$DN[, c("gene_symbol", "ensembl_id")]),
  ke_g$ST[, c("gene_symbol", "ensembl_id")],
  bmd_syn, min_genes = 3L, n_boot = 200L, seed = 9L
)
check("compute_specificity_margin excludes shared gene S1 and flags selective branch",
      sm_res$n_shared_excluded == 1L && isTRUE(sm_res$selective) && sm_res$margin_log10 > 1.0)

ov <- env$compute_ke_overlap_matrix(list(UP = ke_g$UP$gene_symbol, DN = ke_g$DN$gene_symbol))
check("compute_ke_overlap_matrix computes exact shared count and Jaccard",
      ov$n_shared[ov$ke_a == "UP" & ov$ke_b == "DN"] == 1L &&
      abs(ov$jaccard[ov$ke_a == "UP" & ov$ke_b == "DN"] - (1 / 11)) < 1e-3)

# New-M2: read_delim_auto handles UTF-8 BOM CSV (unquoted/quoted) and TSV under C locale
bom_dir <- tempfile("aracra_bom_")
dir.create(bom_dir, recursive = TRUE)
write_bom <- function(path, txt) {
  con <- file(path, open = "wb")
  on.exit(close(con), add = TRUE)
  writeBin(c(as.raw(c(0xEF, 0xBB, 0xBF)), charToRaw(txt)), con)
}
bom_csv <- file.path(bom_dir, "unquoted.csv")
bom_qcsv <- file.path(bom_dir, "quoted.csv")
bom_tsv <- file.path(bom_dir, "tab.tsv")
write_bom(bom_csv, "gene_symbol,stat,pvalue\nTP53,4.2,1e-5\n")
write_bom(bom_qcsv, "\"gene_symbol\",\"stat\",\"pvalue\"\n\"BAX\",-3.1,0.002\n")
write_bom(bom_tsv, "gene_symbol\tstat\tpvalue\nCDKN1A\t2.8\t0.005\n")
df_bom_csv <- env$read_delim_auto(bom_csv)
df_bom_qcsv <- env$read_delim_auto(bom_qcsv)
df_bom_tsv <- env$read_delim_auto(bom_tsv)
check("read_delim_auto reads unquoted UTF-8 BOM CSV cleanly",
      identical(colnames(df_bom_csv), c("gene_symbol", "stat", "pvalue")) &&
      identical(df_bom_csv$gene_symbol, "TP53"))
check("read_delim_auto reads quoted UTF-8 BOM CSV cleanly",
      identical(colnames(df_bom_qcsv), c("gene_symbol", "stat", "pvalue")) &&
      identical(df_bom_qcsv$gene_symbol, "BAX"))
check("read_delim_auto reads UTF-8 BOM TSV cleanly",
      identical(colnames(df_bom_tsv), c("gene_symbol", "stat", "pvalue")) &&
      identical(df_bom_tsv$gene_symbol, "CDKN1A"))
unlink(bom_dir, recursive = TRUE)

cat(sprintf("\n────────────────────────────────────────────\n  %d passed   %d failed\n", n_pass, n_fail))
if (n_fail > 0L) quit(status = 1)
