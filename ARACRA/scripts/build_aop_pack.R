#!/usr/bin/env Rscript
# ============================================================
#  build_aop_pack.R — Dev/Build-Time AOP Pack Freezer
#
#  Resolves declarative source_bindings (msigdb Reactome/Hallmark/
#  PID/GO:BP, go_bp via org.Hs.eg.db GOALL, gmt, inline_regulon)
#  into frozen human Ensembl ID + HGNC symbol lists inside an
#  .aop.json pack so runtime scoring never drifts with installed
#  DB versions. Does NOT source utils.R (no DESeq2/edgeR/sva needed).
#
#  Licensing guard: KEGG-derived sets are BLOCKED unless the user
#  explicitly passes --allow_kegg TRUE for private non-redistributed packs.
# ============================================================

suppressPackageStartupMessages({
  library(optparse)
  library(jsonlite)
})

option_list <- list(
  make_option("--spec",           type = "character", help = "Input .aop.json spec/template"),
  make_option("--out",            type = "character", help = "Output frozen .aop.json path"),
  make_option("--allow_kegg",     type = "character", default = "FALSE",
              help = "Allow KEGG-derived MSigDB sets for private packs (default: FALSE)"),
  make_option("--replace_inline", type = "character", default = "FALSE",
              help = "Replace existing inline genes when source_bindings resolve (default: FALSE, union)")
)
opt <- parse_args(OptionParser(option_list = option_list))
allow_kegg     <- toupper(trimws(opt$allow_kegg)) %in% c("TRUE", "T", "1", "YES")
replace_inline <- toupper(trimws(opt$replace_inline)) %in% c("TRUE", "T", "1", "YES")

if (is.null(opt$spec) || !file.exists(opt$spec)) stop("Missing --spec file: ", opt$spec)
if (is.null(opt$out) || !nzchar(opt$out)) stop("Missing --out path.")

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1L]))) else getwd()
source(file.path(script_dir, "aop_utils.R"))

# Self-contained msigdbr loader (avoids sourcing utils.R / DESeq2 / edgeR / sva)
.fetch_msigdbr_sets <- function(collection, subcollection = NULL, species = "Homo sapiens") {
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
  if (!("gs_subcat" %in% colnames(df)) && "gs_subcollection" %in% colnames(df)) {
    df$gs_subcat <- df$gs_subcollection
  }
  if (!("entrez_gene" %in% colnames(df)) && "ncbi_gene" %in% colnames(df)) {
    df$entrez_gene <- df$ncbi_gene
  }
  df
}

.read_gmt_sets <- function(gmt_path) {
  lines <- readLines(gmt_path, warn = FALSE)
  out <- list()
  for (ln in lines) {
    ln <- trimws(ln)
    if (!nzchar(ln) || startsWith(ln, "#")) next
    parts <- strsplit(ln, "\t", fixed = TRUE)[[1L]]
    if (length(parts) >= 3L) {
      nm <- trimws(parts[1L])
      gs <- unique(toupper(trimws(parts[-(1:2)])))
      gs <- gs[nzchar(gs)]
      if (nzchar(nm) && length(gs) > 0L) out[[nm]] <- gs
    }
  }
  out
}

has_msig <- requireNamespace("msigdbr", quietly = TRUE)
has_org  <- requireNamespace("org.Hs.eg.db", quietly = TRUE) && requireNamespace("AnnotationDbi", quietly = TRUE)

pack <- jsonlite::fromJSON(opt$spec, simplifyVector = FALSE)
msig_cache <- list()
gmt_cache  <- list()
spec_dir   <- dirname(normalizePath(opt$spec))

get_msig <- function(collection, subcollection = NULL) {
  key <- paste(collection, ifelse(is.null(subcollection), "", subcollection), sep = "::")
  if (!(key %in% names(msig_cache))) {
    msig_cache[[key]] <<- .fetch_msigdbr_sets(collection, subcollection = subcollection, species = "Homo sapiens")
  }
  msig_cache[[key]]
}

for (i in seq_along(pack$nodes)) {
  nd <- pack$nodes[[i]]
  if (!isTRUE(nd$transcriptomic_measurable)) next
  sbs <- nd$source_bindings
  existing <- if (!is.null(nd$genes)) nd$genes else list()
  btype <- if (!is.null(nd$binding_type)) as.character(nd$binding_type) else "membership"
  resolved_rows <- list()

  if (!is.null(sbs) && length(sbs) > 0L) {
    for (sb in sbs) {
      src <- tolower(as.character(sb$source))
      if (src == "msigdb") {
        gs_nm <- as.character(sb$gs_name)
        subc  <- if (!is.null(sb$subcollection)) as.character(sb$subcollection) else NULL
        if (!allow_kegg && (grepl("^KEGG", gs_nm, ignore.case = TRUE) ||
                            (!is.null(subc) && grepl("KEGG", subc, ignore.case = TRUE)))) {
          stop("Blocked KEGG-derived binding '", gs_nm, "' in node '", nd$id,
               "'. Pass --allow_kegg TRUE only for private non-redistributed packs.")
        }
        if (has_msig) {
          df_m <- get_msig(as.character(sb$collection), subcollection = subc)
          hit <- df_m[df_m$gs_name == gs_nm, , drop = FALSE]
          if (nrow(hit) > 0L) {
            syms <- toupper(trimws(as.character(hit$gene_symbol)))
            enss <- if ("ensembl_gene" %in% colnames(hit)) strip_ensembl_version(hit$ensembl_gene) else rep("", nrow(hit))
            keep_sym <- !is.na(syms) & nzchar(syms)
            syms <- syms[keep_sym]; enss <- enss[keep_sym]
            if (!is.null(sb$exclude_patterns)) {
              for (pat in sb$exclude_patterns) {
                keep <- !grepl(as.character(pat), syms)
                syms <- syms[keep]; enss <- enss[keep]
              }
            }
            for (k in seq_along(syms)) {
              resolved_rows[[length(resolved_rows) + 1L]] <- list(
                gene_symbol = syms[k],
                ensembl_id  = if (!is.na(enss[k]) && nzchar(enss[k])) enss[k] else NULL,
                weight      = 1.0
              )
            }
          } else {
            warning("MSigDB gene set not found in local DB: ", gs_nm, " (node ", nd$id, ")")
          }
        }
      } else if (src == "go_bp") {
        go_id <- as.character(sb$go_id)
        if (has_org && nzchar(go_id)) {
          hit_go <- tryCatch(
            AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, keys = go_id,
                                  columns = c("SYMBOL", "ENSEMBL"), keytype = "GOALL"),
            error = function(e) NULL
          )
          if (!is.null(hit_go) && nrow(hit_go) > 0L) {
            syms <- toupper(trimws(as.character(hit_go$SYMBOL)))
            enss <- strip_ensembl_version(hit_go$ENSEMBL)
            keep <- !is.na(syms) & nzchar(syms)
            syms <- syms[keep]; enss <- enss[keep]
            for (k in seq_along(syms)) {
              resolved_rows[[length(resolved_rows) + 1L]] <- list(
                gene_symbol = syms[k],
                ensembl_id  = if (!is.na(enss[k]) && nzchar(enss[k])) enss[k] else NULL,
                weight      = 1.0
              )
            }
          } else {
            warning("GO:BP term not found in org.Hs.eg.db: ", go_id, " (node ", nd$id, ")")
          }
        }
      } else if (src == "gmt") {
        gmt_p <- as.character(sb$path)
        if (!file.exists(gmt_p)) gmt_p <- file.path(spec_dir, gmt_p)
        if (file.exists(gmt_p)) {
          if (!(gmt_p %in% names(gmt_cache))) gmt_cache[[gmt_p]] <- .read_gmt_sets(gmt_p)
          set_nm <- as.character(sb$set_name)
          syms <- gmt_cache[[gmt_p]][[set_nm]]
          if (!is.null(syms) && length(syms) > 0L) {
            for (sym in syms) {
              resolved_rows[[length(resolved_rows) + 1L]] <- list(
                gene_symbol = sym, ensembl_id = NULL, weight = 1.0
              )
            }
          } else {
            warning("GMT set '", set_nm, "' not found in ", gmt_p, " (node ", nd$id, ")")
          }
        } else {
          warning("GMT file not found: ", sb$path, " (node ", nd$id, ")")
        }
      }
    }
  }

  # Keep signed existing genes authoritative for regulons/signatures;
  # for membership nodes, union resolved + existing unless --replace_inline TRUE.
  if (btype %in% c("regulon", "response_signature") && length(existing) > 0L) {
    rows <- existing
  } else if (length(resolved_rows) == 0L) {
    rows <- existing
  } else if (replace_inline) {
    rows <- resolved_rows
  } else {
    rows <- c(existing, resolved_rows)
  }

  # Deduplicate by gene_symbol (first entry wins, preserving existing weights/IDs)
  seen <- character(0)
  uniq_rows <- list()
  for (g in rows) {
    if (!is.list(g) || is.null(g$gene_symbol) || length(g$gene_symbol) == 0L || is.na(g$gene_symbol[1L])) next
    sym <- toupper(trimws(as.character(g$gene_symbol[1L])))
    if (is.na(sym) || !nzchar(sym) || sym %in% seen) next
    seen <- c(seen, sym)
    ens_val <- g$ensembl_id
    if (is.null(ens_val) || is.na(ens_val) || !nzchar(as.character(ens_val))) ens_val <- NULL
    w_val <- if (!is.null(g$weight)) as.numeric(g$weight) else 1.0
    uniq_rows[[length(uniq_rows) + 1L]] <- list(gene_symbol = sym, ensembl_id = ens_val, weight = w_val)
  }
  pack$nodes[[i]]$genes <- uniq_rows
}

# Vectorized single-pass SYMBOL -> ENSEMBL enrichment across all nodes
if (has_org) {
  missing_syms <- character(0)
  for (nd in pack$nodes) {
    if (!isTRUE(nd$transcriptomic_measurable) || is.null(nd$genes)) next
    for (g in nd$genes) {
      if (is.null(g$ensembl_id) || !nzchar(as.character(g$ensembl_id))) {
        missing_syms <- c(missing_syms, toupper(trimws(as.character(g$gene_symbol))))
      }
    }
  }
  missing_syms <- unique(missing_syms[!is.na(missing_syms) & nzchar(missing_syms)])
  if (length(missing_syms) > 0L) {
    ens_map <- tryCatch(
      AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = missing_syms,
                            column = "ENSEMBL", keytype = "SYMBOL", multiVals = "first"),
      error = function(e) NULL
    )
    if (!is.null(ens_map)) {
      for (i in seq_along(pack$nodes)) {
        if (!isTRUE(pack$nodes[[i]]$transcriptomic_measurable) || is.null(pack$nodes[[i]]$genes)) next
        for (j in seq_along(pack$nodes[[i]]$genes)) {
          g <- pack$nodes[[i]]$genes[[j]]
          if (is.null(g$ensembl_id) || !nzchar(as.character(g$ensembl_id))) {
            sym <- toupper(trimws(as.character(g$gene_symbol)))
            hit <- ens_map[sym]
            if (!is.na(hit) && nzchar(hit)) {
              pack$nodes[[i]]$genes[[j]]$ensembl_id <- strip_ensembl_version(hit)
            }
          }
        }
      }
    }
  }
}

if (is.null(pack$provenance)) pack$provenance <- list()
if (has_msig) pack$provenance$msigdbr_version <- as.character(utils::packageVersion("msigdbr"))
if (has_org)  pack$provenance$org_hs_eg_version <- as.character(utils::packageVersion("org.Hs.eg.db"))
pack$provenance$kegg_included <- isTRUE(allow_kegg)

# Never leave a stale genes_sha256: recompute via aop_helpers.py when python3 is present,
# otherwise clear it so validators know the hash was not recomputed.
pack$genes_sha256 <- NULL
tmp_json <- jsonlite::toJSON(pack, pretty = TRUE, auto_unbox = TRUE, null = "null")
writeLines(tmp_json, opt$out)

app_dir <- dirname(script_dir)
if (nzchar(Sys.which("python3")) && file.exists(file.path(app_dir, "aop_helpers.py"))) {
  py_cmd <- "import json, pathlib, sys; sys.path.insert(0, sys.argv[1]); import aop_helpers; p=pathlib.Path(sys.argv[2]); d=json.loads(p.read_text(encoding='utf-8')); d['genes_sha256']=aop_helpers.compute_pack_genes_sha256(d); p.write_text(json.dumps(d, indent=2)+'\\n', encoding='utf-8')"
  rc <- system2("python3", args = c("-c", shQuote(py_cmd), shQuote(app_dir), shQuote(opt$out)))
  if (rc != 0L) warning("Could not recompute genes_sha256 via python3; left as null.")
}

cat("Frozen AOP pack written to:", opt$out, "\n")
