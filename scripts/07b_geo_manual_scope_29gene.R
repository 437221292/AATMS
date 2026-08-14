# Manually audited GEO tumor-scope sensitivity analyses for the locked 29-gene AATMS.
#
# Authority:
#   BLCA_AATMS_Study/scripts/enriched/11_geo_manual_sample_category_sensitivity.R
#
# Locked changes:
#   - Read the explicit 29-gene panel lock.
#   - Rank external C8 signatures using the new 29-gene TCGA C8 results.
#   - Write only under the repository output directories.
#
# Preserved methods:
#   - Six fixed, locally cached GEOquery objects; no cross-platform merging.
#   - The original dataset-specific manual sample-category rules.
#   - all_tumor and primary_only analysis scopes.
#   - Within-dataset ssGSEA: minSize = 5, alpha = 0.25, normalize = TRUE.
#   - External C8 Spearman tests with within-dataset/scope BH FDR.
#   - Auto-detected survival sensitivity with the original n/event gates.
#
# This script is preparation-only until it is run from the repository root.

get_this_script29 <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit) == 0L) return(NA_character_)
  normalizePath(sub("^--file=", "", hit[1]), winslash = "/", mustWork = TRUE)
}

this_script29 <- get_this_script29()
config_path29 <- file.path("scripts", "00_config.R")
if (!file.exists(config_path29) && !is.na(this_script29)) {
  config_path29 <- file.path(dirname(this_script29), "00_config.R")
}
if (!file.exists(config_path29)) stop("Cannot locate scripts/00_config.R")
source(config_path29, encoding = "UTF-8")

# The authoritative GEO workflow prepended the project library. Do this here,
# while TCGA scoring/C8 scripts remain on their separately locked system GSVA.
use_project_library29()

source_script <- file.path("scripts", "07b_geo_manual_scope_29gene.R")
run_started <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")

for (dir_path in paths29[c("derived", "results", "logs", "audit", "docs")]) {
  dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
}

normalize_for_compare29 <- function(path, must_work = FALSE) {
  tolower(normalizePath(path, winslash = "/", mustWork = must_work))
}

assert_isolated_output29 <- function(path) {
  parent <- normalize_for_compare29(dirname(path), must_work = TRUE)
  root <- normalize_for_compare29(paths29$root, must_work = TRUE)
  if (!identical(parent, root) && !startsWith(parent, paste0(root, "/"))) {
    stop("Refusing to write outside the repository output directories: ", path)
  }
  invisible(path)
}

log_file <- file.path(paths29$logs, "07b_geo_manual_scope_29gene.log")
assert_isolated_output29(log_file)

log_line <- function(...) {
  text <- paste0(...)
  cat(text, "\n")
  cat(text, "\n", file = log_file, append = TRUE)
}

write_tsv_isolated29 <- function(x, path) {
  assert_isolated_output29(path)
  write_tsv29(x, path)
  log_line("WROTE=", rel_path29(path))
  invisible(path)
}

write_text_isolated29 <- function(text, path) {
  assert_isolated_output29(path)
  writeLines(text, con = path, useBytes = TRUE)
  log_line("WROTE=", rel_path29(path))
  invisible(path)
}

require_pkg29 <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Required R package is not installed: ", pkg)
  }
}

assert_columns29 <- function(x, required, label) {
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    stop(label, " missing required columns: ", paste(missing, collapse = ", "))
  }
  invisible(TRUE)
}

assert_nonempty_file29 <- function(path, label) {
  if (!file.exists(path)) stop("Missing ", label, ": ", path)
  info <- file.info(path)
  if (is.na(info$size) || info$size <= 0) stop("Empty ", label, ": ", path)
  invisible(path)
}

safe_scale <- function(x) {
  x <- as.numeric(x)
  s <- stats::sd(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) {
    return(rep(NA_real_, length(x)))
  }
  as.numeric((x - mean(x, na.rm = TRUE)) / s)
}

safe_cor <- function(x, y) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3 || stats::sd(x[ok]) == 0 || stats::sd(y[ok]) == 0) {
    return(c(n = sum(ok), rho = NA_real_, p_value = NA_real_))
  }
  res <- suppressWarnings(
    stats::cor.test(x[ok], y[ok], method = "spearman", exact = FALSE)
  )
  c(n = sum(ok), rho = unname(res$estimate), p_value = res$p.value)
}

collapse_unique <- function(x) {
  x <- unique(x[!is.na(x) & x != ""])
  if (length(x) == 0) return("")
  paste(x, collapse = ";")
}

clean_symbol <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  vapply(x, function(one) {
    one <- trimws(one)
    if (!nzchar(one) || one %in% c("---", "NA", "na")) {
      return(NA_character_)
    }
    blocks <- strsplit(one, "///", fixed = TRUE)[[1]]
    candidates <- character(0)
    for (block in blocks) {
      fields <- trimws(strsplit(block, "//", fixed = TRUE)[[1]])
      fields <- fields[nzchar(fields) & !fields %in% c("---", "NA", "na")]
      if (length(fields) >= 2) {
        candidates <- c(candidates, fields[2])
      }
      candidates <- c(candidates, fields)
    }
    candidates <- unlist(strsplit(
      paste(candidates, collapse = ";"), "\\||,|;", perl = TRUE
    ))
    candidates <- trimws(candidates)
    candidates <- candidates[
      nzchar(candidates) & !candidates %in% c("---", "NA", "na")
    ]
    candidates <- candidates[grepl(
      "^[A-Za-z][A-Za-z0-9._-]*$", candidates
    )]
    candidates <- candidates[!grepl(
      "^(NM_|NR_|XM_|XR_|ENST|BC[0-9]|AK[0-9])",
      candidates,
      ignore.case = TRUE
    )]
    if (length(candidates) == 0) return(NA_character_)
    toupper(candidates[1])
  }, character(1))
}

extract_gene_symbols <- function(feature_data) {
  priority_cols <- c(
    "Gene Symbol", "GENE_SYMBOL", "gene_symbol", "Symbol", "SYMBOL",
    "ILMN_Gene", "Gene symbol", "gene_assignment", "mrna_assignment"
  )
  cols <- intersect(priority_cols, names(feature_data))
  if (length(cols) == 0) {
    return(rep(NA_character_, nrow(feature_data)))
  }
  out <- rep(NA_character_, nrow(feature_data))
  for (col in cols) {
    candidate <- clean_symbol(feature_data[[col]])
    fill <- is.na(out) & !is.na(candidate)
    out[fill] <- candidate[fill]
  }
  out
}

collapse_to_symbol <- function(expr, symbols) {
  symbols <- toupper(symbols)
  keep <- !is.na(symbols) & symbols != "" & rowSums(is.finite(expr)) > 0
  expr <- expr[keep, , drop = FALSE]
  symbols <- symbols[keep]
  if (nrow(expr) == 0) {
    return(matrix(numeric(0), nrow = 0, ncol = ncol(expr)))
  }
  means <- rowMeans(expr, na.rm = TRUE)
  best_idx <- tapply(
    seq_along(symbols), symbols, function(idx) idx[which.max(means[idx])]
  )
  mat <- expr[as.integer(best_idx), , drop = FALSE]
  rownames(mat) <- names(best_idx)
  mat
}

parse_characteristics <- function(pheno) {
  out <- data.frame(sample_id = rownames(pheno), stringsAsFactors = FALSE)
  chars <- grep("^characteristics", names(pheno), value = TRUE)
  for (cn in chars) {
    vals <- as.character(pheno[[cn]])
    key <- sub(":.*$", "", vals)
    value <- sub("^[^:]+:\\s*", "", vals)
    key <- tolower(trimws(key))
    key <- gsub("[^a-z0-9]+", "_", key)
    key[key == "" | is.na(key)] <- cn
    for (k in unique(key)) {
      col <- paste0("char_", k)
      if (!col %in% names(out)) out[[col]] <- NA_character_
      idx <- key == k
      out[[col]][idx] <- value[idx]
    }
  }
  cbind(out, pheno, stringsAsFactors = FALSE)
}

find_col <- function(df, patterns) {
  nms <- names(df)
  for (pat in patterns) {
    hit <- nms[grepl(pat, nms, ignore.case = TRUE)]
    if (length(hit) > 0) return(hit[1])
  }
  NA_character_
}

to_numeric_months <- function(x) {
  as.numeric(gsub("[^0-9.\\-]+", "", as.character(x)))
}

event_from_text <- function(x) {
  y <- tolower(trimws(as.character(x)))
  out <- rep(NA_integer_, length(y))
  out[y %in% c(
    "death", "dead", "dod", "doc", "uncensored", "yes", "1", "event"
  )] <- 1L
  out[y %in% c(
    "survival", "alive", "ned", "censored", "no", "0", "none"
  )] <- 0L
  out
}

mean_z_score <- function(expr_symbol, genes) {
  genes <- intersect(unique(toupper(genes)), rownames(expr_symbol))
  if (length(genes) == 0) {
    return(rep(NA_real_, ncol(expr_symbol)))
  }
  mat <- expr_symbol[genes, , drop = FALSE]
  z <- t(apply(mat, 1, safe_scale))
  colMeans(z, na.rm = TRUE)
}

run_ssgsea_scores <- function(expr_symbol, gene_sets) {
  gene_sets <- lapply(
    gene_sets,
    function(g) intersect(unique(toupper(g)), rownames(expr_symbol))
  )
  gene_sets <- gene_sets[lengths(gene_sets) >= 5]
  if (length(gene_sets) == 0) {
    return(matrix(numeric(0), nrow = 0, ncol = ncol(expr_symbol)))
  }
  param <- GSVA::ssgseaParam(
    exprData = expr_symbol,
    geneSets = gene_sets,
    minSize = 5,
    maxSize = Inf,
    alpha = 0.25,
    normalize = TRUE
  )
  as.matrix(GSVA::gsva(param, verbose = FALSE))
}

# These rule descriptions and the classifier below are copied from the
# authoritative manual-scope script without changing their scientific logic.
dataset_rule_text <- function(dataset_id) {
  switch(
    dataset_id,
    GSE120736 = list(
      primary_rule = "source_name_ch1 explicitly equals Primary bladder cancer",
      all_tumor_rule = "source_name_ch1 equals Primary bladder cancer or Recurrent bladder tumor",
      primary_confidence = "high",
      note = "Explicit primary and recurrent tumor sample-origin labels were present."
    ),
    GSE13507 = list(
      primary_rule = "source_name_ch1 or biological source explicitly equals Primary bladder cancer",
      all_tumor_rule = "primary bladder cancer or recurrent non-muscle invasive tumor; normal, MPP and surrounding mucosa excluded",
      primary_confidence = "high",
      note = "Explicit normal, surrounding mucosa, primary cancer and recurrent tumor labels were present."
    ),
    GSE31684 = list(
      primary_rule = "single bladder cancer tumor cohort; no normal or recurrent sample-origin label detected locally",
      all_tumor_rule = "source_name_ch1 equals Bladder Cancer",
      primary_confidence = "moderate",
      note = "Treated as primary-only sensitivity with caution because sample-origin labels are generic."
    ),
    GSE32894 = list(
      primary_rule = "source_name_ch1 lists Bladder Tumor UC sample identifiers; no normal or recurrent-origin label detected locally",
      all_tumor_rule = "source_name_ch1 starts with Bladder Tumor",
      primary_confidence = "moderate",
      note = "Treated as primary-only sensitivity with caution because origin is generic tumor metadata."
    ),
    GSE48075 = list(
      primary_rule = "source_name_ch1 equals Bladder tumor and clinical stage fields are tumor-stage labels",
      all_tumor_rule = "source_name_ch1 equals Bladder tumor",
      primary_confidence = "moderate",
      note = "Treated as primary-only sensitivity with caution because origin is generic tumor metadata."
    ),
    GSE83586 = list(
      primary_rule = "tissue is bladder cancer and description says pathologically reviewed TURB sample",
      all_tumor_rule = "tissue is bladder cancer",
      primary_confidence = "moderate",
      note = "Treated as primary-only sensitivity with caution because TURB metadata does not explicitly rule out recurrence."
    ),
    list(
      primary_rule = "generic tumor text without explicit normal/recurrent label",
      all_tumor_rule = "tumor/cancer text present and normal/control text absent",
      primary_confidence = "low",
      note = "Unlisted dataset; interpret primary-only sensitivity cautiously."
    )
  )
}

sample_text_fields <- function(pheno) {
  fields <- names(pheno)[grepl(
    paste0(
      "source_name|biological|tissue|title|description|stage|grade|cstage|",
      "rc_stage|tumor_stage|preopclin"
    ),
    names(pheno),
    ignore.case = TRUE
  )]
  fields <- setdiff(fields, c("status", "type"))
  if (length(fields) == 0) {
    fields <- intersect(c("sample_id", "title"), names(pheno))
  }
  unique(fields)
}

assign_manual_categories <- function(dataset_id, pheno) {
  fields <- sample_text_fields(pheno)
  text_mat <- pheno[, fields, drop = FALSE]
  text_mat[] <- lapply(text_mat, as.character)
  sample_text <- apply(text_mat, 1, function(z) {
    z <- z[!is.na(z) & nzchar(z)]
    paste(unique(z), collapse = " | ")
  })
  lower <- tolower(sample_text)

  explicit_normal <- grepl(
    paste0(
      "normal|control|surrounding cancer|surrounding mucosa|",
      "mucosae surrounding|multipotent progenitor|\\bmpp\\b"
    ),
    lower
  )
  explicit_recurrent <- grepl("recurrent", lower)
  explicit_primary <- grepl("primary bladder cancer|primary", lower) &
    !explicit_recurrent
  generic_tumor <- grepl(
    "bladder cancer|bladder tumor|bladder tumour|\\btumor\\b|\\btumour\\b|urothelial|\\bturb\\b",
    lower
  )

  include_all_tumor <- generic_tumor & !explicit_normal
  include_primary_only <- rep(FALSE, length(lower))

  if (dataset_id %in% c("GSE120736", "GSE13507")) {
    include_primary_only <- explicit_primary & !explicit_normal
  } else {
    include_primary_only <- include_all_tumor & !explicit_recurrent
  }

  manual_category <- ifelse(
    explicit_normal,
    "non_tumor_or_normal_excluded",
    ifelse(
      explicit_recurrent,
      "recurrent_tumor",
      ifelse(
        explicit_primary,
        "primary_tumor_explicit",
        ifelse(generic_tumor, "tumor_primary_not_explicit", "unclear_excluded")
      )
    )
  )

  category_confidence <- ifelse(
    manual_category %in% c(
      "primary_tumor_explicit", "recurrent_tumor",
      "non_tumor_or_normal_excluded"
    ),
    "high",
    ifelse(
      manual_category == "tumor_primary_not_explicit",
      dataset_rule_text(dataset_id)$primary_confidence,
      "low"
    )
  )

  data.frame(
    sample_id = pheno$sample_id,
    manual_sample_text = sample_text,
    manual_category = manual_category,
    include_all_tumor = include_all_tumor,
    include_primary_only = include_primary_only,
    category_confidence = category_confidence,
    fields_used = paste(fields, collapse = ";"),
    stringsAsFactors = FALSE
  )
}

require_pkg29("GSVA")
require_pkg29("Biobase")
require_pkg29("survival")

gsva_version <- as.character(utils::packageVersion("GSVA"))
if (!identical(gsva_version, "2.4.4")) {
  stop(
    "GEO method lock requires GSVA 2.4.4 from the project library; found ",
    gsva_version
  )
}

# Explicit, immutable inputs. No latest-file discovery is permitted here.
panel_path <- file.path(
  paths29$config, "AATMS_29genes.txt"
)
tcga_c8_path <- file.path(
  paths29$results, "TCGA_C8_29gene_spearman.tsv"
)
strict_c8_rdata <- file.path(
  source_project_root, "data", "processed", "rebuild",
  "immune_aatms_analysis_C8_strict_immune_20260627.RData"
)
geo_root <- file.path(
  source_project_root, "data", "raw", "external", "enriched_downloads",
  "GEO_bulk"
)
expected_datasets <- c(
  "GSE120736", "GSE13507", "GSE31684", "GSE32894", "GSE48075",
  "GSE83586"
)
gse_files <- setNames(
  file.path(
    geo_root,
    expected_datasets,
    paste0(expected_datasets, "_GEOquery_object.rds")
  ),
  expected_datasets
)

assert_nonempty_file29(panel_path, "locked 29-gene panel")
assert_nonempty_file29(tcga_c8_path, "new 29-gene TCGA C8 association table")
assert_nonempty_file29(strict_c8_rdata, "locked strict C8 RData")
invisible(mapply(
  assert_nonempty_file29,
  gse_files,
  paste("fixed GEO RDS", names(gse_files)),
  SIMPLIFY = FALSE,
  USE.NAMES = FALSE
))

panel_reread <- trimws(readLines(panel_path, warn = FALSE, encoding = "UTF-8"))
panel_reread <- panel_reread[nzchar(panel_reread)]
if (!identical(genes29, panel_reread)) {
  stop("genes29 does not exactly match the ordered 29-gene lock file")
}
if (length(genes29) != 29L || anyDuplicated(genes29) || "ATF6" %in% genes29) {
  stop("Locked 29-gene panel contract failed")
}
if (!identical(genes29, toupper(genes29))) {
  stop("Locked panel symbols must be uppercase")
}

# Load the predefined gene-set definitions. Other objects in the serialized
# source file are not referenced by this module.
strict_env <- new.env(parent = emptyenv())
loaded_strict_names <- load(strict_c8_rdata, envir = strict_env)
if (!"strict_gene_sets" %in% loaded_strict_names ||
    !exists("strict_gene_sets", envir = strict_env, inherits = FALSE)) {
  stop("Locked strict C8 RData does not contain strict_gene_sets")
}
strict_gene_sets <- get(
  "strict_gene_sets", envir = strict_env, inherits = FALSE
)
rm(strict_env)

if (!is.list(strict_gene_sets) || length(strict_gene_sets) != 138L ||
    is.null(names(strict_gene_sets)) || anyDuplicated(names(strict_gene_sets)) ||
    any(is.na(names(strict_gene_sets)) | !nzchar(names(strict_gene_sets)))) {
  stop("Expected exactly 138 uniquely named locked strict_gene_sets")
}
if (any(lengths(strict_gene_sets) == 0L)) {
  stop("At least one locked strict C8 gene set is empty")
}

tcga_c8 <- utils::read.delim(
  tcga_c8_path,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8"
)
required_c8_columns <- c("gs_name", "spearman_rho", "p_value", "FDR_BH")
assert_columns29(tcga_c8, required_c8_columns, "TCGA 29-gene C8 table")
if (nrow(tcga_c8) != 138L || anyDuplicated(tcga_c8$gs_name) ||
    any(is.na(tcga_c8$gs_name) | !nzchar(tcga_c8$gs_name))) {
  stop("TCGA 29-gene C8 table must contain 138 unique named signatures")
}
for (column in c("spearman_rho", "p_value", "FDR_BH")) {
  if (!is.numeric(tcga_c8[[column]]) || any(!is.finite(tcga_c8[[column]]))) {
    stop("TCGA 29-gene C8 column must be finite numeric: ", column)
  }
}
if (any(abs(tcga_c8$spearman_rho) > 1) ||
    any(tcga_c8$p_value < 0 | tcga_c8$p_value > 1) ||
    any(tcga_c8$FDR_BH < 0 | tcga_c8$FDR_BH > 1)) {
  stop("TCGA 29-gene C8 table contains out-of-range statistics")
}
if (!setequal(tcga_c8$gs_name, names(strict_gene_sets))) {
  stop(
    "TCGA 29-gene C8 signatures do not match the 138 locked strict gene sets"
  )
}
expected_fdr <- stats::p.adjust(tcga_c8$p_value, method = "BH")
if (max(abs(expected_fdr - tcga_c8$FDR_BH)) > 1e-8) {
  stop("TCGA 29-gene C8 FDR_BH does not reproduce BH adjustment")
}

top_immune <- tcga_c8[
  order(tcga_c8$FDR_BH, -abs(tcga_c8$spearman_rho)), "gs_name"
]
top_immune <- unique(top_immune[seq_len(min(30L, length(top_immune)))])
if (length(top_immune) != 30L) stop("Expected 30 top TCGA C8 signatures")

macrophage_keywords <- "MACROPHAGE|MONOCYTE|MYELOID|DENDRITIC|MICROGLIA|KUPFFER"
macrophage_sets <- names(strict_gene_sets)[grepl(
  macrophage_keywords,
  names(strict_gene_sets),
  ignore.case = TRUE
)]
selected_signatures <- unique(c(top_immune, macrophage_sets))
external_immune_sets <- strict_gene_sets[selected_signatures]
if (!identical(names(external_immune_sets), selected_signatures)) {
  stop("Failed to align selected external C8 signatures to strict_gene_sets")
}

c8_selection_audit <- merge(
  data.frame(
    gs_name = selected_signatures,
    selected_top30_TCGA_FDR_then_abs_rho = selected_signatures %in% top_immune,
    selected_macrophage_or_myeloid_keyword = selected_signatures %in% macrophage_sets,
    locked_gene_set_size = lengths(strict_gene_sets[selected_signatures]),
    stringsAsFactors = FALSE
  ),
  tcga_c8[, required_c8_columns, drop = FALSE],
  by = "gs_name",
  all.x = TRUE,
  sort = FALSE
)
c8_selection_audit <- c8_selection_audit[
  match(selected_signatures, c8_selection_audit$gs_name), , drop = FALSE
]
c8_selection_audit$selection_order <- seq_len(nrow(c8_selection_audit))

input_paths <- c(
  panel_path,
  tcga_c8_path,
  strict_c8_rdata,
  unname(gse_files)
)
input_roles <- c(
  "locked_29gene_panel",
  "new_29gene_TCGA_C8_association_ranking",
  "locked_138_strict_C8_gene_set_definitions",
  paste0("fixed_GEO_RDS_", names(gse_files))
)
input_info <- file.info(input_paths)
input_manifest <- data.frame(
  input_role = input_roles,
  path = vapply(input_paths, rel_path29, character(1)),
  file_size_bytes = as.numeric(input_info$size),
  last_modified = format(input_info$mtime, "%Y-%m-%d %H:%M:%S %z"),
  md5 = unname(tools::md5sum(input_paths)),
  source_script = source_script,
  stringsAsFactors = FALSE
)

rule_rows <- list()
assignment_rows <- list()
score_rows <- list()
immune_rows_all <- list()
survival_rows <- list()
scope_count_rows <- list()
matrix_inventory_rows <- list()

log_line(
  "START_GEO_MANUAL_SCOPE_29GENE datasets=", length(gse_files),
  " gsva=", gsva_version,
  " run_started=", run_started
)

for (dataset_id in names(gse_files)) {
  gse_file <- gse_files[[dataset_id]]
  log_line("DATASET_START=", dataset_id)
  rule <- dataset_rule_text(dataset_id)
  gse <- readRDS(gse_file)
  if (inherits(gse, "ExpressionSet")) gse <- list(gse)
  if (!is.list(gse) || length(gse) == 0L ||
      !all(vapply(gse, inherits, logical(1), what = "ExpressionSet"))) {
    stop("GEO RDS must contain ExpressionSet object(s): ", dataset_id)
  }

  for (idx in seq_along(gse)) {
    eset <- gse[[idx]]
    expr <- Biobase::exprs(eset)
    pheno_raw <- Biobase::pData(eset)
    feature <- Biobase::fData(eset)
    platform <- Biobase::annotation(eset)

    if (!is.matrix(expr) || !is.numeric(expr) ||
        nrow(expr) == 0L || ncol(expr) == 0L) {
      stop("Invalid numeric expression matrix: ", dataset_id, " matrix ", idx)
    }
    if (is.null(colnames(expr)) || anyDuplicated(colnames(expr)) ||
        any(is.na(colnames(expr)) | !nzchar(colnames(expr)))) {
      stop("Expression sample IDs must be nonempty and unique: ", dataset_id)
    }
    if (nrow(pheno_raw) != ncol(expr) || nrow(feature) != nrow(expr)) {
      stop("Expression/phenotype/feature dimensions differ: ", dataset_id)
    }
    if (is.null(rownames(pheno_raw)) || anyDuplicated(rownames(pheno_raw))) {
      stop("Phenotype row names must be unique: ", dataset_id)
    }

    pheno <- parse_characteristics(pheno_raw)
    symbols <- extract_gene_symbols(feature)
    expr_symbol <- collapse_to_symbol(expr, symbols)
    if (nrow(expr_symbol) == 0L || ncol(expr_symbol) != ncol(expr)) {
      stop("No valid symbol-collapsed expression matrix: ", dataset_id)
    }

    match_idx <- match(colnames(expr_symbol), pheno$sample_id)
    if (any(is.na(match_idx)) || anyDuplicated(match_idx)) {
      stop("Cannot uniquely align phenotype rows to expression columns: ", dataset_id)
    }
    pheno <- pheno[match_idx, , drop = FALSE]
    if (!identical(as.character(pheno$sample_id), colnames(expr_symbol))) {
      stop("Post-match sample alignment failed: ", dataset_id)
    }

    assignment <- assign_manual_categories(dataset_id, pheno)
    if (nrow(assignment) != ncol(expr_symbol) ||
        !identical(assignment$sample_id, colnames(expr_symbol))) {
      stop("Manual category assignments are not sample-aligned: ", dataset_id)
    }
    if (any(assignment$include_primary_only & !assignment$include_all_tumor)) {
      stop("primary_only must be a subset of all_tumor: ", dataset_id)
    }
    if (any(
      assignment$manual_category == "recurrent_tumor" &
        assignment$include_primary_only
    )) {
      stop("Recurrent samples entered primary_only: ", dataset_id)
    }
    if (any(
      assignment$manual_category == "non_tumor_or_normal_excluded" &
        (assignment$include_all_tumor | assignment$include_primary_only)
    )) {
      stop("Normal/non-tumor samples entered an analysis scope: ", dataset_id)
    }
    if (sum(assignment$include_all_tumor) == 0L ||
        sum(assignment$include_primary_only) == 0L) {
      stop("A required manual analysis scope is empty: ", dataset_id)
    }

    common_aatms <- intersect(genes29, rownames(expr_symbol))
    coverage_fraction <- length(common_aatms) / length(genes29)
    immune_eligible_sets <- external_immune_sets[vapply(
      external_immune_sets,
      function(g) length(intersect(toupper(g), rownames(expr_symbol))) >= 5,
      logical(1)
    )]

    matrix_inventory_rows[[length(matrix_inventory_rows) + 1L]] <- data.frame(
      dataset_id = dataset_id,
      matrix_index = idx,
      platform = platform,
      expression_features = nrow(expr),
      symbol_collapsed_genes = nrow(expr_symbol),
      expression_samples = ncol(expr_symbol),
      phenotype_samples = nrow(pheno),
      selected_C8_signatures_total = length(external_immune_sets),
      selected_C8_signatures_eligible_ge5 = length(immune_eligible_sets),
      source_GEO_RDS = rel_path29(gse_file),
      source_script = source_script,
      stringsAsFactors = FALSE
    )

    rule_rows[[length(rule_rows) + 1L]] <- data.frame(
      dataset_id = dataset_id,
      matrix_index = idx,
      platform = platform,
      n_samples = ncol(expr_symbol),
      all_tumor_rule = rule$all_tumor_rule,
      primary_only_rule = rule$primary_rule,
      primary_rule_confidence = rule$primary_confidence,
      excluded_categories = paste0(
        "normal/control/surrounding mucosa/MPP/non-tumor/unclear; ",
        "recurrent tumors excluded from primary-only"
      ),
      manual_review_note = rule$note,
      fields_audited = collapse_unique(unique(assignment$fields_used)),
      AATMS_gene_coverage_count = length(common_aatms),
      AATMS_gene_coverage_fraction = coverage_fraction,
      source_GEO_RDS = rel_path29(gse_file),
      source_script = source_script,
      stringsAsFactors = FALSE
    )

    assignment_rows[[length(assignment_rows) + 1L]] <- data.frame(
      dataset_id = dataset_id,
      matrix_index = idx,
      platform = platform,
      assignment,
      source_script = source_script,
      stringsAsFactors = FALSE
    )

    scope_count_rows[[length(scope_count_rows) + 1L]] <- data.frame(
      dataset_id = dataset_id,
      matrix_index = idx,
      analysis_scope = c("all_tumor", "primary_only"),
      n_samples = c(
        sum(assignment$include_all_tumor),
        sum(assignment$include_primary_only)
      ),
      n_primary_explicit = c(
        sum(
          assignment$manual_category == "primary_tumor_explicit" &
            assignment$include_all_tumor
        ),
        sum(
          assignment$manual_category == "primary_tumor_explicit" &
            assignment$include_primary_only
        )
      ),
      n_primary_not_explicit = c(
        sum(
          assignment$manual_category == "tumor_primary_not_explicit" &
            assignment$include_all_tumor
        ),
        sum(
          assignment$manual_category == "tumor_primary_not_explicit" &
            assignment$include_primary_only
        )
      ),
      n_recurrent = c(
        sum(
          assignment$manual_category == "recurrent_tumor" &
            assignment$include_all_tumor
        ),
        sum(
          assignment$manual_category == "recurrent_tumor" &
            assignment$include_primary_only
        )
      ),
      primary_rule_confidence = rule$primary_confidence,
      source_script = source_script,
      stringsAsFactors = FALSE
    )

    if (coverage_fraction < 0.50) {
      log_line(
        "SKIP_LOW_AATMS_COVERAGE dataset=", dataset_id,
        " matrix=", idx,
        " coverage=", round(coverage_fraction, 3)
      )
      next
    }

    aatms_mean_z <- mean_z_score(expr_symbol, common_aatms)
    aatms_score_matrix <- run_ssgsea_scores(
      expr_symbol,
      list(AATMS_29gene = common_aatms)
    )
    if (!identical(dim(aatms_score_matrix), c(1L, ncol(expr_symbol)))) {
      stop("AATMS ssGSEA output dimension failed: ", dataset_id)
    }
    aatms_ssgsea <- as.numeric(aatms_score_matrix[1, ])
    if (any(!is.finite(aatms_ssgsea))) {
      stop("AATMS ssGSEA produced non-finite scores: ", dataset_id)
    }

    score_rows[[length(score_rows) + 1L]] <- data.frame(
      dataset_id = dataset_id,
      matrix_index = idx,
      platform = platform,
      sample_id = colnames(expr_symbol),
      AATMS_mean_zscore = aatms_mean_z,
      AATMS_ssGSEA = aatms_ssgsea,
      AATMS_gene_coverage_count = length(common_aatms),
      AATMS_gene_coverage_fraction = coverage_fraction,
      manual_category = assignment$manual_category,
      include_all_tumor = assignment$include_all_tumor,
      include_primary_only = assignment$include_primary_only,
      category_confidence = assignment$category_confidence,
      normalization_within_dataset = paste0(
        "GEO_series_matrix_used_as_provided_then_symbol_collapse_and_",
        "within_dataset_scoring"
      ),
      ssgsea_minSize = 5L,
      ssgsea_alpha = 0.25,
      ssgsea_normalize = TRUE,
      source_script = source_script,
      stringsAsFactors = FALSE
    )

    if (length(immune_eligible_sets) > 0L) {
      immune_scores <- run_ssgsea_scores(expr_symbol, immune_eligible_sets)
      if (ncol(immune_scores) != ncol(expr_symbol) ||
          !setequal(rownames(immune_scores), names(immune_eligible_sets))) {
        stop("External C8 ssGSEA output contract failed: ", dataset_id)
      }

      for (scope in c("all_tumor", "primary_only")) {
        include <- if (scope == "all_tumor") {
          assignment$include_all_tumor
        } else {
          assignment$include_primary_only
        }
        if (sum(include) < 20L) next

        scope_rows <- lapply(rownames(immune_scores), function(sig) {
          cor_out <- safe_cor(
            aatms_ssgsea[include], immune_scores[sig, include]
          )
          genes_detected <- length(intersect(
            toupper(immune_eligible_sets[[sig]]), rownames(expr_symbol)
          ))
          data.frame(
            dataset_id = dataset_id,
            matrix_index = idx,
            platform = platform,
            analysis_scope = scope,
            primary_rule_confidence = rule$primary_confidence,
            immune_signature = sig,
            signature_family = ifelse(
              grepl(macrophage_keywords, sig, ignore.case = TRUE),
              "macrophage_or_myeloid_related",
              "top_TCGA_C8_association"
            ),
            test = "Spearman correlation within manually categorized GEO subset",
            n = unname(cor_out["n"]),
            rho = unname(cor_out["rho"]),
            p_value = unname(cor_out["p_value"]),
            detected_signature_genes = genes_detected,
            direction = ifelse(
              cor_out["rho"] > 0, "positive", "negative"
            ),
            source_script = source_script,
            stringsAsFactors = FALSE
          )
        })
        immune_rows_all[[length(immune_rows_all) + 1L]] <- do.call(
          rbind, scope_rows
        )
      }
    }

    time_col <- find_col(pheno, c(
      "survival_month", "survival\\.months", "time_to_dod", "survival_mo",
      "follow.*month", "os_time"
    ))
    event_col <- find_col(pheno, c(
      "overall_survival", "dod_event", "os_censor", "last_known_status",
      "vital_status", "death"
    ))
    if (!is.na(time_col) && !is.na(event_col)) {
      time_months <- suppressWarnings(to_numeric_months(pheno[[time_col]]))
      event <- event_from_text(pheno[[event_col]])

      for (scope in c("all_tumor", "primary_only")) {
        include <- if (scope == "all_tumor") {
          assignment$include_all_tumor
        } else {
          assignment$include_primary_only
        }
        sdat <- data.frame(
          time_months = time_months[include],
          event = event[include],
          AATMS_ssGSEA = aatms_ssgsea[include]
        )
        sdat <- sdat[
          is.finite(sdat$time_months) & sdat$time_months > 0 &
            !is.na(sdat$event) & is.finite(sdat$AATMS_ssGSEA),
          , drop = FALSE
        ]

        if (nrow(sdat) >= 30L && sum(sdat$event == 1L) >= 10L) {
          sdat$AATMS_sd <- safe_scale(sdat$AATMS_ssGSEA)
          if (any(!is.finite(sdat$AATMS_sd))) {
            stop("Cannot standardize GEO AATMS survival exposure: ", dataset_id)
          }
          fit <- survival::coxph(
            survival::Surv(time_months, event) ~ AATMS_sd,
            data = sdat,
            ties = "efron"
          )
          sm <- summary(fit)
          ci <- suppressWarnings(stats::confint(fit))
          survival_rows[[length(survival_rows) + 1L]] <- data.frame(
            dataset_id = dataset_id,
            matrix_index = idx,
            platform = platform,
            analysis_scope = scope,
            endpoint = paste0(
              "auto_detected_from_", time_col, "_and_", event_col
            ),
            model = paste0(
              "coxph(Surv(time_months,event) ~ ",
              "AATMS_ssGSEA_per_1SD)"
            ),
            n = fit$n,
            events = fit$nevent,
            HR = exp(stats::coef(fit))[1],
            CI_lower = exp(ci[1, 1]),
            CI_upper = exp(ci[1, 2]),
            p_value = sm$coefficients[1, "Pr(>|z|)"],
            direction = ifelse(
              exp(stats::coef(fit))[1] > 1, "HR_above_1", "HR_below_1"
            ),
            time_col = time_col,
            event_col = event_col,
            primary_rule_confidence = rule$primary_confidence,
            status = paste0(
              "manual_sample_category_sensitivity_auto_endpoint_",
              "requires_review_before_claim"
            ),
            source_script = source_script,
            stringsAsFactors = FALSE
          )
        } else {
          survival_rows[[length(survival_rows) + 1L]] <- data.frame(
            dataset_id = dataset_id,
            matrix_index = idx,
            platform = platform,
            analysis_scope = scope,
            endpoint = paste0(
              "auto_detected_from_", time_col, "_and_", event_col
            ),
            model = "not_run",
            n = nrow(sdat),
            events = sum(sdat$event == 1L, na.rm = TRUE),
            HR = NA_real_,
            CI_lower = NA_real_,
            CI_upper = NA_real_,
            p_value = NA_real_,
            direction = "",
            time_col = time_col,
            event_col = event_col,
            primary_rule_confidence = rule$primary_confidence,
            status = paste0(
              "not_run_insufficient_complete_cases_or_events_after_",
              "manual_category_filter"
            ),
            source_script = source_script,
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  log_line("DATASET_END=", dataset_id)
}

bind_or_empty29 <- function(rows) {
  if (length(rows) > 0L) do.call(rbind, rows) else data.frame()
}

rules <- bind_or_empty29(rule_rows)
assignments <- bind_or_empty29(assignment_rows)
scope_counts <- bind_or_empty29(scope_count_rows)
scores <- bind_or_empty29(score_rows)
immune_validation <- bind_or_empty29(immune_rows_all)
survival_validation <- bind_or_empty29(survival_rows)
matrix_inventory <- bind_or_empty29(matrix_inventory_rows)

# Preserve auditable headers even when a sensitivity module has no eligible
# rows. This does not change any inclusion rule or statistical result.
if (nrow(scores) == 0L) {
  scores <- data.frame(
    dataset_id = character(), matrix_index = integer(), platform = character(),
    sample_id = character(), AATMS_mean_zscore = numeric(),
    AATMS_ssGSEA = numeric(), AATMS_gene_coverage_count = integer(),
    AATMS_gene_coverage_fraction = numeric(), manual_category = character(),
    include_all_tumor = logical(), include_primary_only = logical(),
    category_confidence = character(), normalization_within_dataset = character(),
    ssgsea_minSize = integer(), ssgsea_alpha = numeric(),
    ssgsea_normalize = logical(), source_script = character(),
    stringsAsFactors = FALSE
  )
}
if (nrow(immune_validation) == 0L) {
  immune_validation <- data.frame(
    dataset_id = character(), matrix_index = integer(), platform = character(),
    analysis_scope = character(), primary_rule_confidence = character(),
    immune_signature = character(), signature_family = character(),
    test = character(), n = integer(), rho = numeric(), p_value = numeric(),
    detected_signature_genes = integer(), direction = character(),
    source_script = character(), stringsAsFactors = FALSE
  )
}
if (nrow(survival_validation) == 0L) {
  survival_validation <- data.frame(
    dataset_id = character(), matrix_index = integer(), platform = character(),
    analysis_scope = character(), endpoint = character(), model = character(),
    n = integer(), events = integer(), HR = numeric(), CI_lower = numeric(),
    CI_upper = numeric(), p_value = numeric(), direction = character(),
    time_col = character(), event_col = character(),
    primary_rule_confidence = character(), status = character(),
    source_script = character(), stringsAsFactors = FALSE
  )
}

if (nrow(rules) == 0L || nrow(assignments) == 0L ||
    nrow(scope_counts) == 0L || nrow(matrix_inventory) == 0L) {
  stop("Required GEO audit tables are empty")
}
if (!setequal(unique(rules$dataset_id), expected_datasets) ||
    !setequal(unique(assignments$dataset_id), expected_datasets) ||
    !setequal(unique(scope_counts$dataset_id), expected_datasets)) {
  stop("Final GEO tables do not contain exactly the six fixed datasets")
}
if (!setequal(unique(scope_counts$analysis_scope), c(
  "all_tumor", "primary_only"
))) {
  stop("Final scope table does not contain both locked analysis scopes")
}

if (nrow(immune_validation) > 0L) {
  immune_validation$FDR_BH_within_dataset_scope <- NA_real_
  keys <- interaction(
    immune_validation$dataset_id,
    immune_validation$matrix_index,
    immune_validation$analysis_scope,
    drop = TRUE
  )
  for (key in levels(keys)) {
    idx <- which(keys == key)
    immune_validation$FDR_BH_within_dataset_scope[idx] <- stats::p.adjust(
      immune_validation$p_value[idx], method = "BH"
    )
  }
  if (any(
    immune_validation$FDR_BH_within_dataset_scope < 0 |
      immune_validation$FDR_BH_within_dataset_scope > 1,
    na.rm = TRUE
  )) {
    stop("External C8 BH FDR values are out of range")
  }
}

immune_summary <- data.frame(
  dataset_id = character(), matrix_index = integer(),
  analysis_scope = character(), immune_signatures_tested = integer(),
  positive_FDR_lt_0_05 = integer(), negative_FDR_lt_0_05 = integer(),
  top_signature = character(), top_signature_rho = numeric(),
  top_signature_FDR_BH = numeric(), primary_rule_confidence = character(),
  source_script = character(), stringsAsFactors = FALSE
)
if (nrow(immune_validation) > 0L) {
  split_key <- interaction(
    immune_validation$dataset_id,
    immune_validation$matrix_index,
    immune_validation$analysis_scope,
    drop = TRUE
  )
  immune_summary <- do.call(rbind, lapply(
    split(immune_validation, split_key),
    function(df) {
      top <- df[
        order(df$FDR_BH_within_dataset_scope, -abs(df$rho)),
        , drop = FALSE
      ][1, , drop = FALSE]
      data.frame(
        dataset_id = top$dataset_id,
        matrix_index = top$matrix_index,
        analysis_scope = top$analysis_scope,
        immune_signatures_tested = nrow(df),
        positive_FDR_lt_0_05 = sum(
          df$rho > 0 & df$FDR_BH_within_dataset_scope < 0.05,
          na.rm = TRUE
        ),
        negative_FDR_lt_0_05 = sum(
          df$rho < 0 & df$FDR_BH_within_dataset_scope < 0.05,
          na.rm = TRUE
        ),
        top_signature = top$immune_signature,
        top_signature_rho = top$rho,
        top_signature_FDR_BH = top$FDR_BH_within_dataset_scope,
        primary_rule_confidence = top$primary_rule_confidence,
        source_script = source_script,
        stringsAsFactors = FALSE
      )
    }
  ))
}

summary_table <- merge(
  scope_counts,
  immune_summary,
  by = c(
    "dataset_id", "matrix_index", "analysis_scope",
    "primary_rule_confidence", "source_script"
  ),
  all.x = TRUE
)
summary_table <- summary_table[
  order(
    match(summary_table$dataset_id, expected_datasets),
    summary_table$matrix_index,
    match(summary_table$analysis_scope, c("all_tumor", "primary_only"))
  ),
  , drop = FALSE
]

validation_table <- data.frame(
  check_id = c(
    "locked_panel_size",
    "ATF6_absent",
    "fixed_GEO_RDS_count",
    "fixed_GEO_dataset_set",
    "strict_C8_gene_set_count",
    "new_TCGA_C8_row_count",
    "new_TCGA_C8_signature_match",
    "new_TCGA_C8_BH_reproducible",
    "GSVA_version_for_GEO",
    "analysis_scopes",
    "primary_scope_subset_of_all_tumor",
    "writes_isolated_to_29gene_root"
  ),
  status = rep("PASS", 12L),
  observed = c(
    as.character(length(genes29)),
    as.character(!"ATF6" %in% genes29),
    as.character(length(gse_files)),
    paste(sort(unique(rules$dataset_id)), collapse = ";"),
    as.character(length(strict_gene_sets)),
    as.character(nrow(tcga_c8)),
    as.character(setequal(tcga_c8$gs_name, names(strict_gene_sets))),
    as.character(max(abs(expected_fdr - tcga_c8$FDR_BH)) <= 1e-8),
    gsva_version,
    paste(sort(unique(scope_counts$analysis_scope)), collapse = ";"),
    as.character(!any(assignments$include_primary_only &
      !assignments$include_all_tumor)),
    rel_path29(paths29$root)
  ),
  expected = c(
    "29",
    "TRUE",
    "6",
    paste(sort(expected_datasets), collapse = ";"),
    "138",
    "138",
    "TRUE",
    "TRUE",
    "2.4.4",
    "all_tumor;primary_only",
    "TRUE",
    "."
  ),
  source_script = source_script,
  stringsAsFactors = FALSE
)

rules_path <- file.path(
  paths29$results, "external_GEO_manual_sample_category_rules_29gene.tsv"
)
assignments_path <- file.path(
  paths29$results, "external_GEO_sample_category_assignments_29gene.tsv"
)
scope_counts_path <- file.path(
  paths29$results, "external_GEO_scope_counts_29gene.tsv"
)
scores_path <- file.path(
  paths29$results, "external_AATMS_scores_manual_categories_29gene.tsv"
)
immune_path <- file.path(
  paths29$results, "external_C8_validation_primary_all_tumor_29gene.tsv"
)
survival_path <- file.path(
  paths29$results, "external_survival_validation_primary_all_tumor_29gene.tsv"
)
summary_path <- file.path(
  paths29$results,
  "external_GEO_primary_all_tumor_sensitivity_summary_29gene.tsv"
)
matrix_inventory_path <- file.path(
  paths29$audit, "external_GEO_matrix_inventory_29gene.tsv"
)
c8_selection_path <- file.path(
  paths29$audit, "external_GEO_C8_selection_audit_29gene.tsv"
)
input_manifest_path <- file.path(
  paths29$audit, "external_GEO_manual_scope_input_manifest_29gene.tsv"
)
validation_path <- file.path(
  paths29$audit, "external_GEO_manual_scope_validation_29gene.tsv"
)
summary_md_path <- file.path(
  paths29$docs,
  "external_GEO_primary_all_tumor_sensitivity_summary_29gene.md"
)
rdata_path <- file.path(
  paths29$derived, "external_GEO_manual_scope_analysis_29gene.RData"
)
session_path <- file.path(
  paths29$logs, "sessionInfo_07b_geo_manual_scope_29gene.txt"
)

output_paths <- c(
  rules_path, assignments_path, scope_counts_path, scores_path, immune_path,
  survival_path, summary_path, matrix_inventory_path, c8_selection_path,
  input_manifest_path, validation_path, summary_md_path, rdata_path,
  session_path, log_file
)
invisible(lapply(output_paths, assert_isolated_output29))

write_tsv_isolated29(rules, rules_path)
write_tsv_isolated29(assignments, assignments_path)
write_tsv_isolated29(scope_counts, scope_counts_path)
write_tsv_isolated29(scores, scores_path)
write_tsv_isolated29(immune_validation, immune_path)
write_tsv_isolated29(survival_validation, survival_path)
write_tsv_isolated29(summary_table, summary_path)
write_tsv_isolated29(matrix_inventory, matrix_inventory_path)
write_tsv_isolated29(c8_selection_audit, c8_selection_path)
write_tsv_isolated29(input_manifest, input_manifest_path)
write_tsv_isolated29(validation_table, validation_path)

summary_lines <- c(
  "# GEO Manual Sample Category and Sensitivity Summary (29-gene AATMS)",
  "",
  paste0("Run started: ", run_started),
  "",
  "Purpose:",
  "",
  paste0(
    "This analysis preserves the manually audited GEO sample-origin rules and ",
    "repeats external C8-direction and survival sensitivity analyses for the ",
    "locked 29-gene AATMS in two scopes: all tumor and primary only."
  ),
  "",
  "Locked inputs:",
  "",
  paste0("- 29-gene panel: `", rel_path29(panel_path), "`"),
  paste0("- New TCGA C8 ranking: `", rel_path29(tcga_c8_path), "`"),
  paste0("- Locked strict C8 definitions: `", rel_path29(strict_c8_rdata), "`"),
  paste0("- Fixed GEO RDS objects: ", paste(names(gse_files), collapse = ", "), "."),
  "",
  "Method invariants:",
  "",
  "- GEO matrices are analyzed separately and are never merged across platforms.",
  "- ssGSEA uses minSize=5, alpha=0.25, and normalize=TRUE.",
  "- C8 P values use Benjamini-Hochberg correction within each dataset and scope.",
  "- Survival endpoints remain auto-parsed sensitivity evidence.",
  "",
  "Dataset-level scope audit:",
  ""
)

for (row_idx in seq_len(nrow(rules))) {
  one_rule <- rules[row_idx, , drop = FALSE]
  one_counts <- scope_counts[
    scope_counts$dataset_id == one_rule$dataset_id &
      scope_counts$matrix_index == one_rule$matrix_index,
    , drop = FALSE
  ]
  all_n <- one_counts$n_samples[one_counts$analysis_scope == "all_tumor"]
  primary_n <- one_counts$n_samples[one_counts$analysis_scope == "primary_only"]
  summary_lines <- c(
    summary_lines,
    paste0(
      "- ", one_rule$dataset_id, " matrix ", one_rule$matrix_index,
      ": all-tumor n=", all_n,
      ", primary-only n=", primary_n,
      ", primary confidence=", one_rule$primary_rule_confidence,
      ". ", one_rule$manual_review_note
    )
  )
}

summary_lines <- c(
  summary_lines,
  "",
  "Boundary:",
  "",
  paste0(
    "Primary-only results from datasets with generic tumor metadata are ",
    "sensitivity analyses and do not establish that every sample is a ",
    "treatment-naive primary tumor. Auto-parsed survival endpoints require ",
    "endpoint-level review before any manuscript claim."
  )
)
write_text_isolated29(summary_lines, summary_md_path)

assert_isolated_output29(rdata_path)
save(
  rules, assignments, scope_counts, scores, immune_validation,
  survival_validation, immune_summary, summary_table, matrix_inventory,
  c8_selection_audit, input_manifest, validation_table,
  file = rdata_path
)
log_line("WROTE=", rel_path29(rdata_path))

write_text_isolated29(capture.output(sessionInfo()), session_path)
log_line(
  "DONE_GEO_MANUAL_SCOPE_29GENE summary=", rel_path29(summary_path),
  " datasets=", length(unique(rules$dataset_id)),
  " matrices=", nrow(rules)
)
