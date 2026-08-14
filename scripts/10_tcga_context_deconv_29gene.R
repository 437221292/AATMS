# ============================================================================
# Script: 10_tcga_context_deconv_29gene.R
# Purpose:
#   Refit the locked TCGA context, clinical, ESTIMATE, and quanTIseq
#   associations using the predefined 29-gene AATMS score.
#
# Method locks reused without reselection:
#   - Fixed marker panels, marker-score construction, clinical tests, and
#     molecular-subtype availability logic from:
#       scripts/enriched/01_generate_local_enriched_outputs.R
#   - Clinical-adjusted linear models and ESTIMATE adjustment models from:
#       scripts/enriched/04_run_tcga_deconvolution_and_purity_models.R
#
# Important boundary:
#   This script does not recalculate TMM expression, clinical variables,
#   ESTIMATE scores, or quanTIseq scores. It explicitly removes the historical
#   pseudo sample ID "gene_symbol" from the reused target-score files, requires
#   the cleaned target IDs to match the authoritative 406 TCGA matrix_col_id
#   values exactly, and then refits associations with the new 29-gene score.
# ============================================================================

source(file.path("scripts", "00_config.R"),
  encoding = "UTF-8")

script_rel <- "scripts/10_tcga_context_deconv_29gene.R"
marker_method_source <- "BLCA_AATMS_Study/scripts/enriched/01_generate_local_enriched_outputs.R"
deconv_method_source <- "BLCA_AATMS_Study/scripts/enriched/04_run_tcga_deconvolution_and_purity_models.R"

invisible(lapply(paths29[c("results", "audit", "logs", "docs")], dir.create,
  recursive = TRUE, showWarnings = FALSE))

log_path <- file.path(paths29$logs, "10_tcga_context_deconv_29gene.log")
log_line29 <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_path, append = TRUE)
  invisible(msg)
}

read_tsv_locked29 <- function(path) {
  utils::read.delim(path, header = TRUE, sep = "\t", quote = "",
    comment.char = "", check.names = FALSE, stringsAsFactors = FALSE,
    fileEncoding = "UTF-8", na.strings = c("", "NA"))
}

require_columns29 <- function(x, required, label) {
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    stop(label, " missing required columns: ", paste(missing, collapse = ", "))
  }
  invisible(TRUE)
}

collapse_unique29 <- function(x) {
  x <- unique(as.character(x[!is.na(x) & nzchar(as.character(x))]))
  if (!length(x)) "" else paste(x, collapse = ";")
}

stage_major29 <- function(stage) {
  x <- trimws(as.character(stage))
  out <- rep(NA_character_, length(x))
  out[grepl("^Stage 0", x)] <- "Stage 0/I"
  out[grepl("^Stage I($|A$|B$|C$)", x)] <- "Stage 0/I"
  out[grepl("^Stage II($|A$|B$|C$)", x)] <- "Stage II"
  out[grepl("^Stage III($|A$|B$|C$)", x)] <- "Stage III"
  out[grepl("^Stage IV($|A$|B$|C$)", x)] <- "Stage IV"
  out
}

mean_z_set_score29 <- function(expr_symbol, genes) {
  genes <- intersect(unique(toupper(genes)), rownames(expr_symbol))
  if (!length(genes)) return(rep(NA_real_, ncol(expr_symbol)))
  mat <- expr_symbol[genes, , drop = FALSE]
  z <- t(apply(mat, 1, safe_scale29))
  colMeans(z, na.rm = TRUE)
}

max_abs_diff29 <- function(x, y) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  ok <- is.finite(x) & is.finite(y)
  if (!any(ok)) return(NA_real_)
  max(abs(x[ok] - y[ok]))
}

assert_numeric_match29 <- function(x, y, label, tolerance = 1e-12) {
  if (length(x) != length(y)) stop(label, " length mismatch")
  if (!identical(is.na(x), is.na(y))) stop(label, " NA pattern mismatch")
  d <- max_abs_diff29(x, y)
  if (is.finite(d) && d > tolerance) {
    stop(label, " differs; max absolute difference=", format(d, scientific = TRUE))
  }
  d
}

assert_exact_ids29 <- function(label, ids, authority_ids) {
  ids <- as.character(ids)
  if (anyNA(ids) || any(!nzchar(trimws(ids)))) stop(label, " contains missing/blank IDs")
  missing_ids <- setdiff(authority_ids, unique(ids))
  extra_ids <- setdiff(unique(ids), authority_ids)
  if (length(missing_ids) || length(extra_ids)) {
    stop(label, " ID mismatch: missing=", length(missing_ids),
      ", extra=", length(extra_ids),
      if (length(missing_ids)) paste0("; missing IDs=", paste(missing_ids, collapse = ";")) else "",
      if (length(extra_ids)) paste0("; extra IDs=", paste(extra_ids, collapse = ";")) else "")
  }
  invisible(TRUE)
}

fit_lm_row29 <- function(df, outcome, covariate = NULL) {
  needed <- c(outcome, "AATMS_z", "age_at_index_decade", "gender", "stage_0I")
  if (!is.null(covariate)) needed <- c(needed, covariate)
  model_df <- df[, needed, drop = FALSE]
  model_df <- model_df[complete.cases(model_df), , drop = FALSE]
  if (nrow(model_df) < 30L ||
      stats::sd(model_df[[outcome]], na.rm = TRUE) == 0 ||
      stats::sd(model_df$AATMS_z, na.rm = TRUE) == 0) {
    return(c(n = nrow(model_df), beta = NA_real_, se = NA_real_, t = NA_real_,
      p = NA_real_, adj_r2 = NA_real_))
  }
  names(model_df)[names(model_df) == outcome] <- "outcome_score"
  rhs <- c("AATMS_z", "age_at_index_decade", "gender", "stage_0I")
  if (!is.null(covariate)) {
    names(model_df)[names(model_df) == covariate] <- "adjustment_score"
    rhs <- c(rhs, "adjustment_score")
  }
  form <- stats::as.formula(paste("outcome_score ~", paste(rhs, collapse = " + ")))
  fit <- stats::lm(form, data = model_df)
  co <- summary(fit)$coefficients
  if (!"AATMS_z" %in% rownames(co)) {
    return(c(n = nrow(model_df), beta = NA_real_, se = NA_real_, t = NA_real_,
      p = NA_real_, adj_r2 = summary(fit)$adj.r.squared))
  }
  c(
    n = nrow(model_df),
    beta = unname(co["AATMS_z", "Estimate"]),
    se = unname(co["AATMS_z", "Std. Error"]),
    t = unname(co["AATMS_z", "t value"]),
    p = unname(co["AATMS_z", "Pr(>|t|)"]),
    adj_r2 = summary(fit)$adj.r.squared
  )
}

input_paths <- c(
  score_rdata = file.path(paths29$derived, "TCGA_AATMS_29gene_scores.RData"),
  score_tsv = file.path(paths29$results, "TCGA_AATMS_29gene_scores.tsv"),
  survival_context_tsv = file.path(paths29$derived, "TCGA_29gene_survival_modeling_dataset.tsv"),
  expression_provenance_rdata = file.path(source_project_root, "data", "processed", "rebuild",
    "expression_tmm_logcpm_20260626.RData"),
  clinical_csv = file.path(source_project_root, "data", "processed", "rebuild",
    "clinical_primary_expression_matched_20260626.csv"),
  estimate_scores_tsv = file.path(workspace_root, "paper_inputs_enriched", "estimate_scores.tsv"),
  deconvolution_scores_tsv = file.path(workspace_root, "paper_inputs_enriched", "deconvolution_scores.tsv"),
  deconvolution_status_tsv = file.path(workspace_root, "paper_inputs_enriched", "deconvolution_method_status.tsv"),
  marker_method_script = file.path(workspace_root, marker_method_source),
  deconv_method_script = file.path(workspace_root, deconv_method_source),
  locked_panel = panel_file
)
missing_inputs <- names(input_paths)[!file.exists(input_paths)]
if (length(missing_inputs)) {
  stop("Missing locked inputs: ", paste(paste0(missing_inputs, "=", input_paths[missing_inputs]),
    collapse = "; "))
}

log_line29("START=", Sys.time())
log_line29("SCRIPT=", script_rel)
log_line29("BOUNDARY=no_expression_normalization_no_clinical_rebuild_no_deconvolution_recalculation")

# Load the already-generated 29-gene score object. The contained symbol matrix
# is reused; this script does not rebuild TMM/logCPM expression.
score_env <- new.env(parent = emptyenv())
loaded_objects <- load(input_paths[["score_rdata"]], envir = score_env)
required_score_objects <- c("score_table", "expr_symbol", "genes29")
missing_score_objects <- setdiff(required_score_objects, loaded_objects)
if (length(missing_score_objects)) {
  stop("29-gene score RData missing objects: ", paste(missing_score_objects, collapse = ", "))
}
score_table <- score_env$score_table
expr_symbol <- score_env$expr_symbol
genes29_from_score <- as.character(score_env$genes29)

require_columns29(score_table,
  c("matrix_col_id", "case_id_12", "AATMS_ssGSEA", "primary_gene_set", "primary_gene_count"),
  "score_table")
if (!is.matrix(expr_symbol) || !is.numeric(expr_symbol)) stop("expr_symbol must be a numeric matrix")
if (!identical(genes29_from_score, genes29)) stop("29-gene order differs between score RData and locked panel")
if (nrow(score_table) != 406L) stop("Authoritative score table must contain exactly 406 samples")
if (anyDuplicated(score_table$matrix_col_id)) stop("Duplicated matrix_col_id in authoritative score table")
if (anyDuplicated(score_table$case_id_12)) stop("Duplicated case_id_12 in authoritative score table")
if (any(score_table$primary_gene_count != 29L, na.rm = TRUE) ||
    any(score_table$primary_gene_set != "AATMS_29_RULE_CORRECTED", na.rm = TRUE)) {
  stop("Authoritative score table is not the locked 29-gene score table")
}
if (any(!is.finite(score_table$AATMS_ssGSEA))) stop("Non-finite 29-gene AATMS score")

authority_ids <- as.character(score_table$matrix_col_id)
authority_cases <- as.character(score_table$case_id_12)
score_table <- score_table[match(authority_ids, score_table$matrix_col_id), , drop = FALSE]
assert_exact_ids29("expr_symbol columns", colnames(expr_symbol), authority_ids)
if (anyDuplicated(colnames(expr_symbol))) stop("Duplicated expression matrix columns")
expr_symbol <- expr_symbol[, match(authority_ids, colnames(expr_symbol)), drop = FALSE]

score_tsv <- read_tsv_locked29(input_paths[["score_tsv"]])
require_columns29(score_tsv, c("matrix_col_id", "case_id_12", "AATMS_ssGSEA", "primary_gene_count"),
  "TCGA_AATMS_29gene_scores.tsv")
assert_exact_ids29("score TSV", score_tsv$matrix_col_id, authority_ids)
if (anyDuplicated(score_tsv$matrix_col_id)) stop("Duplicated matrix_col_id in score TSV")
score_tsv <- score_tsv[match(authority_ids, score_tsv$matrix_col_id), , drop = FALSE]
if (!identical(as.character(score_tsv$case_id_12), authority_cases)) stop("Score TSV case mapping mismatch")
score_tsv_diff <- assert_numeric_match29(score_tsv$AATMS_ssGSEA, score_table$AATMS_ssGSEA,
  "Score TSV versus score RData")

# ID audit rows are accumulated only after hard assertions pass.
id_audit_rows <- list()
add_id_audit29 <- function(dataset, comparison_scope, raw_rows, raw_ids, filtered_rows,
                           filtered_ids, pseudo_rows = 0L, duplicate_key_rows = 0L,
                           value_check = "not_applicable", max_abs_difference = NA_real_,
                           note = "") {
  raw_ids <- as.character(raw_ids)
  filtered_ids <- as.character(filtered_ids)
  raw_ids <- raw_ids[!is.na(raw_ids) & nzchar(trimws(raw_ids))]
  filtered_ids <- filtered_ids[!is.na(filtered_ids) & nzchar(trimws(filtered_ids))]
  missing_ids <- setdiff(authority_ids, unique(filtered_ids))
  extra_ids <- setdiff(unique(filtered_ids), authority_ids)
  pass <- if (comparison_scope == "exact_406_matrix_col_id") {
    !length(missing_ids) && !length(extra_ids)
  } else {
    !length(extra_ids)
  }
  id_audit_rows[[length(id_audit_rows) + 1L]] <<- data.frame(
    dataset = dataset,
    comparison_scope = comparison_scope,
    raw_rows = as.integer(raw_rows),
    raw_unique_ids = length(unique(raw_ids)),
    pseudo_gene_symbol_rows = as.integer(pseudo_rows),
    filtered_rows = as.integer(filtered_rows),
    filtered_unique_ids = length(unique(filtered_ids)),
    duplicate_key_rows = as.integer(duplicate_key_rows),
    missing_authority_ids_n = length(missing_ids),
    extra_non_authority_ids_n = length(extra_ids),
    missing_authority_ids = collapse_unique29(missing_ids),
    extra_non_authority_ids = collapse_unique29(extra_ids),
    value_check = value_check,
    max_abs_difference = max_abs_difference,
    status = if (pass) "PASS" else "FAIL",
    note = note,
    stringsAsFactors = FALSE
  )
  invisible(pass)
}

add_id_audit29("authoritative_29gene_score_RData", "exact_406_matrix_col_id",
  nrow(score_table), score_table$matrix_col_id, nrow(score_table), score_table$matrix_col_id,
  duplicate_key_rows = sum(duplicated(score_table$matrix_col_id)),
  value_check = "authoritative_reference", note = "Defines the locked 406 matrix_col_id values")
add_id_audit29("authoritative_29gene_score_TSV", "exact_406_matrix_col_id",
  nrow(score_tsv), score_tsv$matrix_col_id, nrow(score_tsv), score_tsv$matrix_col_id,
  duplicate_key_rows = sum(duplicated(score_tsv$matrix_col_id)),
  value_check = "score_RData_match", max_abs_difference = score_tsv_diff)
add_id_audit29("reused_expr_symbol_columns", "exact_406_matrix_col_id",
  ncol(expr_symbol), colnames(expr_symbol), ncol(expr_symbol), colnames(expr_symbol),
  duplicate_key_rows = sum(duplicated(colnames(expr_symbol))),
  note = "Loaded from the completed 29-gene score RData; TMM/logCPM was not recalculated")

# ---------------------------------------------------------------------------
# Locked marker-panel analysis from enriched/01.
# ---------------------------------------------------------------------------
marker_sets <- list(
  basal_squamous_markers = c("KRT5", "KRT6A", "KRT6B", "KRT14", "CD44", "TP63", "EGFR"),
  luminal_markers = c("KRT20", "PPARG", "GATA3", "FOXA1", "UPK1A", "UPK2", "UPK3A", "ERBB2"),
  stroma_CAF_markers = c("COL1A1", "COL1A2", "ACTA2", "FAP", "PDGFRB", "VIM", "TAGLN"),
  EMT_markers = c("VIM", "SNAI1", "SNAI2", "ZEB1", "ZEB2", "TWIST1", "CDH2"),
  antigen_presentation_markers = c("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "NLRC5", "HLA-DRA"),
  inflammatory_pathway_markers = c("CXCL9", "CXCL10", "CCL5", "IL6", "TNF", "IFNG", "NFKB1", "STAT1")
)

expr_universe <- rownames(expr_symbol)
aatms_406 <- as.numeric(score_table$AATMS_ssGSEA)

marker_score_rows <- lapply(names(marker_sets), function(set_name) {
  genes <- intersect(toupper(marker_sets[[set_name]]), expr_universe)
  marker_score <- mean_z_set_score29(expr_symbol, genes)
  cor_out <- safe_cor29(aatms_406, marker_score, method = "spearman")
  data.frame(
    analysis_date = run_date29,
    primary_gene_set = "AATMS_29_RULE_CORRECTED",
    primary_gene_count = 29L,
    feature_type = "predefined_marker_set_score",
    marker_set = set_name,
    gene_symbol = "",
    available_genes = length(genes),
    requested_genes = length(marker_sets[[set_name]]),
    available_gene_symbols = collapse_unique29(genes),
    test = "Spearman correlation",
    n = unname(cor_out["n"]),
    spearman_rho = unname(cor_out["estimate"]),
    p_value = unname(cor_out["p_value"]),
    marker_set_score_constructed_from_locked_expression = TRUE,
    expression_normalization_recomputed = FALSE,
    source_script = script_rel,
    method_source_script = marker_method_source,
    boundary = "exploratory_marker_panel_not_consensus_subtype_classifier",
    stringsAsFactors = FALSE
  )
})

individual_marker_rows <- lapply(names(marker_sets), function(set_name) {
  genes <- unique(toupper(marker_sets[[set_name]]))
  do.call(rbind, lapply(genes, function(g) {
    if (!g %in% rownames(expr_symbol)) {
      return(data.frame(
        analysis_date = run_date29,
        primary_gene_set = "AATMS_29_RULE_CORRECTED",
        primary_gene_count = 29L,
        feature_type = "individual_marker_gene",
        marker_set = set_name,
        gene_symbol = g,
        available_genes = 0L,
        requested_genes = 1L,
        available_gene_symbols = "",
        test = "not_run_gene_not_detected",
        n = NA_integer_,
        spearman_rho = NA_real_,
        p_value = NA_real_,
        marker_set_score_constructed_from_locked_expression = FALSE,
        expression_normalization_recomputed = FALSE,
        source_script = script_rel,
        method_source_script = marker_method_source,
        boundary = "exploratory_marker_panel_not_consensus_subtype_classifier",
        stringsAsFactors = FALSE
      ))
    }
    cor_out <- safe_cor29(aatms_406, expr_symbol[g, ], method = "spearman")
    data.frame(
      analysis_date = run_date29,
      primary_gene_set = "AATMS_29_RULE_CORRECTED",
      primary_gene_count = 29L,
      feature_type = "individual_marker_gene",
      marker_set = set_name,
      gene_symbol = g,
      available_genes = 1L,
      requested_genes = 1L,
      available_gene_symbols = g,
      test = "Spearman correlation",
      n = unname(cor_out["n"]),
      spearman_rho = unname(cor_out["estimate"]),
      p_value = unname(cor_out["p_value"]),
      marker_set_score_constructed_from_locked_expression = FALSE,
      expression_normalization_recomputed = FALSE,
      source_script = script_rel,
      method_source_script = marker_method_source,
      boundary = "exploratory_marker_panel_not_consensus_subtype_classifier",
      stringsAsFactors = FALSE
    )
  }))
})

marker_cor <- rbind(do.call(rbind, marker_score_rows), do.call(rbind, individual_marker_rows))
marker_cor$FDR_BH <- stats::p.adjust(marker_cor$p_value, method = "BH")
marker_cor$direction <- ifelse(marker_cor$spearman_rho > 0, "positive", "negative")
marker_cor <- marker_cor[order(marker_cor$feature_type, marker_cor$FDR_BH,
  -abs(marker_cor$spearman_rho)), , drop = FALSE]
if (nrow(marker_cor) != 51L) stop("Locked marker output must contain 51 rows")

# ---------------------------------------------------------------------------
# Locked clinical association tests and subtype-availability logic.
# ---------------------------------------------------------------------------
surv_data <- read_tsv_locked29(input_paths[["survival_context_tsv"]])
require_columns29(surv_data,
  c("matrix_col_id", "case_id_12", "AATMS_ssGSEA", "age_at_index", "gender",
    "ajcc_pathologic_stage", "tumor_grade"),
  "TCGA_29gene_survival_modeling_dataset.tsv")
if (nrow(surv_data) != 402L) stop("Locked survival/context dataset must contain 402 eligible samples")
if (anyDuplicated(surv_data$matrix_col_id)) stop("Duplicated matrix_col_id in survival/context dataset")
surv_extra <- setdiff(surv_data$matrix_col_id, authority_ids)
surv_missing <- setdiff(authority_ids, surv_data$matrix_col_id)
if (length(surv_extra) || length(surv_missing) != 4L) {
  stop("Unexpected survival/context cohort flow: missing=", length(surv_missing),
    ", extra=", length(surv_extra))
}
surv_score_ref <- score_table$AATMS_ssGSEA[match(surv_data$matrix_col_id, authority_ids)]
surv_score_diff <- assert_numeric_match29(surv_data$AATMS_ssGSEA, surv_score_ref,
  "Survival/context AATMS versus authoritative 29-gene score")
add_id_audit29("survival_context_eligible_dataset", "expected_402_subset_of_406",
  nrow(surv_data), surv_data$matrix_col_id, nrow(surv_data), surv_data$matrix_col_id,
  duplicate_key_rows = sum(duplicated(surv_data$matrix_col_id)),
  value_check = "authoritative_29gene_score_match", max_abs_difference = surv_score_diff,
  note = "Four non-eligible survival records are absent by the previously locked cohort flow")

surv_data$ajcc_pathologic_stage_0I_merged <- factor(
  stage_major29(surv_data$ajcc_pathologic_stage),
  levels = c("Stage 0/I", "Stage II", "Stage III", "Stage IV")
)
surv_data$gender <- factor(surv_data$gender)

clinical_rows <- list()
add_clinical29 <- function(variable, test, n, statistic, p_value, details, method_note) {
  clinical_rows[[length(clinical_rows) + 1L]] <<- data.frame(
    analysis_date = run_date29,
    primary_gene_set = "AATMS_29_RULE_CORRECTED",
    primary_gene_count = 29L,
    variable = variable,
    test = test,
    n = as.numeric(n),
    statistic = as.numeric(statistic),
    p_value = as.numeric(p_value),
    details = details,
    method_note = method_note,
    clinical_values_recomputed = FALSE,
    source_dataset = rel_path29(input_paths[["survival_context_tsv"]]),
    source_script = script_rel,
    method_source_script = marker_method_source,
    stringsAsFactors = FALSE
  )
}

age_cor <- safe_cor29(surv_data$AATMS_ssGSEA, surv_data$age_at_index, method = "spearman")
add_clinical29("age_at_index", "Spearman correlation", age_cor["n"],
  age_cor["estimate"], age_cor["p_value"], "AATMS_ssGSEA vs age_at_index", "continuous age")

for (v in c("gender", "ajcc_pathologic_stage_0I_merged", "tumor_grade")) {
  df <- surv_data[!is.na(surv_data[[v]]) & is.finite(surv_data$AATMS_ssGSEA), , drop = FALSE]
  levels_present <- unique(as.character(df[[v]]))
  if (length(levels_present) < 2L) {
    add_clinical29(v, "not_run", nrow(df), NA_real_, NA_real_,
      paste(levels_present, collapse = ";"), "fewer_than_2_levels")
  } else if (length(levels_present) == 2L) {
    wt <- suppressWarnings(stats::wilcox.test(AATMS_ssGSEA ~ as.factor(df[[v]]),
      data = df, exact = FALSE))
    med <- tapply(df$AATMS_ssGSEA, df[[v]], stats::median, na.rm = TRUE)
    add_clinical29(v, "Wilcoxon rank-sum", nrow(df), unname(wt$statistic), wt$p.value,
      paste(names(med), round(med, 4), sep = "=", collapse = ";"),
      "two-level categorical variable")
  } else {
    kt <- suppressWarnings(stats::kruskal.test(AATMS_ssGSEA ~ as.factor(df[[v]]), data = df))
    med <- tapply(df$AATMS_ssGSEA, df[[v]], stats::median, na.rm = TRUE)
    add_clinical29(v, "Kruskal-Wallis", nrow(df), unname(kt$statistic), kt$p.value,
      paste(names(med), round(med, 4), sep = "=", collapse = ";"),
      "multi-level categorical variable")
  }
}
clinical_assoc <- do.call(rbind, clinical_rows)
clinical_assoc$FDR_BH <- stats::p.adjust(clinical_assoc$p_value, method = "BH")
if (nrow(clinical_assoc) != 4L) stop("Locked clinical output must contain four tests")

subtype_cols <- grep("subtype|consensus|basal|luminal", names(surv_data),
  ignore.case = TRUE, value = TRUE)
subtype_status <- data.frame(
  analysis_date = run_date29,
  primary_gene_set = "AATMS_29_RULE_CORRECTED",
  primary_gene_count = 29L,
  subtype_variable = ifelse(length(subtype_cols) == 0L, "none_detected",
    paste(subtype_cols, collapse = ";")),
  test = "not_run_consensus_MIBC_subtype_field_absent",
  n = NA_integer_,
  p_value = NA_real_,
  status = "no_consensus_subtype_classifier_or_annotated_subtype_field_in_local_TCGA_table",
  alternative_completed = "predefined_marker_set_correlations_written_to_TCGA_AATMS_29gene_marker_correlations.tsv",
  source_script = script_rel,
  method_source_script = marker_method_source,
  stringsAsFactors = FALSE
)

# ---------------------------------------------------------------------------
# Reuse locked ESTIMATE/quanTIseq target scores; explicitly remove pseudo ID.
# ---------------------------------------------------------------------------
estimate_raw <- read_tsv_locked29(input_paths[["estimate_scores_tsv"]])
deconv_raw <- read_tsv_locked29(input_paths[["deconvolution_scores_tsv"]])
deconv_status_in <- read_tsv_locked29(input_paths[["deconvolution_status_tsv"]])
require_columns29(estimate_raw,
  c("matrix_col_id", "case_id_12", "stroma score", "immune score", "estimate score", "tumor purity"),
  "estimate_scores.tsv")
require_columns29(deconv_raw,
  c("method", "matrix_col_id", "case_id_12", "cell_type_or_score", "score"),
  "deconvolution_scores.tsv")
require_columns29(deconv_status_in, c("method", "status", "error", "package", "expression_input"),
  "deconvolution_method_status.tsv")

estimate_raw$matrix_col_id <- trimws(as.character(estimate_raw$matrix_col_id))
deconv_raw$matrix_col_id <- trimws(as.character(deconv_raw$matrix_col_id))
deconv_raw$method <- tolower(trimws(as.character(deconv_raw$method)))
deconv_raw$cell_type_or_score <- as.character(deconv_raw$cell_type_or_score)

# The historical pseudo ID is filtered from both inputs before any merge/model.
estimate_pseudo <- !is.na(estimate_raw$matrix_col_id) &
  tolower(estimate_raw$matrix_col_id) == "gene_symbol"
deconv_pseudo <- !is.na(deconv_raw$matrix_col_id) &
  tolower(deconv_raw$matrix_col_id) == "gene_symbol"
estimate_clean <- estimate_raw[!estimate_pseudo, , drop = FALSE]
deconv_clean <- deconv_raw[!deconv_pseudo, , drop = FALSE]
if (any(tolower(estimate_clean$matrix_col_id) == "gene_symbol", na.rm = TRUE) ||
    any(tolower(deconv_clean$matrix_col_id) == "gene_symbol", na.rm = TRUE)) {
  stop("Pseudo ID gene_symbol remains after filtering")
}
if (anyNA(estimate_clean$matrix_col_id) || any(!nzchar(estimate_clean$matrix_col_id))) {
  stop("Blank/missing IDs in cleaned estimate_scores.tsv")
}
if (anyNA(deconv_clean$matrix_col_id) || any(!nzchar(deconv_clean$matrix_col_id))) {
  stop("Blank/missing IDs in cleaned deconvolution_scores.tsv")
}
if (anyDuplicated(estimate_clean$matrix_col_id)) stop("Duplicated IDs in cleaned estimate_scores.tsv")
deconv_key <- paste(deconv_clean$method, deconv_clean$matrix_col_id,
  deconv_clean$cell_type_or_score, sep = "\r")
if (anyDuplicated(deconv_key)) stop("Duplicated method/ID/target key in deconvolution_scores.tsv")

assert_exact_ids29("cleaned estimate_scores.tsv", estimate_clean$matrix_col_id, authority_ids)
assert_exact_ids29("cleaned deconvolution_scores.tsv", deconv_clean$matrix_col_id, authority_ids)
if (length(setdiff(unique(deconv_clean$method), c("estimate", "quantiseq"))) ||
    !setequal(unique(deconv_clean$method), c("estimate", "quantiseq"))) {
  stop("Locked deconvolution target file must contain only completed estimate and quantiseq rows")
}

expected_targets <- list(
  estimate = c("stroma score", "immune score", "estimate score", "tumor purity"),
  quantiseq = c("B.cells", "Dendritic.cells", "Macrophages.M1", "Macrophages.M2",
    "Monocytes", "Neutrophils", "NK.cells", "Other", "T.cells.CD4", "T.cells.CD8", "Tregs")
)
for (m in names(expected_targets)) {
  observed <- unique(deconv_clean$cell_type_or_score[deconv_clean$method == m])
  if (!setequal(observed, expected_targets[[m]])) {
    stop("Target-score drift for ", m, ": observed=", paste(observed, collapse = ";"))
  }
}

add_id_audit29("estimate_scores_raw_then_pseudo_filtered", "exact_406_matrix_col_id",
  nrow(estimate_raw), estimate_raw$matrix_col_id, nrow(estimate_clean), estimate_clean$matrix_col_id,
  pseudo_rows = sum(estimate_pseudo), duplicate_key_rows = sum(duplicated(estimate_clean$matrix_col_id)),
  note = "Pseudo ID gene_symbol explicitly removed before use; missing=0 and extra=0 required")
add_id_audit29("deconvolution_scores_raw_then_pseudo_filtered", "exact_406_matrix_col_id",
  nrow(deconv_raw), deconv_raw$matrix_col_id, nrow(deconv_clean), deconv_clean$matrix_col_id,
  pseudo_rows = sum(deconv_pseudo), duplicate_key_rows = sum(duplicated(deconv_key)),
  note = "Pseudo ID gene_symbol explicitly removed before use; unique cleaned IDs must equal all 406 authority IDs")

# Every retained target must independently cover all 406 authoritative IDs.
for (m in names(expected_targets)) {
  for (target in expected_targets[[m]]) {
    z <- deconv_clean[deconv_clean$method == m &
      deconv_clean$cell_type_or_score == target, , drop = FALSE]
    assert_exact_ids29(paste(m, target), z$matrix_col_id, authority_ids)
    if (nrow(z) != 406L || anyDuplicated(z$matrix_col_id)) {
      stop("Each locked target must contain one row per authoritative sample: ", m, " / ", target)
    }
    add_id_audit29(paste0(m, "__", make.names(target)), "exact_406_matrix_col_id",
      nrow(z), z$matrix_col_id, nrow(z), z$matrix_col_id,
      duplicate_key_rows = sum(duplicated(z$matrix_col_id)),
      note = "Per-target exact coverage check")
  }
}

# Recreate only the wide layout used by the historical model; score values are
# read from the locked target-score file and are not recalculated.
wide_input <- deconv_clean[, c("matrix_col_id", "case_id_12", "method",
  "cell_type_or_score", "score"), drop = FALSE]
wide_input$score <- suppressWarnings(as.numeric(wide_input$score))
if (any(!is.finite(wide_input$score))) stop("Non-finite locked deconvolution/ESTIMATE target score")
wide_input$score_name <- make.names(paste(wide_input$method,
  wide_input$cell_type_or_score, sep = "__"))
wide_scores <- reshape(
  wide_input[, c("matrix_col_id", "case_id_12", "score_name", "score")],
  idvar = c("matrix_col_id", "case_id_12"), timevar = "score_name", direction = "wide")
names(wide_scores) <- gsub("^score\\.", "", names(wide_scores))

expected_score_cols <- make.names(c(
  paste("estimate", expected_targets$estimate, sep = "__"),
  paste("quantiseq", expected_targets$quantiseq, sep = "__")
))
missing_score_cols <- setdiff(expected_score_cols, names(wide_scores))
extra_score_cols <- setdiff(names(wide_scores), c("matrix_col_id", "case_id_12", expected_score_cols))
if (length(missing_score_cols) || length(extra_score_cols)) {
  stop("Wide target schema mismatch: missing=", paste(missing_score_cols, collapse = ";"),
    "; extra=", paste(extra_score_cols, collapse = ";"))
}
assert_exact_ids29("wide ESTIMATE/quanTIseq target table", wide_scores$matrix_col_id, authority_ids)
if (anyDuplicated(wide_scores$matrix_col_id)) stop("Duplicated ID in wide target-score table")
wide_scores <- wide_scores[match(authority_ids, wide_scores$matrix_col_id),
  c("matrix_col_id", "case_id_12", expected_score_cols), drop = FALSE]
if (!identical(as.character(wide_scores$case_id_12), authority_cases)) {
  stop("Deconvolution/ESTIMATE case_id_12 mapping differs from authoritative score table")
}

# The standalone estimate table is separately filtered/audited and must agree
# numerically with the estimate rows in deconvolution_scores.tsv.
estimate_clean <- estimate_clean[match(authority_ids, estimate_clean$matrix_col_id), , drop = FALSE]
if (!identical(as.character(estimate_clean$case_id_12), authority_cases)) {
  stop("estimate_scores.tsv case mapping differs from authoritative score table")
}
for (target in expected_targets$estimate) {
  model_col <- make.names(paste("estimate", target, sep = "__"))
  d <- assert_numeric_match29(estimate_clean[[target]], wide_scores[[model_col]],
    paste0("Standalone estimate versus deconvolution-long: ", target))
  idx <- which(vapply(id_audit_rows, function(x) identical(x$dataset, model_col), logical(1)))
  if (length(idx) == 1L) {
    id_audit_rows[[idx]]$value_check <- "standalone_estimate_table_match"
    id_audit_rows[[idx]]$max_abs_difference <- d
  }
}

# ---------------------------------------------------------------------------
# Refit the exact historical clinical-adjusted association model using the
# 29-gene AATMS score. Clinical and target-score values remain locked inputs.
# ---------------------------------------------------------------------------
clinical <- utils::read.csv(input_paths[["clinical_csv"]], check.names = FALSE,
  stringsAsFactors = FALSE, fileEncoding = "UTF-8", na.strings = c("", "NA"))
require_columns29(clinical,
  c("case_id_12", "sample_id", "age_at_index", "gender", "ajcc_pathologic_stage"),
  "clinical_primary_expression_matched_20260626.csv")
if (nrow(clinical) != 406L || anyDuplicated(clinical$case_id_12) || anyDuplicated(clinical$sample_id)) {
  stop("Locked clinical table must contain 406 unique cases/samples")
}
assert_exact_ids29("locked clinical sample_id", clinical$sample_id, authority_ids)
if (!setequal(as.character(clinical$case_id_12), authority_cases)) stop("Clinical case IDs mismatch")
add_id_audit29("locked_clinical_table", "exact_406_matrix_col_id",
  nrow(clinical), clinical$sample_id, nrow(clinical), clinical$sample_id,
  duplicate_key_rows = sum(duplicated(clinical$sample_id)),
  note = "Clinical values reused; stage grouping and age-decade covariates follow enriched/04")

clinical$stage_0I <- factor(stage_major29(clinical$ajcc_pathologic_stage),
  levels = c("Stage 0/I", "Stage II", "Stage III", "Stage IV"))
clinical$age_at_index_decade <- as.numeric(clinical$age_at_index) / 10
clinical$gender <- factor(clinical$gender)

sample_map <- score_table[, c("matrix_col_id", "case_id_12", "AATMS_ssGSEA"), drop = FALSE]
sample_map$AATMS_z <- safe_scale29(sample_map$AATMS_ssGSEA)
model_df <- merge(sample_map,
  clinical[, c("case_id_12", "age_at_index_decade", "gender", "stage_0I")],
  by = "case_id_12", all.x = TRUE)
model_df <- merge(model_df, wide_scores, by = c("matrix_col_id", "case_id_12"), all.x = TRUE)

score_cols <- expected_score_cols
estimate_cols <- make.names(paste("estimate", expected_targets$estimate, sep = "__"))
covariates <- c(NA_character_, estimate_cols)
model_rows <- list()
for (outcome in score_cols) {
  for (covar in covariates) {
    if (!is.na(covar) && covar == outcome) next
    fit <- fit_lm_row29(model_df, outcome, if (is.na(covar)) NULL else covar)
    model_rows[[length(model_rows) + 1L]] <- data.frame(
      analysis_date = run_date29,
      primary_gene_set = "AATMS_29_RULE_CORRECTED",
      primary_gene_count = 29L,
      outcome_score = outcome,
      model = if (is.na(covar)) {
        "score ~ AATMS_z + age + gender + stage"
      } else {
        paste0("score ~ AATMS_z + age + gender + stage + ", covar)
      },
      adjustment_added = ifelse(is.na(covar), "none", covar),
      n = unname(fit["n"]),
      beta_AATMS_z = unname(fit["beta"]),
      se = unname(fit["se"]),
      t_value = unname(fit["t"]),
      p_value = unname(fit["p"]),
      adj_r_squared = unname(fit["adj_r2"]),
      AATMS_score_updated = TRUE,
      target_score_recomputed = FALSE,
      expression_input = "TCGA-BLCA TMM log2CPM",
      source_script = script_rel,
      method_source_script = deconv_method_source,
      boundary = "bulk transcriptomic deconvolution score association only",
      stringsAsFactors = FALSE
    )
  }
}
model_table <- do.call(rbind, model_rows)
model_table$FDR_BH <- stats::p.adjust(model_table$p_value, method = "BH")
if (nrow(model_table) != 71L) stop("Locked ESTIMATE/quanTIseq model grid must contain 71 rows")

# Method-status output records reuse/failure boundaries without retrying any
# deconvolution method.
deconv_status_in$method <- tolower(trimws(as.character(deconv_status_in$method)))
required_status_methods <- c("estimate", "mcp_counter", "xcell", "quantiseq")
if (!setequal(deconv_status_in$method, required_status_methods) ||
    anyDuplicated(deconv_status_in$method)) {
  stop("Historical deconvolution method-status table has drifted")
}

context_status <- data.frame(
  component = c("fixed_marker_panels", "clinical_associations", "molecular_subtype",
    required_status_methods),
  source_status = c("completed", "completed",
    "no_consensus_subtype_classifier_or_annotated_subtype_field_in_local_TCGA_table",
    deconv_status_in$status[match(required_status_methods, deconv_status_in$method)]),
  reanalysis_status = c("refit_with_29gene_AATMS", "refit_with_29gene_AATMS",
    "not_run_same_locked_absence_boundary",
    ifelse(required_status_methods %in% c("estimate", "quantiseq"),
      "reused_target_scores_and_refit_with_29gene_AATMS", "not_retried_no_locked_scores")),
  target_score_rows_after_filter = c(NA_integer_, NA_integer_, NA_integer_,
    vapply(required_status_methods, function(m) sum(deconv_clean$method == m), integer(1))),
  pseudo_gene_symbol_rows_removed = c(NA_integer_, NA_integer_, NA_integer_,
    vapply(required_status_methods, function(m) sum(deconv_pseudo & deconv_raw$method == m), integer(1))),
  target_scores_recomputed = FALSE,
  AATMS_association_refit = c(TRUE, TRUE, FALSE,
    required_status_methods %in% c("estimate", "quantiseq")),
  original_error = c("", "", "",
    ifelse(is.na(deconv_status_in$error[match(required_status_methods, deconv_status_in$method)]), "",
      deconv_status_in$error[match(required_status_methods, deconv_status_in$method)])),
  method_source_script = c(marker_method_source, marker_method_source, marker_method_source,
    rep(deconv_method_source, length(required_status_methods))),
  source_script = script_rel,
  note = c(
    "Fixed sets and mean gene-wise z-score construction reused; expression normalization not rerun",
    "Spearman/Wilcoxon/Kruskal-Wallis choices and BH scope reused",
    "Marker correlations remain an exploratory alternative, not a consensus classifier",
    "Locked ESTIMATE scores reused; historical pseudo ID removed before model fitting",
    "Historical failure retained; method was not rerun or substituted",
    "Historical failure retained; method was not rerun or substituted",
    "Locked quanTIseq scores reused without recalculation"
  ),
  stringsAsFactors = FALSE
)
if (nrow(context_status) != 7L) stop("Method-status contract must contain seven rows")

# Input manifest: hashes are provenance metadata only and do not affect models.
input_info <- file.info(input_paths)
input_manifest <- data.frame(
  input_role = names(input_paths),
  path = vapply(input_paths, rel_path29, character(1)),
  bytes = as.numeric(input_info$size),
  modified_time = format(input_info$mtime, "%Y-%m-%dT%H:%M:%S%z"),
  md5 = unname(as.character(tools::md5sum(input_paths))),
  loaded_for_analysis = names(input_paths) %in% c("score_rdata", "score_tsv",
    "survival_context_tsv", "clinical_csv", "estimate_scores_tsv",
    "deconvolution_scores_tsv", "deconvolution_status_tsv"),
  note = c(
    "Contains authoritative 29-gene score and reused expr_symbol matrix",
    "Human-readable authoritative 29-gene score table",
    "Locked 402-sample clinical/survival context table",
    "Expression provenance only; not loaded or recalculated in this script",
    "Locked 406-case clinical table",
    "Locked ESTIMATE wide targets; pseudo ID filtered",
    "Locked ESTIMATE/quanTIseq long targets; pseudo ID filtered",
    "Historical completed/failed method states; no method rerun",
    "Locked marker/clinical/subtype method definition",
    "Locked association-model definition",
    "Rule-corrected 29-gene panel"
  ),
  stringsAsFactors = FALSE
)

id_audit <- do.call(rbind, id_audit_rows)
exact_rows <- id_audit$comparison_scope == "exact_406_matrix_col_id"
if (any(id_audit$status[exact_rows] != "PASS") ||
    any(id_audit$missing_authority_ids_n[exact_rows] != 0L) ||
    any(id_audit$extra_non_authority_ids_n[exact_rows] != 0L)) {
  stop("Final exact-406 ID audit failed")
}

output_files <- c(
  marker = file.path(paths29$results, "TCGA_AATMS_29gene_marker_correlations.tsv"),
  clinical = file.path(paths29$results, "TCGA_AATMS_29gene_clinical_associations.tsv"),
  subtype = file.path(paths29$results, "TCGA_AATMS_29gene_molecular_subtype_status.tsv"),
  deconv_models = file.path(paths29$results, "TCGA_AATMS_29gene_ESTIMATE_quanTIseq_associations.tsv"),
  method_status = file.path(paths29$results, "TCGA_AATMS_29gene_context_deconv_method_status.tsv"),
  input_manifest = file.path(paths29$audit, "TCGA_AATMS_29gene_context_deconv_input_manifest.tsv"),
  id_audit = file.path(paths29$audit, "TCGA_AATMS_29gene_context_deconv_ID_audit.tsv"),
  output_contract = file.path(paths29$audit, "TCGA_AATMS_29gene_context_deconv_output_contract.tsv"),
  method_record = file.path(paths29$docs, "TCGA_AATMS_29gene_context_deconv_method_record.md"),
  session_info = file.path(paths29$logs, "sessionInfo_10_tcga_context_deconv_29gene.txt")
)

output_contract <- data.frame(
  artifact = names(output_files),
  path = vapply(output_files, rel_path29, character(1)),
  expected_rows_or_rule = c("51", "4", "1", "71", "7", nrow(input_manifest),
    nrow(id_audit), "10", "nonempty_markdown", "nonempty_sessionInfo"),
  observed_rows_before_write = c(nrow(marker_cor), nrow(clinical_assoc), nrow(subtype_status),
    nrow(model_table), nrow(context_status), nrow(input_manifest), nrow(id_audit), 10L,
    NA_integer_, NA_integer_),
  key_columns_or_content = c(
    "feature_type;marker_set;gene_symbol;n;spearman_rho;p_value;FDR_BH",
    "variable;test;n;statistic;p_value;FDR_BH",
    "subtype_variable;test;status;alternative_completed",
    "outcome_score;model;adjustment_added;n;beta_AATMS_z;se;t_value;p_value;adj_r_squared;FDR_BH",
    "component;source_status;reanalysis_status;target_scores_recomputed;AATMS_association_refit",
    "input_role;path;bytes;modified_time;md5",
    "dataset;comparison_scope;pseudo_gene_symbol_rows;missing_authority_ids_n;extra_non_authority_ids_n;status",
    "artifact;path;expected_rows_or_rule;validation_status",
    "method locks;ID filtering;model formulas;evidence boundary",
    "sessionInfo()"
  ),
  validation_status = "PASS_PREWRITE",
  source_script = script_rel,
  stringsAsFactors = FALSE
)

# Write outputs only after all hard checks pass.
write_tsv29(marker_cor, output_files[["marker"]])
write_tsv29(clinical_assoc, output_files[["clinical"]])
write_tsv29(subtype_status, output_files[["subtype"]])
write_tsv29(model_table, output_files[["deconv_models"]])
write_tsv29(context_status, output_files[["method_status"]])
write_tsv29(input_manifest, output_files[["input_manifest"]])
write_tsv29(id_audit, output_files[["id_audit"]])
write_tsv29(output_contract, output_files[["output_contract"]])

method_record <- c(
  "# TCGA 29-gene context and deconvolution association method record",
  "",
  paste0("Run date lock: `", run_date29, "`."),
  "",
  "## Reused inputs and methods",
  "",
  "- The predefined 29-gene AATMS ssGSEA score was loaded from the completed script 02 output.",
  "- TMM/log2CPM expression normalization, clinical values, ESTIMATE scores, and quanTIseq scores were not recalculated.",
  paste0("- Marker sets, marker-score construction, clinical tests, and subtype-availability logic follow `", marker_method_source, "`."),
  paste0("- Association models follow `", deconv_method_source, "`: `score ~ AATMS_z + age_at_index_decade + gender + stage_0I`, with each other ESTIMATE score added one at a time."),
  "- Marker correlations use Spearman correlation. Clinical tests remain Spearman, Wilcoxon rank-sum, or Kruskal-Wallis according to the pre-existing variable structure.",
  "- Benjamini-Hochberg correction scopes remain the combined marker table, the four clinical tests, and the complete 71-row ESTIMATE/quanTIseq model table, respectively.",
  "",
  "## ID correction and hard validation",
  "",
  paste0("- `estimate_scores.tsv`: removed `", sum(estimate_pseudo), "` pseudo-ID row(s) labelled `gene_symbol`."),
  paste0("- `deconvolution_scores.tsv`: removed `", sum(deconv_pseudo), "` pseudo-ID row(s) labelled `gene_symbol`."),
  "- After filtering, both reused target-score inputs have exactly the authoritative 406 unique `matrix_col_id` values; missing IDs = 0 and extra IDs = 0.",
  "- Every retained ESTIMATE and quanTIseq target independently contains one value for each of the 406 authoritative IDs.",
  "- The standalone ESTIMATE table agrees numerically with the ESTIMATE rows in the long deconvolution table.",
  "",
  "## Interpretation boundary",
  "",
  "Marker panels are exploratory and do not replace a validated consensus MIBC subtype classifier. Bulk-transcriptomic ESTIMATE and quanTIseq associations do not prove histologic cell abundance, tumor purity, or causal immune mechanisms. Failed historical MCP-counter and xCell runs were not retried or replaced."
)
writeLines(method_record, output_files[["method_record"]], useBytes = TRUE)
writeLines(capture.output(sessionInfo()), output_files[["session_info"]], useBytes = TRUE)

log_line29("PSEUDO_ESTIMATE_REMOVED=", sum(estimate_pseudo))
log_line29("PSEUDO_DECONV_REMOVED=", sum(deconv_pseudo))
log_line29("CLEAN_ESTIMATE_IDS=", length(unique(estimate_clean$matrix_col_id)),
  ";MISSING=0;EXTRA=0")
log_line29("CLEAN_DECONV_IDS=", length(unique(deconv_clean$matrix_col_id)),
  ";MISSING=0;EXTRA=0")
log_line29("OUTPUT_MARKER_ROWS=", nrow(marker_cor))
log_line29("OUTPUT_CLINICAL_ROWS=", nrow(clinical_assoc))
log_line29("OUTPUT_MODEL_ROWS=", nrow(model_table))
log_line29("END=", Sys.time())
cat("PASS: TCGA context/ESTIMATE/quanTIseq associations refit with locked 29-gene AATMS\n")
