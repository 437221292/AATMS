# Re-associate the locked 138 MSigDB C8 scores with the 29-gene AATMS.

get_this_script <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit) == 0L) return(NA_character_)
  normalizePath(sub("^--file=", "", hit[1]), winslash = "/", mustWork = TRUE)
}

this_script <- get_this_script()
config_path <- file.path("scripts", "00_config.R")
if (!file.exists(config_path) && !is.na(this_script)) {
  config_path <- file.path(dirname(this_script), "00_config.R")
}
if (!file.exists(config_path)) stop("Cannot locate scripts/00_config.R")
source(config_path, encoding = "UTF-8")

if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Missing R package: ggplot2")

source_score_path <- file.path(paths29$derived, "TCGA_AATMS_29gene_scores.RData")
source_c8_path <- file.path(
  source_project_root, "data", "processed", "rebuild",
  "immune_aatms_analysis_C8_strict_immune_20260627.RData"
)
source_expression_path <- file.path(
  source_project_root, "data", "processed", "rebuild",
  "expression_tmm_logcpm_20260626.RData"
)
if (!file.exists(source_score_path)) stop("Missing 29-gene score input: ", source_score_path)
if (!file.exists(source_c8_path)) stop("Missing locked strict C8 input: ", source_c8_path)

score_env <- new.env(parent = emptyenv())
c8_env <- new.env(parent = emptyenv())
load(source_score_path, envir = score_env)
load(source_c8_path, envir = c8_env)
if (!exists("score_table", envir = score_env, inherits = FALSE)) {
  stop("29-gene score RData does not contain score_table")
}
needed_c8 <- c("strict_scores", "strict_gene_sets", "strict_locked", "merged_clinical")
missing_c8 <- needed_c8[!vapply(needed_c8, exists, logical(1), envir = c8_env, inherits = FALSE)]
if (length(missing_c8)) stop("Strict C8 RData missing: ", paste(missing_c8, collapse = ", "))

score_table <- score_env$score_table
strict_scores <- c8_env$strict_scores
strict_gene_sets <- c8_env$strict_gene_sets
strict_locked <- c8_env$strict_locked
clinical_source <- c8_env$merged_clinical

required_score <- c(
  "matrix_col_id", "case_id_12", "AATMS_ssGSEA", "AATMS_mean_zscore",
  "AATMS_ssGSEA_sd", "primary_gene_set", "primary_gene_count"
)
required_meta <- c(
  "gs_name", "db_version", "gs_collection", "gs_subcollection",
  "gs_description", "gs_url", "gs_pmid", "total_genes", "detected_genes",
  "coverage_fraction"
)
required_clinical <- c(
  "case_id_12", "age_at_index_decade", "gender",
  "ajcc_pathologic_stage_0I_merged"
)
missing_score <- setdiff(required_score, names(score_table))
missing_meta <- setdiff(required_meta, names(strict_locked))
missing_clinical <- setdiff(required_clinical, names(clinical_source))
if (length(missing_score)) stop("score_table missing: ", paste(missing_score, collapse = ", "))
if (length(missing_meta)) stop("strict_locked missing: ", paste(missing_meta, collapse = ", "))
if (length(missing_clinical)) stop("clinical source missing: ", paste(missing_clinical, collapse = ", "))

if (!is.matrix(strict_scores) || !is.numeric(strict_scores) ||
    !identical(dim(strict_scores), c(138L, 406L))) {
  stop("Expected a numeric 138 x 406 locked strict_scores matrix")
}
if (is.null(rownames(strict_scores)) || is.null(colnames(strict_scores))) {
  stop("strict_scores must have signature and sample names")
}
if (length(strict_gene_sets) != 138L || is.null(names(strict_gene_sets))) {
  stop("Expected 138 named locked strict_gene_sets")
}
if (nrow(strict_locked) != 138L || anyDuplicated(strict_locked$gs_name)) {
  stop("Expected 138 unique rows in strict_locked")
}
if (!setequal(rownames(strict_scores), names(strict_gene_sets)) ||
    !setequal(rownames(strict_scores), strict_locked$gs_name)) {
  stop("Strict C8 signature identities disagree across locked objects")
}
if (nrow(score_table) != 406L || anyDuplicated(score_table$matrix_col_id) ||
    anyDuplicated(score_table$case_id_12)) {
  stop("Expected 406 unique samples and cases in the 29-gene score table")
}
if (!setequal(score_table$matrix_col_id, colnames(strict_scores))) {
  stop("29-gene score samples do not exactly match the locked strict C8 samples")
}
if (!all(score_table$primary_gene_count == 29L) ||
    !all(score_table$primary_gene_set == "AATMS_29_RULE_CORRECTED")) {
  stop("Unexpected AATMS construct identity")
}

signature_names <- rownames(strict_scores)
strict_gene_sets <- lapply(strict_gene_sets[signature_names], function(x) {
  sort(unique(toupper(as.character(x))))
})
strict_locked <- strict_locked[match(signature_names, strict_locked$gs_name), , drop = FALSE]
detected_sizes <- vapply(strict_gene_sets, length, integer(1))
if (any(detected_sizes < 10L)) {
  stop("A locked strict C8 signature has fewer than 10 detected genes")
}
locked_sizes <- as.integer(strict_locked$detected_genes)
if (anyNA(locked_sizes) || any(locked_sizes != detected_sizes)) {
  stop("strict_gene_sets sizes disagree with strict_locked$detected_genes")
}

sample_order <- score_table$matrix_col_id
strict_scores <- strict_scores[signature_names, sample_order, drop = FALSE]
immune_df <- as.data.frame(t(strict_scores), stringsAsFactors = FALSE, check.names = FALSE)
analysis_df <- data.frame(
  matrix_col_id = sample_order,
  case_id_12 = score_table$case_id_12,
  AATMS_ssGSEA = as.numeric(score_table$AATMS_ssGSEA),
  AATMS_mean_zscore = as.numeric(score_table$AATMS_mean_zscore),
  AATMS_ssGSEA_sd_all406 = safe_scale29(score_table$AATMS_ssGSEA),
  immune_df,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
if (any(!is.finite(analysis_df$AATMS_ssGSEA)) ||
    any(!is.finite(analysis_df$AATMS_ssGSEA_sd_all406))) {
  stop("29-gene AATMS contains missing or non-finite values")
}
if (max(abs(analysis_df$AATMS_ssGSEA_sd_all406 - score_table$AATMS_ssGSEA_sd)) > 1e-10) {
  stop("All-406 AATMS standardization disagrees with the score table")
}

clinical_ref <- unique(clinical_source[, required_clinical, drop = FALSE])
if (nrow(clinical_ref) != 406L || anyDuplicated(clinical_ref$case_id_12)) {
  stop("Expected 406 unique clinical-reference cases in the locked C8 RData")
}
clinical_idx <- match(analysis_df$case_id_12, clinical_ref$case_id_12)
if (anyNA(clinical_idx)) stop("Could not align all C8 cases to locked clinical covariates")
analysis_df$age_at_index_decade <- as.numeric(clinical_ref$age_at_index_decade[clinical_idx])
analysis_df$gender <- factor(clinical_ref$gender[clinical_idx])
analysis_df$ajcc_pathologic_stage_0I_merged <- factor(
  as.character(clinical_ref$ajcc_pathologic_stage_0I_merged[clinical_idx]),
  levels = c("Stage 0/I", "Stage II", "Stage III", "Stage IV")
)
clinical_complete <- stats::complete.cases(analysis_df[, c(
  "AATMS_ssGSEA_sd_all406", "age_at_index_decade", "gender",
  "ajcc_pathologic_stage_0I_merged"
)])
if (sum(clinical_complete) != 404L) {
  stop("Expected 404 complete cases for the locked C8 adjusted model")
}

aatms_median <- stats::median(analysis_df$AATMS_ssGSEA)
analysis_df$AATMS_median_group <- factor(
  ifelse(analysis_df$AATMS_ssGSEA > aatms_median, "High", "Low"),
  levels = c("Low", "High")
)

safe_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L || stats::sd(x[ok]) == 0 || stats::sd(y[ok]) == 0) {
    return(c(n = sum(ok), rho = NA_real_, p_value = NA_real_))
  }
  test <- suppressWarnings(stats::cor.test(
    x[ok], y[ok], method = "spearman", exact = FALSE
  ))
  c(n = sum(ok), rho = unname(test$estimate), p_value = test$p.value)
}

safe_wilcox <- function(value, group) {
  ok <- is.finite(value) & !is.na(group)
  value <- value[ok]
  group <- droplevels(factor(group[ok], levels = c("Low", "High")))
  if (length(unique(group)) != 2L) {
    return(c(
      n_low = sum(group == "Low"), n_high = sum(group == "High"),
      median_low = NA_real_, median_high = NA_real_,
      median_diff_high_minus_low = NA_real_, p_value = NA_real_
    ))
  }
  low <- value[group == "Low"]
  high <- value[group == "High"]
  test <- suppressWarnings(stats::wilcox.test(high, low, exact = FALSE))
  c(
    n_low = length(low),
    n_high = length(high),
    median_low = stats::median(low),
    median_high = stats::median(high),
    median_diff_high_minus_low = stats::median(high) - stats::median(low),
    p_value = test$p.value
  )
}

safe_lm <- function(df, outcome) {
  model_df <- data.frame(
    immune_score = as.numeric(outcome),
    AATMS_ssGSEA_sd_all406 = df$AATMS_ssGSEA_sd_all406,
    age_at_index_decade = df$age_at_index_decade,
    gender = df$gender,
    ajcc_pathologic_stage_0I_merged = df$ajcc_pathologic_stage_0I_merged
  )
  model_df <- model_df[stats::complete.cases(model_df), , drop = FALSE]
  if (nrow(model_df) < 20L || stats::sd(model_df$immune_score) == 0 ||
      stats::sd(model_df$AATMS_ssGSEA_sd_all406) == 0) {
    return(list(
      n = nrow(model_df), beta = NA_real_, se = NA_real_, t = NA_real_,
      p_value = NA_real_, adj_r_squared = NA_real_, warnings = character(0)
    ))
  }
  warnings_seen <- character(0)
  fit <- withCallingHandlers(
    stats::lm(
      immune_score ~ AATMS_ssGSEA_sd_all406 + age_at_index_decade +
        gender + ajcc_pathologic_stage_0I_merged,
      data = model_df
    ),
    warning = function(w) {
      warnings_seen <<- c(warnings_seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  fit_summary <- summary(fit)
  coefs <- fit_summary$coefficients
  term <- "AATMS_ssGSEA_sd_all406"
  if (!term %in% rownames(coefs)) {
    return(list(
      n = nrow(model_df), beta = NA_real_, se = NA_real_, t = NA_real_,
      p_value = NA_real_, adj_r_squared = fit_summary$adj.r.squared,
      warnings = unique(warnings_seen)
    ))
  }
  list(
    n = nrow(model_df),
    beta = unname(coefs[term, "Estimate"]),
    se = unname(coefs[term, "Std. Error"]),
    t = unname(coefs[term, "t value"]),
    p_value = unname(coefs[term, "Pr(>|t|)"]),
    adj_r_squared = fit_summary$adj.r.squared,
    warnings = unique(warnings_seen)
  )
}

meta_row <- function(sig) strict_locked[match(sig, strict_locked$gs_name), , drop = FALSE]
cor_rows <- lapply(signature_names, function(sig) {
  result <- safe_cor(analysis_df$AATMS_ssGSEA, analysis_df[[sig]])
  meta <- meta_row(sig)
  data.frame(
    analysis_date = run_date29,
    gs_name = sig,
    full_msigdb_name = sig,
    analysis_role = "primary",
    test = "Spearman correlation",
    exposure = "continuous AATMS_ssGSEA",
    immune_score_source = "locked strict_scores; no C8 rescoring",
    n = unname(result["n"]),
    spearman_rho = unname(result["rho"]),
    p_value = unname(result["p_value"]),
    msigdb_total_genes = as.integer(meta$total_genes),
    locked_detected_gene_set_size = detected_sizes[sig],
    coverage_fraction = as.numeric(meta$coverage_fraction),
    db_version = as.character(meta$db_version),
    gs_collection = as.character(meta$gs_collection),
    gs_subcollection = as.character(meta$gs_subcollection),
    gs_description = as.character(meta$gs_description),
    gs_url = as.character(meta$gs_url),
    gs_pmid = as.character(meta$gs_pmid),
    stringsAsFactors = FALSE
  )
})
cor_results <- do.call(rbind, cor_rows)
cor_results$FDR_BH <- stats::p.adjust(cor_results$p_value, method = "BH")
cor_results$direction <- ifelse(
  is.na(cor_results$spearman_rho), NA_character_,
  ifelse(cor_results$spearman_rho > 0, "positive", "negative")
)
cor_results <- cor_results[
  order(cor_results$FDR_BH, -abs(cor_results$spearman_rho), cor_results$gs_name),
  , drop = FALSE
]
rownames(cor_results) <- NULL

wilcox_rows <- lapply(signature_names, function(sig) {
  result <- safe_wilcox(analysis_df[[sig]], analysis_df$AATMS_median_group)
  meta <- meta_row(sig)
  data.frame(
    analysis_date = run_date29,
    gs_name = sig,
    full_msigdb_name = sig,
    analysis_role = "display_supplementary",
    test = "Wilcoxon rank-sum test",
    grouping = "High if AATMS_ssGSEA > median; Low if <= median",
    cutoff_value = aatms_median,
    n_low = unname(result["n_low"]),
    n_high = unname(result["n_high"]),
    median_low = unname(result["median_low"]),
    median_high = unname(result["median_high"]),
    median_diff_high_minus_low = unname(result["median_diff_high_minus_low"]),
    p_value = unname(result["p_value"]),
    msigdb_total_genes = as.integer(meta$total_genes),
    locked_detected_gene_set_size = detected_sizes[sig],
    stringsAsFactors = FALSE
  )
})
wilcox_results <- do.call(rbind, wilcox_rows)
wilcox_results$FDR_BH <- stats::p.adjust(wilcox_results$p_value, method = "BH")
wilcox_results$direction <- ifelse(
  is.na(wilcox_results$median_diff_high_minus_low), NA_character_,
  ifelse(
    wilcox_results$median_diff_high_minus_low > 0,
    "higher_in_AATMS_high", "lower_in_AATMS_high"
  )
)
wilcox_results <- wilcox_results[
  order(wilcox_results$FDR_BH, -abs(wilcox_results$median_diff_high_minus_low),
        wilcox_results$gs_name),
  , drop = FALSE
]
rownames(wilcox_results) <- NULL

lm_rows <- lapply(signature_names, function(sig) {
  result <- safe_lm(analysis_df, analysis_df[[sig]])
  meta <- meta_row(sig)
  data.frame(
    analysis_date = run_date29,
    gs_name = sig,
    full_msigdb_name = sig,
    analysis_role = "clinical_adjusted_sensitivity",
    model = paste0(
      "lm(immune_score ~ AATMS_ssGSEA_sd_all406 + age_at_index_decade + ",
      "gender + ajcc_pathologic_stage_0I_merged)"
    ),
    exposure = "AATMS_ssGSEA per 1 SD across all 406 samples",
    n = result$n,
    beta_AATMS_per_1SD = result$beta,
    se = result$se,
    t_value = result$t,
    p_value = result$p_value,
    adj_r_squared = result$adj_r_squared,
    warning_count = length(result$warnings),
    warnings = paste(result$warnings, collapse = "; "),
    msigdb_total_genes = as.integer(meta$total_genes),
    locked_detected_gene_set_size = detected_sizes[sig],
    stringsAsFactors = FALSE
  )
})
lm_results <- do.call(rbind, lm_rows)
lm_results$FDR_BH <- stats::p.adjust(lm_results$p_value, method = "BH")
lm_results$direction <- ifelse(
  is.na(lm_results$beta_AATMS_per_1SD), NA_character_,
  ifelse(lm_results$beta_AATMS_per_1SD > 0,
         "positive_adjusted_beta", "negative_adjusted_beta")
)
lm_results <- lm_results[
  order(lm_results$FDR_BH, -abs(lm_results$beta_AATMS_per_1SD), lm_results$gs_name),
  , drop = FALSE
]
rownames(lm_results) <- NULL

valid_top <- which(is.finite(cor_results$spearman_rho))
if (!length(valid_top)) stop("No finite strict C8 Spearman result")
top_order <- valid_top[order(
  -abs(cor_results$spearman_rho[valid_top]),
  cor_results$FDR_BH[valid_top],
  cor_results$gs_name[valid_top]
)]
top_row <- cor_results[top_order[1], , drop = FALSE]
top_sig <- top_row$gs_name[1]
top_meta <- meta_row(top_sig)
top_members <- strict_gene_sets[[top_sig]]
overlap_genes <- sort(intersect(genes29, top_members))
remaining_members <- setdiff(top_members, overlap_genes)
original_top_scores <- as.numeric(analysis_df[[top_sig]])

deoverlap_status <- "zero_overlap_identical_to_primary_locked_score"
deoverlap_scores <- original_top_scores
if (length(overlap_genes) > 0L) {
  if (length(remaining_members) < 10L) {
    deoverlap_status <- "not_estimable_remaining_gene_set_below_locked_minimum_10"
    deoverlap_scores <- rep(NA_real_, nrow(analysis_df))
  } else {
    if (!file.exists(source_expression_path)) {
      stop("Expression input required for nonzero-overlap sensitivity: ", source_expression_path)
    }
    if (!requireNamespace("GSVA", quietly = TRUE)) stop("Missing R package: GSVA")
    expression_env <- new.env(parent = emptyenv())
    load(source_expression_path, envir = expression_env)
    needed_expression <- c("logCPM_tmm", "symbol_table")
    missing_expression <- needed_expression[
      !vapply(needed_expression, exists, logical(1), envir = expression_env, inherits = FALSE)
    ]
    if (length(missing_expression)) {
      stop("Expression RData missing: ", paste(missing_expression, collapse = ", "))
    }
    expression_symbol <- make_symbol_matrix29(
      expression_env$logCPM_tmm,
      expression_env$symbol_table
    )
    if (!all(remaining_members %in% rownames(expression_symbol))) {
      stop("A de-overlapped top-signature gene is missing from the expression matrix")
    }
    if (!setequal(colnames(expression_symbol), analysis_df$matrix_col_id)) {
      stop("Expression samples do not match the locked C8 analysis samples")
    }
    deoverlap_param <- GSVA::ssgseaParam(
      exprData = expression_symbol,
      geneSets = setNames(list(remaining_members), paste0(top_sig, "__DEOVERLAPPED")),
      minSize = 10,
      maxSize = Inf,
      alpha = 0.25,
      normalize = TRUE
    )
    deoverlap_matrix <- GSVA::gsva(deoverlap_param, verbose = FALSE)
    deoverlap_scores <- as.numeric(
      deoverlap_matrix[1, match(analysis_df$matrix_col_id, colnames(deoverlap_matrix))]
    )
    if (any(!is.finite(deoverlap_scores))) stop("Invalid de-overlapped ssGSEA score")
    deoverlap_status <- "rescored_top_signature_only_after_removing_direct_overlap"
  }
}

deoverlap_cor <- safe_cor(analysis_df$AATMS_ssGSEA, deoverlap_scores)
deoverlap_wilcox <- safe_wilcox(deoverlap_scores, analysis_df$AATMS_median_group)
deoverlap_lm <- safe_lm(analysis_df, deoverlap_scores)
identical_to_primary <- isTRUE(all.equal(
  deoverlap_scores, original_top_scores,
  tolerance = 0, check.attributes = FALSE
))
if (length(overlap_genes) == 0L && !identical_to_primary) {
  stop("Zero-overlap sensitivity must be exactly identical to the locked score")
}

top_signature_audit <- data.frame(
  analysis_date = run_date29,
  selection_rule = "maximum absolute Spearman rho across all 138 locked strict C8 signatures",
  full_msigdb_name = top_sig,
  gs_name = top_sig,
  db_version = as.character(top_meta$db_version),
  gs_collection = as.character(top_meta$gs_collection),
  gs_subcollection = as.character(top_meta$gs_subcollection),
  gs_description = as.character(top_meta$gs_description),
  gs_url = as.character(top_meta$gs_url),
  gs_pmid = as.character(top_meta$gs_pmid),
  msigdb_total_genes = as.integer(top_meta$total_genes),
  locked_detected_gene_set_size = length(top_members),
  spearman_n = top_row$n,
  spearman_rho = top_row$spearman_rho,
  spearman_p_value = top_row$p_value,
  spearman_FDR_BH_138 = top_row$FDR_BH,
  direct_overlap_definition = "intersection of AATMS_29_RULE_CORRECTED and locked detected C8 gene members",
  direct_overlap_count = length(overlap_genes),
  direct_overlap_genes = paste(overlap_genes, collapse = ";"),
  deoverlapped_detected_gene_set_size = length(remaining_members),
  deoverlap_status = deoverlap_status,
  deoverlap_identical_to_primary = identical_to_primary,
  stringsAsFactors = FALSE
)

top_gene_membership <- data.frame(
  full_msigdb_name = top_sig,
  gene_symbol = top_members,
  in_AATMS_29 = top_members %in% genes29,
  retained_after_deoverlap = !top_members %in% overlap_genes,
  stringsAsFactors = FALSE
)
top_deoverlap_sample_scores <- data.frame(
  matrix_col_id = analysis_df$matrix_col_id,
  case_id_12 = analysis_df$case_id_12,
  full_msigdb_name = top_sig,
  locked_original_score = original_top_scores,
  deoverlapped_score = deoverlap_scores,
  scores_identical = ifelse(
    is.finite(original_top_scores) & is.finite(deoverlap_scores),
    original_top_scores == deoverlap_scores,
    NA
  ),
  stringsAsFactors = FALSE
)
top_deoverlap_analysis <- data.frame(
  analysis_date = run_date29,
  full_msigdb_name = top_sig,
  direct_overlap_count = length(overlap_genes),
  direct_overlap_genes = paste(overlap_genes, collapse = ";"),
  original_detected_gene_set_size = length(top_members),
  deoverlapped_detected_gene_set_size = length(remaining_members),
  status = deoverlap_status,
  identical_to_primary = identical_to_primary,
  original_spearman_n = top_row$n,
  original_spearman_rho = top_row$spearman_rho,
  original_spearman_p_value = top_row$p_value,
  original_spearman_FDR_BH_138 = top_row$FDR_BH,
  deoverlap_spearman_n = unname(deoverlap_cor["n"]),
  deoverlap_spearman_rho = unname(deoverlap_cor["rho"]),
  deoverlap_spearman_p_value = unname(deoverlap_cor["p_value"]),
  deoverlap_multiplicity_note = "Selected-signature sensitivity; no new family-wise FDR assigned",
  deoverlap_wilcoxon_n_low = unname(deoverlap_wilcox["n_low"]),
  deoverlap_wilcoxon_n_high = unname(deoverlap_wilcox["n_high"]),
  deoverlap_wilcoxon_median_diff_high_minus_low = unname(
    deoverlap_wilcox["median_diff_high_minus_low"]
  ),
  deoverlap_wilcoxon_p_value = unname(deoverlap_wilcox["p_value"]),
  deoverlap_adjusted_lm_n = deoverlap_lm$n,
  deoverlap_adjusted_lm_beta_per_1SD_AATMS = deoverlap_lm$beta,
  deoverlap_adjusted_lm_se = deoverlap_lm$se,
  deoverlap_adjusted_lm_p_value = deoverlap_lm$p_value,
  stringsAsFactors = FALSE
)

top_n <- min(30L, nrow(cor_results))
top_results <- cor_results[
  order(-abs(cor_results$spearman_rho), cor_results$FDR_BH, cor_results$gs_name),
  , drop = FALSE
][seq_len(top_n), , drop = FALSE]
top_results$absolute_rho_rank <- seq_len(nrow(top_results))

group_counts <- data.frame(
  analysis_date = run_date29,
  AATMS_group = c("Low", "High"),
  cutoff_rule = "High if AATMS_ssGSEA > median; Low if <= median",
  cutoff_value = aatms_median,
  n = as.integer(table(analysis_df$AATMS_median_group)[c("Low", "High")]),
  role = "display_supplementary",
  stringsAsFactors = FALSE
)

summary_table <- data.frame(
  metric = c(
    "construct", "gene_count", "samples", "locked_strict_C8_signatures",
    "primary_test", "primary_FDR_family", "wilcoxon_role",
    "adjusted_LM_complete_cases", "adjusted_LM_covariates",
    "highest_absolute_rho_full_msigdb_name", "highest_absolute_rho",
    "highest_absolute_rho_FDR_BH_138", "highest_signature_msigdb_total_genes",
    "highest_signature_locked_detected_genes", "highest_signature_direct_overlap_count",
    "highest_signature_deoverlap_status"
  ),
  value = c(
    "AATMS_29_RULE_CORRECTED", 29L, nrow(analysis_df), length(signature_names),
    "Spearman correlation with continuous AATMS_ssGSEA",
    "Benjamini-Hochberg across 138 locked strict C8 signatures",
    "median-group display only", sum(clinical_complete),
    "age per 10 years + gender + AJCC Stage 0/I, II, III, IV",
    top_sig, top_row$spearman_rho, top_row$FDR_BH,
    as.integer(top_meta$total_genes), length(top_members), length(overlap_genes),
    deoverlap_status
  ),
  stringsAsFactors = FALSE
)

required_cor_contract <- c("gs_name", "spearman_rho", "p_value", "FDR_BH")
if (nrow(cor_results) != 138L || anyDuplicated(cor_results$gs_name) ||
    !all(required_cor_contract %in% names(cor_results))) {
  stop("C8 Spearman output contract failed")
}

plot_cor <- top_results
plot_cor$gs_name <- factor(plot_cor$gs_name, levels = rev(plot_cor$gs_name))
cor_plot <- ggplot2::ggplot(
  plot_cor,
  ggplot2::aes(x = gs_name, y = spearman_rho, fill = direction)
) +
  ggplot2::geom_col(width = 0.75) +
  ggplot2::coord_flip() +
  ggplot2::scale_fill_manual(values = c(positive = "#B91C1C", negative = "#1D4ED8")) +
  ggplot2::labs(
    x = NULL, y = "Spearman rho",
    title = "29-gene AATMS and locked strict MSigDB C8 scores",
    subtitle = "Top 30 by absolute rho; BH correction used across all 138 signatures"
  ) +
  ggplot2::theme_bw(base_size = 9) +
  ggplot2::theme(legend.position = "bottom")

lm_top <- lm_results[
  order(-abs(lm_results$beta_AATMS_per_1SD), lm_results$FDR_BH, lm_results$gs_name),
  , drop = FALSE
][seq_len(top_n), , drop = FALSE]
lm_top$gs_name <- factor(lm_top$gs_name, levels = rev(lm_top$gs_name))
lm_plot <- ggplot2::ggplot(
  lm_top,
  ggplot2::aes(x = gs_name, y = beta_AATMS_per_1SD, fill = direction)
) +
  ggplot2::geom_col(width = 0.75) +
  ggplot2::coord_flip() +
  ggplot2::scale_fill_manual(values = c(
    positive_adjusted_beta = "#B91C1C",
    negative_adjusted_beta = "#1D4ED8"
  )) +
  ggplot2::labs(
    x = NULL, y = "Adjusted beta per 1 SD AATMS",
    title = "Clinically adjusted strict MSigDB C8 sensitivity",
    subtitle = "Age, gender, and AJCC Stage 0/I-merged adjustment"
  ) +
  ggplot2::theme_bw(base_size = 9) +
  ggplot2::theme(legend.position = "bottom")

ggplot2::ggsave(
  file.path(paths29$figures, "TCGA_29gene_C8_strict_Spearman_top30.pdf"),
  plot = cor_plot, width = 9, height = 8
)
ggplot2::ggsave(
  file.path(paths29$figures, "TCGA_29gene_C8_strict_Spearman_top30.png"),
  plot = cor_plot, width = 9, height = 8, dpi = 300
)
ggplot2::ggsave(
  file.path(paths29$figures, "TCGA_29gene_C8_strict_adjusted_LM_top30.pdf"),
  plot = lm_plot, width = 9, height = 8
)
ggplot2::ggsave(
  file.path(paths29$figures, "TCGA_29gene_C8_strict_adjusted_LM_top30.png"),
  plot = lm_plot, width = 9, height = 8, dpi = 300
)

write_tsv29(cor_results, file.path(paths29$results, "TCGA_29gene_C8_strict_Spearman.tsv"))
write_tsv29(cor_results, file.path(paths29$results, "TCGA_C8_29gene_spearman.tsv"))
write_tsv29(wilcox_results, file.path(paths29$results, "TCGA_29gene_C8_strict_Wilcoxon.tsv"))
write_tsv29(lm_results, file.path(paths29$results, "TCGA_29gene_C8_strict_adjusted_LM.tsv"))
write_tsv29(top_results, file.path(paths29$results, "TCGA_29gene_C8_strict_top30_absolute_rho.tsv"))
write_tsv29(top_signature_audit, file.path(
  paths29$results, "TCGA_29gene_C8_highest_absolute_rho_signature_audit.tsv"
))
write_tsv29(top_gene_membership, file.path(
  paths29$results, "TCGA_29gene_C8_highest_signature_gene_membership.tsv"
))
write_tsv29(top_deoverlap_analysis, file.path(
  paths29$results, "TCGA_29gene_C8_highest_signature_deoverlap_analysis.tsv"
))
write_tsv29(top_deoverlap_sample_scores, file.path(
  paths29$derived, "TCGA_29gene_C8_highest_signature_deoverlap_sample_scores.tsv"
))
write_tsv29(group_counts, file.path(paths29$results, "TCGA_29gene_C8_median_group_counts.tsv"))
write_tsv29(summary_table, file.path(paths29$results, "TCGA_29gene_C8_summary.tsv"))

save(
  strict_scores, strict_gene_sets, strict_locked, analysis_df, cor_results,
  wilcox_results, lm_results, top_results, top_signature_audit,
  top_gene_membership, top_deoverlap_analysis, top_deoverlap_sample_scores,
  group_counts, summary_table,
  file = file.path(paths29$derived, "TCGA_29gene_C8_strict_results.RData")
)
writeLines(
  capture.output(sessionInfo()),
  file.path(paths29$logs, "sessionInfo_04_tcga_c8_immune_29gene.txt"),
  useBytes = TRUE
)
cat("PASS: associated 29-gene AATMS with 138 locked strict C8 signatures\n")
