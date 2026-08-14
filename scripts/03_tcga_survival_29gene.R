# Refit the locked TCGA overall-survival analyses with the 29-gene AATMS.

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

if (!requireNamespace("survival", quietly = TRUE)) {
  stop("Missing R package: survival")
}

source_score_path <- file.path(paths29$derived, "TCGA_AATMS_29gene_scores.RData")
source_survival_path <- file.path(
  source_project_root, "data", "processed", "rebuild",
  "survival_modeling_dataset_p1_rule_A_20260626.csv"
)
if (!file.exists(source_score_path)) stop("Missing 29-gene score input: ", source_score_path)
if (!file.exists(source_survival_path)) stop("Missing locked survival input: ", source_survival_path)

score_env <- new.env(parent = emptyenv())
load(source_score_path, envir = score_env)
if (!exists("score_table", envir = score_env, inherits = FALSE)) {
  stop("29-gene score RData does not contain score_table")
}
score_table <- score_env$score_table
surv_data <- utils::read.csv(
  source_survival_path,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8",
  check.names = FALSE
)

required_score <- c(
  "case_id_12", "AATMS_ssGSEA", "AATMS_mean_zscore",
  "primary_gene_set", "primary_gene_count"
)
required_survival <- c(
  "case_id_12", "OS_time_days", "OS_status", "age_at_index", "gender",
  "ajcc_pathologic_stage_major"
)
missing_score <- setdiff(required_score, names(score_table))
missing_survival <- setdiff(required_survival, names(surv_data))
if (length(missing_score)) stop("score_table missing: ", paste(missing_score, collapse = ", "))
if (length(missing_survival)) stop("survival input missing: ", paste(missing_survival, collapse = ", "))
if (nrow(score_table) != 406L || anyDuplicated(score_table$case_id_12)) {
  stop("Expected 406 unique cases in the 29-gene score table")
}
if (nrow(surv_data) != 402L || anyDuplicated(surv_data$case_id_12)) {
  stop("Expected 402 unique cases in the locked survival cohort")
}

score_idx <- match(surv_data$case_id_12, score_table$case_id_12)
if (anyNA(score_idx)) {
  stop("Some locked survival cases are absent from the 29-gene score table")
}
surv_data$AATMS_ssGSEA <- as.numeric(score_table$AATMS_ssGSEA[score_idx])
surv_data$AATMS_mean_zscore <- as.numeric(score_table$AATMS_mean_zscore[score_idx])
surv_data$primary_gene_set <- as.character(score_table$primary_gene_set[score_idx])
surv_data$primary_gene_count <- as.integer(score_table$primary_gene_count[score_idx])
surv_data$AATMS_ssGSEA_sd <- safe_scale29(surv_data$AATMS_ssGSEA)
surv_data$AATMS_mean_zscore_sd <- safe_scale29(surv_data$AATMS_mean_zscore)
surv_data$age_at_index_decade <- as.numeric(surv_data$age_at_index) / 10

stage0I <- as.character(surv_data$ajcc_pathologic_stage_major)
unknown_stage <- setdiff(unique(stats::na.omit(stage0I)), c(
  "Stage 0", "Stage I", "Stage II", "Stage III", "Stage IV"
))
if (length(unknown_stage)) stop("Unexpected major AJCC stage: ", paste(unknown_stage, collapse = "; "))
stage0I[stage0I %in% c("Stage 0", "Stage I")] <- "Stage 0/I"
stage0I[stage0I == ""] <- NA_character_
surv_data$ajcc_pathologic_stage_0I_merged <- factor(
  stage0I,
  levels = c("Stage 0/I", "Stage II", "Stage III", "Stage IV")
)
surv_data$gender <- factor(surv_data$gender)
surv_data$OS_time_days <- as.numeric(surv_data$OS_time_days)
surv_data$OS_status <- as.integer(surv_data$OS_status)

if (any(!is.finite(surv_data$OS_time_days)) || any(surv_data$OS_time_days <= 0)) {
  stop("The locked survival cohort must contain finite positive OS times only")
}
if (!all(surv_data$OS_status %in% c(0L, 1L))) {
  stop("OS_status must be coded 1=death and 0=censored")
}
if (sum(surv_data$OS_status == 1L) != 177L) {
  stop("Expected 177 death events in the locked 402-case survival cohort")
}
if (any(!is.finite(surv_data$AATMS_ssGSEA)) ||
    any(!is.finite(surv_data$AATMS_mean_zscore)) ||
    any(!is.finite(surv_data$AATMS_ssGSEA_sd)) ||
    any(!is.finite(surv_data$AATMS_mean_zscore_sd))) {
  stop("Missing or non-finite 29-gene AATMS values in the survival cohort")
}
if (!all(surv_data$primary_gene_count == 29L) ||
    !all(surv_data$primary_gene_set == "AATMS_29_RULE_CORRECTED")) {
  stop("Unexpected AATMS construct identity in the score table")
}

model_data <- function(data, vars) {
  absent <- setdiff(vars, names(data))
  if (length(absent)) stop("Missing model variables: ", paste(absent, collapse = ", "))
  data[stats::complete.cases(data[, vars, drop = FALSE]), , drop = FALSE]
}

fit_cox <- function(formula, data) {
  warnings_seen <- character(0)
  fit <- withCallingHandlers(
    survival::coxph(formula, data = data, ties = "efron", x = TRUE, model = TRUE),
    warning = function(w) {
      warnings_seen <<- c(warnings_seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = fit, warnings = unique(warnings_seen))
}

cox_table <- function(fit_obj, spec) {
  fit_summary <- summary(fit_obj$fit)
  coef_table <- as.data.frame(fit_summary$coefficients, stringsAsFactors = FALSE)
  conf_table <- as.data.frame(fit_summary$conf.int, stringsAsFactors = FALSE)
  data.frame(
    analysis_date = run_date29,
    model_id = spec$model_id,
    analysis_role = spec$analysis_role,
    endpoint = "Overall survival",
    time_variable = "OS_time_days",
    event_variable = "OS_status",
    event_definition = "1=death; 0=censored",
    exposure = spec$exposure,
    formula = spec$formula_text,
    ties_method = "efron",
    n = fit_obj$fit$n,
    events = fit_obj$fit$nevent,
    term = rownames(coef_table),
    beta = coef_table[, "coef"],
    se = coef_table[, "se(coef)"],
    z = coef_table[, "z"],
    HR = conf_table[, "exp(coef)"],
    CI_lower = conf_table[, "lower .95"],
    CI_upper = conf_table[, "upper .95"],
    p_value = coef_table[, "Pr(>|z|)"],
    concordance = unname(fit_summary$concordance[1]),
    concordance_se = unname(fit_summary$concordance[2]),
    source_dataset = rel_path29(source_survival_path),
    source_score = rel_path29(source_score_path),
    source_script = "scripts/03_tcga_survival_29gene.R",
    stringsAsFactors = FALSE
  )
}

zph_table <- function(fit_obj, spec) {
  zph <- survival::cox.zph(fit_obj$fit)
  tab <- as.data.frame(zph$table, stringsAsFactors = FALSE)
  data.frame(
    analysis_date = run_date29,
    model_id = spec$model_id,
    analysis_role = spec$analysis_role,
    term = rownames(tab),
    chisq = tab[, "chisq"],
    df = tab[, "df"],
    p_value = tab[, "p"],
    source_script = "scripts/03_tcga_survival_29gene.R",
    stringsAsFactors = FALSE
  )
}

primary_univ_vars <- c("OS_time_days", "OS_status", "AATMS_ssGSEA_sd")
primary_multi_vars <- c(
  "OS_time_days", "OS_status", "AATMS_ssGSEA_sd", "age_at_index_decade",
  "gender", "ajcc_pathologic_stage_0I_merged"
)
raw_univ_vars <- c("OS_time_days", "OS_status", "AATMS_ssGSEA")
raw_multi_vars <- c(
  "OS_time_days", "OS_status", "AATMS_ssGSEA", "age_at_index_decade",
  "gender", "ajcc_pathologic_stage_0I_merged"
)
mean_z_univ_vars <- c("OS_time_days", "OS_status", "AATMS_mean_zscore_sd")
mean_z_multi_vars <- c(
  "OS_time_days", "OS_status", "AATMS_mean_zscore_sd", "age_at_index_decade",
  "gender", "ajcc_pathologic_stage_0I_merged"
)

model_specs <- list(
  list(
    model_id = "primary_univ_AATMS_ssGSEA_per_1SD",
    analysis_role = "primary",
    exposure = "AATMS_ssGSEA_sd",
    formula = survival::Surv(OS_time_days, OS_status) ~ AATMS_ssGSEA_sd,
    formula_text = "Surv(OS_time_days, OS_status) ~ AATMS_ssGSEA_sd",
    data = model_data(surv_data, primary_univ_vars)
  ),
  list(
    model_id = "primary_multivariable_AATMS_ssGSEA_per_1SD_age_gender_stage0I_merged",
    analysis_role = "primary",
    exposure = "AATMS_ssGSEA_sd",
    formula = survival::Surv(OS_time_days, OS_status) ~ AATMS_ssGSEA_sd +
      age_at_index_decade + gender + ajcc_pathologic_stage_0I_merged,
    formula_text = paste0(
      "Surv(OS_time_days, OS_status) ~ AATMS_ssGSEA_sd + ",
      "age_at_index_decade + gender + ajcc_pathologic_stage_0I_merged"
    ),
    data = model_data(surv_data, primary_multi_vars)
  ),
  list(
    model_id = "supplementary_univ_AATMS_ssGSEA_raw",
    analysis_role = "supplementary",
    exposure = "AATMS_ssGSEA_raw",
    formula = survival::Surv(OS_time_days, OS_status) ~ AATMS_ssGSEA,
    formula_text = "Surv(OS_time_days, OS_status) ~ AATMS_ssGSEA",
    data = model_data(surv_data, raw_univ_vars)
  ),
  list(
    model_id = "supplementary_multivariable_AATMS_ssGSEA_raw_age_gender_stage0I_merged",
    analysis_role = "supplementary",
    exposure = "AATMS_ssGSEA_raw",
    formula = survival::Surv(OS_time_days, OS_status) ~ AATMS_ssGSEA +
      age_at_index_decade + gender + ajcc_pathologic_stage_0I_merged,
    formula_text = paste0(
      "Surv(OS_time_days, OS_status) ~ AATMS_ssGSEA + ",
      "age_at_index_decade + gender + ajcc_pathologic_stage_0I_merged"
    ),
    data = model_data(surv_data, raw_multi_vars)
  ),
  list(
    model_id = "sensitivity_univ_AATMS_mean_zscore_per_1SD",
    analysis_role = "sensitivity",
    exposure = "AATMS_mean_zscore_sd",
    formula = survival::Surv(OS_time_days, OS_status) ~ AATMS_mean_zscore_sd,
    formula_text = "Surv(OS_time_days, OS_status) ~ AATMS_mean_zscore_sd",
    data = model_data(surv_data, mean_z_univ_vars)
  ),
  list(
    model_id = "sensitivity_multivariable_AATMS_mean_zscore_per_1SD_age_gender_stage0I_merged",
    analysis_role = "sensitivity",
    exposure = "AATMS_mean_zscore_sd",
    formula = survival::Surv(OS_time_days, OS_status) ~ AATMS_mean_zscore_sd +
      age_at_index_decade + gender + ajcc_pathologic_stage_0I_merged,
    formula_text = paste0(
      "Surv(OS_time_days, OS_status) ~ AATMS_mean_zscore_sd + ",
      "age_at_index_decade + gender + ajcc_pathologic_stage_0I_merged"
    ),
    data = model_data(surv_data, mean_z_multi_vars)
  )
)

if (nrow(model_specs[[1]]$data) != 402L ||
    sum(model_specs[[1]]$data$OS_status == 1L) != 177L) {
  stop("Unexpected primary univariable complete-case cohort")
}
if (nrow(model_specs[[2]]$data) != 400L ||
    sum(model_specs[[2]]$data$OS_status == 1L) != 176L) {
  stop("Expected 400 cases and 176 events in the adjusted complete-case cohort")
}

fit_results <- list()
cox_rows <- list()
zph_rows <- list()
model_summary_rows <- list()
warning_rows <- list()
for (spec in model_specs) {
  fit_obj <- fit_cox(spec$formula, spec$data)
  fit_results[[spec$model_id]] <- fit_obj
  cox_rows[[spec$model_id]] <- cox_table(fit_obj, spec)
  zph_rows[[spec$model_id]] <- zph_table(fit_obj, spec)
  model_summary_rows[[spec$model_id]] <- data.frame(
    analysis_date = run_date29,
    model_id = spec$model_id,
    analysis_role = spec$analysis_role,
    exposure = spec$exposure,
    formula = spec$formula_text,
    n = fit_obj$fit$n,
    events = fit_obj$fit$nevent,
    complete_case_rows = nrow(spec$data),
    ties_method = "efron",
    warning_count = length(fit_obj$warnings),
    stringsAsFactors = FALSE
  )
  if (length(fit_obj$warnings)) {
    warning_rows[[spec$model_id]] <- data.frame(
      analysis_date = run_date29,
      model_id = spec$model_id,
      warning = fit_obj$warnings,
      stringsAsFactors = FALSE
    )
  }
}

cox_results <- do.call(rbind, cox_rows)
cox_zph_results <- do.call(rbind, zph_rows)
model_summary <- do.call(rbind, model_summary_rows)
rownames(cox_results) <- rownames(cox_zph_results) <- rownames(model_summary) <- NULL
if (length(warning_rows)) {
  warning_table <- do.call(rbind, warning_rows)
  rownames(warning_table) <- NULL
} else {
  warning_table <- data.frame(
    analysis_date = character(0), model_id = character(0), warning = character(0),
    stringsAsFactors = FALSE
  )
}

stage_levels <- c("Stage 0/I", "Stage II", "Stage III", "Stage IV", "Missing")
stage_values <- as.character(surv_data$ajcc_pathologic_stage_0I_merged)
stage_values[is.na(stage_values)] <- "Missing"
stage_event_distribution <- do.call(rbind, lapply(stage_levels, function(level) {
  idx <- stage_values == level
  data.frame(
    analysis_date = run_date29,
    ajcc_pathologic_stage_0I_merged = level,
    n = sum(idx),
    events = sum(surv_data$OS_status[idx] == 1L),
    censored = sum(surv_data$OS_status[idx] == 0L),
    zero_event_level = sum(idx) > 0L && sum(surv_data$OS_status[idx] == 1L) == 0L,
    stringsAsFactors = FALSE
  )
}))
rownames(stage_event_distribution) <- NULL

km_data <- model_data(surv_data, c("OS_time_days", "OS_status", "AATMS_ssGSEA"))
km_cutoff <- stats::median(km_data$AATMS_ssGSEA)
km_data$AATMS_ssGSEA_median_group <- factor(
  ifelse(km_data$AATMS_ssGSEA > km_cutoff, "High", "Low"),
  levels = c("Low", "High")
)
km_fit <- survival::survfit(
  survival::Surv(OS_time_days, OS_status) ~ AATMS_ssGSEA_median_group,
  data = km_data
)
km_logrank <- survival::survdiff(
  survival::Surv(OS_time_days, OS_status) ~ AATMS_ssGSEA_median_group,
  data = km_data,
  rho = 0
)
km_logrank_df <- length(km_logrank$n) - 1L
km_logrank_p <- stats::pchisq(km_logrank$chisq, df = km_logrank_df, lower.tail = FALSE)
km_groups <- levels(km_data$AATMS_ssGSEA_median_group)
km_counts <- table(km_data$AATMS_ssGSEA_median_group)
km_events <- tapply(km_data$OS_status, km_data$AATMS_ssGSEA_median_group, sum)
km_group_counts <- data.frame(
  analysis_date = run_date29,
  group = km_groups,
  cutoff_variable = "AATMS_ssGSEA",
  cutoff_rule = "High if AATMS_ssGSEA > median; Low if <= median",
  cutoff_value = km_cutoff,
  n = as.integer(km_counts[km_groups]),
  events = as.integer(km_events[km_groups]),
  role = "display_only",
  stringsAsFactors = FALSE
)
km_group_counts$censored <- km_group_counts$n - km_group_counts$events

km_summary_raw <- as.data.frame(summary(km_fit)$table, stringsAsFactors = FALSE)
km_survfit_summary <- data.frame(
  analysis_date = run_date29,
  stratum = rownames(km_summary_raw),
  km_summary_raw,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
rownames(km_survfit_summary) <- NULL
km_logrank_table <- data.frame(
  analysis_date = run_date29,
  comparison = "AATMS_ssGSEA median groups",
  cutoff_rule = "High if AATMS_ssGSEA > median; Low if <= median",
  cutoff_value = km_cutoff,
  n = nrow(km_data),
  events = sum(km_data$OS_status == 1L),
  chisq = unname(km_logrank$chisq),
  df = km_logrank_df,
  p_value = km_logrank_p,
  role = "display_only",
  stringsAsFactors = FALSE
)

plot_km <- function(path, type = c("pdf", "png")) {
  type <- match.arg(type)
  if (type == "pdf") {
    grDevices::pdf(path, width = 7, height = 5)
  } else {
    grDevices::png(path, width = 2100, height = 1500, res = 300)
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  cols <- c("#374151", "#B91C1C")
  graphics::plot(
    km_fit, col = cols, lwd = 2, xlab = "Time (days)",
    ylab = "Overall survival probability", mark.time = TRUE,
    conf.int = FALSE
  )
  graphics::legend(
    "bottomleft",
    legend = paste0(km_groups, " (n=", km_group_counts$n, ")"),
    col = cols, lwd = 2, bty = "n"
  )
  graphics::mtext(
    paste0(
      "Median cutoff = ", formatC(km_cutoff, digits = 3, format = "f"),
      "; log-rank P = ", format.pval(km_logrank_p, digits = 3, eps = 0.001)
    ),
    side = 3, line = 0.2, cex = 0.8
  )
}

km_pdf <- file.path(paths29$figures, "TCGA_29gene_survival_KM_median_display.pdf")
km_png <- file.path(paths29$figures, "TCGA_29gene_survival_KM_median_display.png")
plot_km(km_pdf, "pdf")
plot_km(km_png, "png")

summary_table <- data.frame(
  metric = c(
    "construct", "gene_count", "survival_rows", "death_events",
    "adjusted_complete_cases", "adjusted_death_events", "event_definition",
    "primary_exposure", "adjusted_covariates", "km_role", "km_median_cutoff",
    "km_logrank_p_value", "model_warning_rows"
  ),
  value = c(
    "AATMS_29_RULE_CORRECTED", 29L, nrow(surv_data),
    sum(surv_data$OS_status == 1L), nrow(model_specs[[2]]$data),
    sum(model_specs[[2]]$data$OS_status == 1L), "1=death; 0=censored",
    "AATMS_ssGSEA per 1 SD in the 402-case survival cohort",
    "age per 10 years + gender + AJCC Stage 0/I, II, III, IV",
    "display only", km_cutoff, km_logrank_p, nrow(warning_table)
  ),
  stringsAsFactors = FALSE
)

write_tsv29(surv_data, file.path(paths29$derived, "TCGA_29gene_survival_modeling_dataset.tsv"))
write_tsv29(cox_results, file.path(paths29$results, "TCGA_29gene_survival_cox_results.tsv"))
write_tsv29(cox_zph_results, file.path(paths29$results, "TCGA_29gene_survival_cox_PH_tests.tsv"))
write_tsv29(model_summary, file.path(paths29$results, "TCGA_29gene_survival_model_summary.tsv"))
write_tsv29(warning_table, file.path(paths29$results, "TCGA_29gene_survival_model_warnings.tsv"))
write_tsv29(km_logrank_table, file.path(paths29$results, "TCGA_29gene_survival_KM_logrank.tsv"))
write_tsv29(km_group_counts, file.path(paths29$results, "TCGA_29gene_survival_KM_group_counts.tsv"))
write_tsv29(km_survfit_summary, file.path(paths29$results, "TCGA_29gene_survival_KM_survfit_summary.tsv"))
write_tsv29(stage_event_distribution, file.path(paths29$results, "TCGA_29gene_survival_stage_event_distribution.tsv"))
write_tsv29(summary_table, file.path(paths29$results, "TCGA_29gene_survival_summary.tsv"))

save(
  surv_data, model_specs, fit_results, cox_results, cox_zph_results,
  model_summary, warning_table, stage_event_distribution, km_data, km_fit,
  km_logrank, km_logrank_table, km_group_counts, km_survfit_summary,
  summary_table,
  file = file.path(paths29$derived, "TCGA_29gene_survival_results.RData")
)
writeLines(
  capture.output(sessionInfo()),
  file.path(paths29$logs, "sessionInfo_03_tcga_survival_29gene.txt"),
  useBytes = TRUE
)
cat("PASS: prepared locked 29-gene TCGA survival results\n")
