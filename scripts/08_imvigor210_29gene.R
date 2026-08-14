# Offline IMvigor210 scoring and explicitly encoded association models.

source(file.path("scripts", "00_config.R"), encoding = "UTF-8")

if (!requireNamespace("survival", quietly = TRUE)) stop("Missing R package: survival")

expr_path <- file.path(workspace_root, "paper_inputs_enriched", "imvigor210_cbioportal",
  "imvigor210_cbioportal_AATMS_expression_wide_log2TPM.tsv")
clinical_path <- file.path(workspace_root, "paper_inputs_enriched", "imvigor210_cbioportal",
  "imvigor210_cbioportal_clinical_patient_wide.tsv")
for (path in c(expr_path, clinical_path)) if (!file.exists(path)) stop("Missing input: ", path)

read_tsv29_local <- function(path) utils::read.delim(path, stringsAsFactors = FALSE,
  check.names = FALSE, fileEncoding = "UTF-8")
expr <- read_tsv29_local(expr_path)
clinical <- read_tsv29_local(clinical_path)
required_expr <- c("sampleId", "patientId", genes29)
if (length(setdiff(required_expr, names(expr)))) stop("IMvigor expression lacks locked genes/IDs")
if (!"patientId" %in% names(clinical)) stop("IMvigor clinical table lacks patientId")
if (nrow(expr) != 347L || anyDuplicated(expr$sampleId)) stop("Expected 347 unique expression samples")

expr_values <- as.matrix(expr[, genes29, drop = FALSE])
mode(expr_values) <- "numeric"
if (anyNA(expr_values) || any(!is.finite(expr_values))) stop("29-gene expression has missing/non-finite values")
gene_sds <- apply(expr_values, 2, stats::sd)
if (any(!is.finite(gene_sds) | gene_sds == 0)) stop("Invalid gene SD in IMvigor210")
expr_z <- scale(expr_values, center = TRUE, scale = TRUE)
score_raw <- rowMeans(expr_z)
score_sd <- safe_scale29(score_raw)

scores <- data.frame(
  sampleId = as.character(expr$sampleId),
  patientId = as.character(expr$patientId),
  AATMS_gene_detected_n = rowSums(!is.na(expr_values)),
  AATMS_gene_total_n = 29L,
  AATMS_gene_coverage = rowSums(!is.na(expr_values)) / 29,
  AATMS_mean_zscore = score_raw,
  AATMS_per_1SD = score_sd,
  score_method = "mean gene-wise z score of cached log2(TPM+1) values across locked 29 genes",
  score_standardization_population = "all 347 expression samples",
  stringsAsFactors = FALSE
)
if (anyNA(scores$AATMS_per_1SD) || abs(mean(scores$AATMS_per_1SD)) > 1e-10 ||
    abs(stats::sd(scores$AATMS_per_1SD) - 1) > 1e-10) {
  stop("AATMS per-1SD score validation failed")
}

merged <- merge(scores, clinical, by = "patientId", all.x = TRUE, sort = FALSE)
if (nrow(merged) != 347L || anyDuplicated(merged$sampleId)) stop("Unexpected clinical merge")

encode_true_false29 <- function(x, endpoint) {
  y <- toupper(trimws(as.character(x)))
  observed <- sort(unique(y[!is.na(y) & nzchar(y)]))
  invalid <- setdiff(observed, c("TRUE", "FALSE"))
  if (length(invalid)) stop(endpoint, " contains unexpected values: ", paste(invalid, collapse = ";"))
  out <- rep(NA_integer_, length(y))
  out[y == "TRUE"] <- 1L; out[y == "FALSE"] <- 0L
  out
}

to_os_event29 <- function(x) {
  y <- toupper(trimws(as.character(x)))
  out <- rep(NA_integer_, length(y))
  out[grepl("DECEASED|DEAD|1:|^1$|EVENT", y)] <- 1L
  out[grepl("LIVING|ALIVE|0:|^0$|CENSORED", y)] <- 0L
  out
}

for (endpoint in "RESPONDER") {
  if (!endpoint %in% names(merged)) stop("Missing IMvigor endpoint: ", endpoint)
  merged[[paste0(endpoint, "_binary")]] <- encode_true_false29(merged[[endpoint]], endpoint)
}
merged$OS_MONTHS_numeric <- suppressWarnings(as.numeric(merged$OS_MONTHS))
merged$OS_event <- to_os_event29(merged$OS_STATUS)

fit_logistic29 <- function(endpoint, event_definition, nonevent_definition) {
  binary_col <- paste0(endpoint, "_binary")
  dat <- merged[is.finite(merged$AATMS_per_1SD) & !is.na(merged[[binary_col]]),
    c("sampleId", "patientId", "AATMS_per_1SD", binary_col), drop = FALSE]
  names(dat)[4] <- "event_binary"
  if (nrow(dat) < 20L || length(unique(dat$event_binary)) != 2L) stop("Endpoint not modelable: ", endpoint)
  fit <- stats::glm(event_binary ~ AATMS_per_1SD, data = dat, family = stats::binomial(link = "logit"))
  coef_tab <- summary(fit)$coefficients
  beta <- unname(coef_tab["AATMS_per_1SD", "Estimate"])
  se <- unname(coef_tab["AATMS_per_1SD", "Std. Error"])
  data.frame(
    dataset_id = "IMvigor210_cBioPortal_cached",
    endpoint = endpoint,
    model_role = ifelse(endpoint == "RESPONDER", "primary_response", "secondary_binary_endpoint"),
    model = paste0("glm(", endpoint, "_binary ~ AATMS_per_1SD, family=binomial(logit))"),
    covariates = "none; univariable model",
    missing_data = "complete-case exclusion; no imputation",
    n_expression_population = nrow(scores),
    n_complete = nrow(dat),
    n_missing_endpoint_excluded = nrow(scores) - nrow(dat),
    events = sum(dat$event_binary == 1L),
    non_events = sum(dat$event_binary == 0L),
    event_definition = event_definition,
    non_event_definition = nonevent_definition,
    beta_log_odds_per_1SD = beta,
    SE = se,
    OR_per_1SD = exp(beta),
    CI_lower_Wald95 = exp(beta - 1.96 * se),
    CI_upper_Wald95 = exp(beta + 1.96 * se),
    z_value = unname(coef_tab["AATMS_per_1SD", "z value"]),
    p_value_two_sided_Wald = unname(coef_tab["AATMS_per_1SD", "Pr(>|z|)"]),
    OR_direction = "OR>1 means higher AATMS is associated with greater odds of event=1",
    stringsAsFactors = FALSE
  )
}

response_models <- fit_logistic29(
  "RESPONDER", "1 = RESPONDER TRUE (mRECIST CR/PR)",
  "0 = RESPONDER FALSE (mRECIST SD/PD)"
)
primary_response <- response_models[response_models$endpoint == "RESPONDER", , drop = FALSE]
if (primary_response$n_complete != 298L || primary_response$events != 68L ||
    primary_response$non_events != 230L || primary_response$n_missing_endpoint_excluded != 49L) {
  stop("RESPONDER cohort/event encoding differs from locked audit")
}

surv_dat <- merged[is.finite(merged$AATMS_per_1SD) & is.finite(merged$OS_MONTHS_numeric) &
  merged$OS_MONTHS_numeric > 0 & !is.na(merged$OS_event),
  c("sampleId", "patientId", "AATMS_per_1SD", "OS_MONTHS_numeric", "OS_event"), drop = FALSE]
cox_fit <- survival::coxph(survival::Surv(OS_MONTHS_numeric, OS_event) ~ AATMS_per_1SD,
  data = surv_dat, ties = "efron", x = TRUE)
cox_sm <- summary(cox_fit); cox_ph <- survival::cox.zph(cox_fit)
survival_model <- data.frame(
  dataset_id = "IMvigor210_cBioPortal_cached", endpoint = "overall_survival",
  model = "coxph(Surv(OS_MONTHS_numeric,OS_event) ~ AATMS_per_1SD; ties=efron)",
  covariates = "none; univariable model", missing_data = "complete-case exclusion; no imputation",
  n = cox_fit$n, events = cox_fit$nevent,
  HR_per_1SD = cox_sm$conf.int["AATMS_per_1SD", "exp(coef)"],
  CI_lower95 = cox_sm$conf.int["AATMS_per_1SD", "lower .95"],
  CI_upper95 = cox_sm$conf.int["AATMS_per_1SD", "upper .95"],
  p_value_two_sided_Wald = cox_sm$coefficients["AATMS_per_1SD", "Pr(>|z|)"],
  HR_direction = "HR>1 means higher AATMS is associated with higher death hazard",
  stringsAsFactors = FALSE)
ph_table <- data.frame(term = rownames(cox_ph$table), cox_ph$table, row.names = NULL, check.names = FALSE)

encoding_audit <- data.frame(
  endpoint = c("RESPONDER", "OS_STATUS"),
  observed_nonmissing_values = c(
    paste(sort(unique(na.omit(as.character(merged$RESPONDER)))), collapse = ";"),
    paste(sort(unique(na.omit(as.character(merged$OS_STATUS)))), collapse = ";")
  ),
  coding = c("TRUE=1 responder (CR/PR); FALSE=0 nonresponder (SD/PD)",
    "deceased=1; living=0"),
  stringsAsFactors = FALSE)

write_tsv29(scores, file.path(paths29$results, "IMvigor210_AATMS_scores_29gene.tsv"))
write_tsv29(merged, file.path(paths29$derived, "IMvigor210_AATMS_clinical_merged_29gene.tsv"))
write_tsv29(response_models, file.path(paths29$results, "IMvigor210_binary_models_29gene.tsv"))
write_tsv29(survival_model, file.path(paths29$results, "IMvigor210_survival_model_29gene.tsv"))
write_tsv29(ph_table, file.path(paths29$results, "IMvigor210_survival_PH_29gene.tsv"))
write_tsv29(encoding_audit, file.path(paths29$audit, "IMvigor210_event_encoding_audit.tsv"))
save(scores, merged, response_models, survival_model, ph_table, encoding_audit,
  file = file.path(paths29$derived, "IMvigor210_analysis_29gene.RData"))
writeLines(capture.output(sessionInfo()), file.path(paths29$logs, "sessionInfo_08_IMvigor210_29gene.txt"),
  useBytes = TRUE)
cat("PASS: IMvigor210 347 scores; RESPONDER n=298, events=68, non-events=230\n")
