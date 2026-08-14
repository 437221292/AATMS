# Expression-matched random-set specificity and global strict-C8 max-null.

source(file.path("scripts", "00_config.R"), encoding = "UTF-8")
use_project_library29()

if (!requireNamespace("GSVA", quietly = TRUE)) stop("Missing R package: GSVA")

score_rdata <- file.path(paths29$derived, "TCGA_AATMS_29gene_scores.RData")
c8_rdata <- file.path(source_project_root, "data", "processed", "rebuild",
  "immune_aatms_analysis_C8_strict_immune_20260627.RData")
c8_results_path <- file.path(paths29$results, "TCGA_C8_29gene_spearman.tsv")
for (path in c(score_rdata, c8_rdata, c8_results_path)) {
  if (!file.exists(path)) stop("Missing required input: ", path)
}

load(score_rdata)
if (!all(c("score_table", "expr_symbol", "genes29") %in% ls())) {
  stop("29-gene score RData lacks score_table, expr_symbol, or genes29")
}
if (length(genes29) != 29L || "ATF6" %in% genes29) stop("Invalid 29-gene panel")

c8_env <- new.env(parent = emptyenv())
load(c8_rdata, envir = c8_env)
if (!all(c("strict_scores", "strict_gene_sets") %in% ls(c8_env))) {
  stop("Strict C8 RData lacks strict_scores or strict_gene_sets")
}
strict_scores <- get("strict_scores", envir = c8_env)
strict_gene_sets <- get("strict_gene_sets", envir = c8_env)
if (nrow(strict_scores) != 138L || length(strict_gene_sets) != 138L) {
  stop("Expected exactly 138 locked strict C8 signatures")
}
if (!identical(sort(rownames(strict_scores)), sort(names(strict_gene_sets)))) {
  stop("Strict C8 score names and gene-set names differ")
}

read_tsv29 <- function(path) {
  utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE,
    fileEncoding = "UTF-8")
}

make_expression_bins29 <- function(expr_mean, n_bins = 10L) {
  finite <- is.finite(expr_mean)
  if (sum(finite) < n_bins) stop("Too few finite genes for expression bins")
  ranks <- rank(expr_mean[finite], ties.method = "first")
  values <- ceiling(ranks / max(ranks) * n_bins)
  values[values < 1L] <- 1L
  values[values > n_bins] <- n_bins
  bins <- rep(NA_integer_, length(expr_mean))
  names(bins) <- names(expr_mean)
  bins[finite] <- values
  bins
}

sample_matched_set29 <- function(target, universe, bins) {
  target_counts <- table(bins[target])
  selected <- character(0)
  for (bin_name in names(target_counts)) {
    k <- as.integer(target_counts[[bin_name]])
    pool <- setdiff(universe[bins[universe] == as.integer(bin_name)], selected)
    if (length(pool) >= k) {
      selected <- c(selected, sample(pool, k))
    } else if (length(pool) > 0L) {
      selected <- c(selected, pool)
    }
  }
  if (length(selected) < length(target)) {
    fill_pool <- setdiff(universe, selected)
    need <- length(target) - length(selected)
    if (length(fill_pool) < need) stop("Insufficient genes to complete a matched set")
    selected <- c(selected, sample(fill_pool, need))
  }
  selected <- unique(selected)
  if (length(selected) > length(target)) selected <- selected[seq_along(target)]
  if (length(selected) != length(target)) stop("Matched set has wrong size")
  selected
}

run_ssgsea29 <- function(gene_sets) {
  mapped <- lapply(gene_sets, function(x) intersect(unique(toupper(x)), rownames(expr_symbol)))
  bad <- names(mapped)[lengths(mapped) != 29L]
  if (length(bad)) stop("Every observed/random set must retain 29 genes: ", paste(bad, collapse = ";"))
  param <- GSVA::ssgseaParam(
    exprData = expr_symbol,
    geneSets = mapped,
    minSize = 10,
    maxSize = Inf,
    alpha = 0.25,
    normalize = TRUE
  )
  as.matrix(GSVA::gsva(param, verbose = FALSE))
}

quantiles29 <- function(x) {
  as.numeric(stats::quantile(x[is.finite(x)], probs = c(0.05, 0.25, 0.50, 0.75, 0.95),
    names = FALSE, na.rm = TRUE))
}

c8_results <- read_tsv29(c8_results_path)
required_c8 <- c("gs_name", "spearman_rho", "p_value", "FDR_BH")
if (length(setdiff(required_c8, names(c8_results)))) {
  stop("C8 result table lacks required columns")
}
c8_results <- c8_results[is.finite(c8_results$spearman_rho), , drop = FALSE]
if (nrow(c8_results) != 138L) stop("Expected 138 finite C8 association rows")
top_by_fdr <- c8_results[order(c8_results$FDR_BH, -abs(c8_results$spearman_rho), c8_results$gs_name), ]
top_signature <- c8_results$gs_name[which.max(abs(c8_results$spearman_rho))]
top30 <- unique(top_by_fdr$gs_name[seq_len(min(30L, nrow(top_by_fdr)))])
if (!top_signature %in% rownames(strict_scores)) stop("Top signature absent from strict scores")

expr_mean <- rowMeans(expr_symbol, na.rm = TRUE)
bins <- make_expression_bins29(expr_mean, 10L)
target_genes <- intersect(genes29, rownames(expr_symbol))
if (length(target_genes) != 29L) stop("Not all locked genes are in the TCGA symbol matrix")
universe <- setdiff(names(expr_mean)[is.finite(expr_mean) & !is.na(bins)], target_genes)
if (length(universe) < 580L) stop("Expression-matched universe is unexpectedly small")

set.seed(random_seed29)
random_sets <- vector("list", n_random29)
names(random_sets) <- sprintf("random_expr_matched_%04d", seq_len(n_random29))
for (i in seq_len(n_random29)) {
  random_sets[[i]] <- sample_matched_set29(target_genes, universe, bins)
}
random_manifest <- do.call(rbind, lapply(seq_along(random_sets), function(i) {
  data.frame(
    random_set_id = names(random_sets)[i],
    gene_count = length(random_sets[[i]]),
    matching_method = "TCGA_symbol_mean_logCPM_decile_matched_to_29gene_AATMS",
    random_seed = random_seed29,
    genes = paste(random_sets[[i]], collapse = ";"),
    stringsAsFactors = FALSE
  )
}))

score_mat <- run_ssgsea29(c(list(AATMS_29_RULE_CORRECTED = target_genes), random_sets))
common_samples <- intersect(colnames(score_mat), colnames(strict_scores))
if (length(common_samples) != 406L) stop("Expected 406 aligned TCGA samples; found ", length(common_samples))
score_mat <- score_mat[, common_samples, drop = FALSE]
strict_aligned <- strict_scores[, common_samples, drop = FALSE]
if (any(!is.finite(score_mat)) || any(!is.finite(strict_aligned))) stop("Non-finite score matrix values")

rho_matrix <- stats::cor(t(score_mat), t(strict_aligned), method = "spearman")
if (!all(dim(rho_matrix) == c(1001L, 138L))) stop("Unexpected correlation matrix dimensions")

score_id <- rownames(rho_matrix)
is_observed <- score_id == "AATMS_29_RULE_CORRECTED"
top_rho <- rho_matrix[, top_signature]
top30_rho <- rho_matrix[, top30, drop = FALSE]
max_index <- max.col(abs(rho_matrix), ties.method = "first")
global_max_abs <- abs(rho_matrix[cbind(seq_len(nrow(rho_matrix)), max_index)])
global_signed <- rho_matrix[cbind(seq_len(nrow(rho_matrix)), max_index)]
global_signature <- colnames(rho_matrix)[max_index]

random_summary <- data.frame(
  score_id = score_id,
  score_type = ifelse(is_observed, "observed_29gene_AATMS", "matched_random_29gene_set"),
  rho_top_signature = as.numeric(top_rho),
  mean_abs_rho_top30_strict_C8 = rowMeans(abs(top30_rho)),
  max_abs_rho_top30_strict_C8 = apply(abs(top30_rho), 1, max),
  median_rho_top30_strict_C8 = apply(top30_rho, 1, stats::median),
  global_max_abs_rho_all_138_strict_C8 = global_max_abs,
  signed_rho_at_global_max = global_signed,
  signature_at_global_max = global_signature,
  top_signature = top_signature,
  gene_count = 29L,
  random_seed = ifelse(is_observed, NA_integer_, random_seed29),
  stringsAsFactors = FALSE
)

metrics <- c(
  "rho_top_signature",
  "mean_abs_rho_top30_strict_C8",
  "max_abs_rho_top30_strict_C8",
  "median_rho_top30_strict_C8",
  "global_max_abs_rho_all_138_strict_C8"
)
benchmark_summary <- do.call(rbind, lapply(metrics, function(metric) {
  observed <- random_summary[[metric]][is_observed]
  random_values <- random_summary[[metric]][!is_observed]
  q <- quantiles29(random_values)
  use_abs <- metric %in% c("rho_top_signature", "median_rho_top30_strict_C8")
  exceed <- if (use_abs) abs(random_values) >= abs(observed) else random_values >= observed
  data.frame(
    metric = metric,
    observed_29gene_AATMS = observed,
    random_n = sum(is.finite(random_values)),
    random_q05 = q[1],
    random_q25 = q[2],
    random_median = q[3],
    random_q75 = q[4],
    random_q95 = q[5],
    empirical_p = (sum(exceed, na.rm = TRUE) + 1) / (sum(is.finite(random_values)) + 1),
    empirical_p_rule = ifelse(use_abs, "(|random|>=|observed|+1)/(1000+1)",
      "(random>=observed+1)/(1000+1)"),
    percentile_vs_random = mean(random_values <= observed, na.rm = TRUE),
    top_signature = top_signature,
    strict_C8_scope = "138 locked strict immune C8 signatures",
    stringsAsFactors = FALSE
  )
}))

observed_global <- random_summary[is_observed, , drop = FALSE]
random_global <- random_summary$global_max_abs_rho_all_138_strict_C8[!is_observed]
global_summary <- data.frame(
  benchmark = "global_max_absolute_spearman_across_138_locked_strict_C8_signatures",
  observed_AATMS_max_abs_rho = observed_global$global_max_abs_rho_all_138_strict_C8,
  observed_AATMS_signed_rho = observed_global$signed_rho_at_global_max,
  observed_signature = observed_global$signature_at_global_max,
  strict_C8_signature_count = 138L,
  random_n = length(random_global),
  random_q05 = quantiles29(random_global)[1],
  random_q25 = quantiles29(random_global)[2],
  random_median = quantiles29(random_global)[3],
  random_q75 = quantiles29(random_global)[4],
  random_q95 = quantiles29(random_global)[5],
  empirical_p_greater_equal = (sum(random_global >= observed_global$global_max_abs_rho_all_138_strict_C8) + 1) /
    (length(random_global) + 1),
  random_seed = random_seed29,
  scoring_method = "GSVA ssGSEA alpha=0.25 normalize=TRUE minSize=10",
  stringsAsFactors = FALSE
)

aatms_idx <- match(common_samples, score_table$matrix_col_id)
if (anyNA(aatms_idx)) aatms_idx <- match(common_samples, score_table$sample_id)
if (anyNA(aatms_idx)) stop("Cannot align locked 29-gene score table for recomputation check")
recompute_cor <- safe_cor29(score_mat["AATMS_29_RULE_CORRECTED", ],
  score_table$AATMS_ssGSEA[aatms_idx], method = "spearman")
recompute_check <- data.frame(
  comparison = "random-benchmark recomputed 29-gene ssGSEA vs primary 29-gene score",
  n = unname(recompute_cor["n"]),
  spearman_rho = unname(recompute_cor["estimate"]),
  p_value = unname(recompute_cor["p_value"]),
  median_absolute_difference = stats::median(abs(
    as.numeric(score_mat["AATMS_29_RULE_CORRECTED", ]) - score_table$AATMS_ssGSEA[aatms_idx]
  )),
  stringsAsFactors = FALSE
)

write_tsv29(random_manifest, file.path(paths29$results, "random_29gene_set_manifest.tsv"))
write_tsv29(random_summary, file.path(paths29$results, "random_29gene_specificity_detail.tsv"))
write_tsv29(benchmark_summary, file.path(paths29$results, "random_29gene_specificity_summary.tsv"))
write_tsv29(global_summary, file.path(paths29$results, "global_C8_max_null_29gene_summary.tsv"))
write_tsv29(recompute_check, file.path(paths29$audit, "random_29gene_recompute_check.tsv"))
save(random_sets, random_manifest, score_mat, rho_matrix, random_summary, benchmark_summary,
  global_summary, recompute_check, top_signature, top30,
  file = file.path(paths29$derived, "random_and_global_null_29gene.RData"))
writeLines(capture.output(sessionInfo()),
  file.path(paths29$logs, "sessionInfo_05_random_and_global_null_29gene.txt"), useBytes = TRUE)
cat("PASS: 1 observed plus", n_random29, "matched random 29-gene sets across 138 strict C8 signatures\n")
