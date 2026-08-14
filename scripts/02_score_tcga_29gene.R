# Recalculate TCGA-BLCA AATMS using the locked 29-gene panel.

source(file.path("scripts", "00_config.R"), encoding = "UTF-8")

required <- c("GSVA", "matrixStats")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))

input_rdata <- file.path(source_project_root, "data", "processed", "rebuild", "expression_tmm_logcpm_20260626.RData")
if (!file.exists(input_rdata)) stop("Missing expression input: ", input_rdata)
load(input_rdata)
needed <- c("logCPM_tmm", "symbol_table", "primary_one")
absent <- needed[!vapply(needed, exists, logical(1))]
if (length(absent)) stop("Expression RData missing: ", paste(absent, collapse = ", "))

expr_symbol <- make_symbol_matrix29(logCPM_tmm, symbol_table)
missing_genes <- setdiff(genes29, rownames(expr_symbol))
if (length(missing_genes)) stop("29-gene panel missing from TCGA matrix: ", paste(missing_genes, collapse = ";"))

param <- GSVA::ssgseaParam(
  exprData = expr_symbol,
  geneSets = list(AATMS_29_RULE_CORRECTED = genes29),
  minSize = 1,
  maxSize = Inf,
  alpha = 0.25,
  normalize = TRUE
)
ssgsea_scores <- GSVA::gsva(param, verbose = FALSE)

expr_primary <- expr_symbol[genes29, , drop = FALSE]
gene_means <- rowMeans(expr_primary, na.rm = TRUE)
gene_sds <- matrixStats::rowSds(expr_primary, na.rm = TRUE)
if (any(!is.finite(gene_sds) | gene_sds == 0)) stop("Zero/invalid SD in 29-gene expression")
expr_primary_z <- sweep(sweep(expr_primary, 1, gene_means, "-"), 1, gene_sds, "/")
mean_zscore <- colMeans(expr_primary_z, na.rm = TRUE)

sample_ids <- colnames(expr_symbol)
idx <- match(sample_ids, primary_one$matrix_col_id)
if (anyNA(idx)) idx <- match(sample_ids, primary_one$sample_id)
if (anyNA(idx)) stop("Could not align all TCGA samples to primary_one")
sample_map <- primary_one[idx, , drop = FALSE]

score_table <- data.frame(
  matrix_col_id = sample_ids,
  sample_id = sample_map$sample_id,
  case_id_12 = sample_map$case_id_12,
  sample_type = sample_map$sample_type,
  barcode_sample_type_label = sample_map$barcode_sample_type_label,
  AATMS_ssGSEA = as.numeric(ssgsea_scores["AATMS_29_RULE_CORRECTED", sample_ids]),
  AATMS_mean_zscore = as.numeric(mean_zscore[sample_ids]),
  AATMS_ssGSEA_sd = safe_scale29(ssgsea_scores["AATMS_29_RULE_CORRECTED", sample_ids]),
  AATMS_mean_zscore_sd = safe_scale29(mean_zscore[sample_ids]),
  primary_gene_set = "AATMS_29_RULE_CORRECTED",
  primary_gene_count = 29L,
  stringsAsFactors = FALSE
)
if (nrow(score_table) != 406L || anyDuplicated(score_table$case_id_12)) stop("Unexpected TCGA cohort flow")
if (anyNA(score_table$AATMS_ssGSEA) || anyNA(score_table$AATMS_mean_zscore)) stop("Missing AATMS score")

symbol_upper <- toupper(symbol_table$gene_name)
selected_source_row <- vapply(genes29, function(gene) {
  idx <- which(!is.na(symbol_upper) & symbol_upper == gene)
  if (length(idx) == 0L) stop("No source expression row for: ", gene)
  idx[which.max(symbol_table$mean_logCPM[idx])]
}, integer(1))

gene_manifest <- data.frame(
  primary_gene_rank_29 = seq_along(genes29),
  gene_symbol = genes29,
  matched_gene_id = symbol_table$gene_id[selected_source_row],
  mean_logCPM = symbol_table$mean_logCPM[selected_source_row],
  used_in_primary_AATMS = TRUE,
  stringsAsFactors = FALSE
)

score_summary <- data.frame(
  metric = c("samples_scored", "unique_cases", "primary_gene_count", "missing_genes",
    "ssgsea_method", "ssgsea_alpha", "ssgsea_normalize", "ssgsea_min_size",
    "sensitivity_score", "AATMS_ssGSEA_min", "AATMS_ssGSEA_median", "AATMS_ssGSEA_max",
    "AATMS_mean_zscore_min", "AATMS_mean_zscore_median", "AATMS_mean_zscore_max"),
  value = c(nrow(score_table), length(unique(score_table$case_id_12)), length(genes29),
    length(missing_genes), "GSVA::ssgseaParam + GSVA::gsva", 0.25, TRUE, 1,
    "mean gene-wise z-score", min(score_table$AATMS_ssGSEA), median(score_table$AATMS_ssGSEA),
    max(score_table$AATMS_ssGSEA), min(score_table$AATMS_mean_zscore),
    median(score_table$AATMS_mean_zscore), max(score_table$AATMS_mean_zscore)),
  stringsAsFactors = FALSE
)

write_tsv29(score_table, file.path(paths29$results, "TCGA_AATMS_29gene_scores.tsv"))
write_tsv29(gene_manifest, file.path(paths29$results, "TCGA_AATMS_29gene_manifest.tsv"))
write_tsv29(score_summary, file.path(paths29$results, "TCGA_AATMS_29gene_score_summary.tsv"))
save(score_table, gene_manifest, score_summary, genes29, expr_symbol, expr_primary,
  expr_primary_z, ssgsea_scores, mean_zscore,
  file = file.path(paths29$derived, "TCGA_AATMS_29gene_scores.RData"))
writeLines(capture.output(sessionInfo()), file.path(paths29$logs, "sessionInfo_02_score_tcga_29gene.txt"), useBytes = TRUE)
cat("PASS: scored", nrow(score_table), "TCGA samples with", length(genes29), "genes\n")
