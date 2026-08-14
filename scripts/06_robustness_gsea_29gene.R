# Scoring robustness and continuous AATMS-ranked GSEA.

source(file.path("scripts", "00_config.R"), encoding = "UTF-8")
use_project_library29()

required <- c("GSVA", "fgsea", "ggplot2")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))

score_rdata <- file.path(paths29$derived, "TCGA_AATMS_29gene_scores.RData")
c8_rdata <- file.path(source_project_root, "data", "processed", "rebuild",
  "immune_aatms_analysis_C8_strict_immune_20260627.RData")
for (path in c(score_rdata, c8_rdata)) if (!file.exists(path)) stop("Missing input: ", path)
load(score_rdata)
c8_env <- new.env(parent = emptyenv()); load(c8_rdata, envir = c8_env)
strict_gene_sets <- get("strict_gene_sets", envir = c8_env)
robust_seed <- 20260627L

mean_z_set_score29 <- function(expr, genes) {
  genes <- toupper(genes)
  if (!all(genes %in% rownames(expr))) stop("Score genes missing from expression matrix")
  mat <- expr[genes, , drop = FALSE]
  z <- t(apply(mat, 1, safe_scale29))
  colMeans(z, na.rm = TRUE)
}

expr_primary_z2 <- t(apply(expr_symbol[genes29, , drop = FALSE], 1, safe_scale29))
mean_z <- colMeans(expr_primary_z2, na.rm = TRUE)
pca <- stats::prcomp(t(expr_primary_z2), center = FALSE, scale. = FALSE)
pca_pc1 <- as.numeric(pca$x[, 1])
primary_idx <- match(colnames(expr_symbol), score_table$matrix_col_id)
if (anyNA(primary_idx)) stop("Cannot align primary TCGA scores")
primary_ssgsea <- score_table$AATMS_ssGSEA[primary_idx]
if (stats::cor(pca_pc1, primary_ssgsea, method = "spearman") < 0) {
  pca_pc1 <- -pca_pc1
}
gsva_param <- GSVA::gsvaParam(exprData = expr_symbol,
  geneSets = list(AATMS_29_RULE_CORRECTED = genes29), minSize = 1, maxSize = Inf,
  kcdf = "Gaussian")
gsva_score <- as.numeric(GSVA::gsva(gsva_param, verbose = FALSE)[1, colnames(expr_symbol)])

score_methods <- data.frame(
  matrix_col_id = colnames(expr_symbol),
  case_id_12 = score_table$case_id_12[primary_idx],
  ssGSEA = primary_ssgsea,
  mean_z_score = mean_z[colnames(expr_symbol)],
  PCA_PC1_aligned = pca_pc1,
  GSVA = gsva_score,
  stringsAsFactors = FALSE)
method_names <- c("ssGSEA", "mean_z_score", "PCA_PC1_aligned", "GSVA")
method_pairs <- utils::combn(method_names, 2, simplify = FALSE)
score_comparison <- do.call(rbind, lapply(method_pairs, function(pair) {
  z <- safe_cor29(score_methods[[pair[1]]], score_methods[[pair[2]]], "spearman")
  data.frame(method_1 = pair[1], method_2 = pair[2], test = "Spearman correlation",
    n = z["n"], rho = z["estimate"], p_value = z["p_value"], status = "run",
    stringsAsFactors = FALSE)
}))

loo <- do.call(rbind, lapply(genes29, function(gene) {
  genes <- setdiff(genes29, gene)
  z <- safe_cor29(primary_ssgsea, mean_z_set_score29(expr_symbol, genes), "spearman")
  data.frame(removed_gene = gene, remaining_gene_count = length(genes),
    comparison_to_primary = "leave_one_gene_out_mean_z_vs_primary_ssGSEA",
    n = z["n"], rho = z["estimate"], p_value = z["p_value"], stringsAsFactors = FALSE)
}))

set.seed(robust_seed)
bootstrap_n <- 500L
bootstrap <- do.call(rbind, lapply(seq_len(bootstrap_n), function(i) {
  sampled <- sample(genes29, length(genes29), replace = TRUE)
  z <- safe_cor29(primary_ssgsea, mean_z_set_score29(expr_symbol, sampled), "spearman")
  data.frame(bootstrap_id = i, gene_count = length(sampled),
    unique_gene_count = length(unique(sampled)), rho_with_primary_ssGSEA = z["estimate"],
    p_value = z["p_value"], random_seed = robust_seed, stringsAsFactors = FALSE)
}))

all_strict_immune_genes <- unique(toupper(unlist(strict_gene_sets, use.names = FALSE)))
immune_overlap_genes <- intersect(genes29, all_strict_immune_genes)
macrophage_like <- c("TNF", "IL6", "IL1B", "CCL2", "CCL3", "CCL4", "CSF1", "CD14",
  "CD68", "LST1", "LYZ", "FCGR3A", "FCGR2A", "AIF1", "TYROBP")
nonimmune_sets <- list(
  excluding_immune_C8_overlap_genes = setdiff(genes29, immune_overlap_genes),
  excluding_macrophage_marker_like_genes = setdiff(genes29, intersect(genes29, macrophage_like))
)
nonimmune_sensitivity <- do.call(rbind, lapply(names(nonimmune_sets), function(name) {
  genes <- nonimmune_sets[[name]]
  z <- safe_cor29(primary_ssgsea, mean_z_set_score29(expr_symbol, genes), "spearman")
  data.frame(sensitivity_name = name, removed_gene_count = length(setdiff(genes29, genes)),
    removed_genes = paste(setdiff(genes29, genes), collapse = ";"),
    remaining_gene_count = length(genes), scoring_method = "mean z-score",
    comparison_to_primary = "Spearman correlation with primary 29-gene ssGSEA",
    n = z["n"], rho = z["estimate"], p_value = z["p_value"], stringsAsFactors = FALSE)
}))

write_tsv29(score_methods, file.path(paths29$results, "AATMS29_scoring_method_scores.tsv"))
write_tsv29(score_comparison, file.path(paths29$results, "AATMS29_scoring_method_comparison.tsv"))
write_tsv29(loo, file.path(paths29$results, "AATMS29_leave_one_gene_out.tsv"))
write_tsv29(bootstrap, file.path(paths29$results, "AATMS29_bootstrap_stability.tsv"))
write_tsv29(nonimmune_sensitivity, file.path(paths29$results, "AATMS29_nonimmune_sensitivity.tsv"))

# All detected genes are ranked by Spearman rho with the continuous primary score.
rank_stats <- apply(expr_symbol, 1, function(x) {
  stats::cor(primary_ssgsea, x, method = "spearman", use = "complete.obs")
})
rank_stats <- sort(rank_stats[is.finite(rank_stats)], decreasing = TRUE)
rank_table <- data.frame(gene_symbol = names(rank_stats),
  spearman_rho_with_AATMS29 = as.numeric(rank_stats), stringsAsFactors = FALSE)
write_tsv29(rank_table, file.path(paths29$results, "AATMS29_ranked_gene_list.rnk"))

prepare_pathways29 <- function(msig_df, filter_expr = rep(TRUE, nrow(msig_df))) {
  df <- msig_df[filter_expr & !is.na(filter_expr), , drop = FALSE]
  gene_col <- if ("db_gene_symbol" %in% names(df)) "db_gene_symbol" else "gene_symbol"
  sets <- split(toupper(df[[gene_col]]), df$gs_name)
  lapply(sets, function(x) unique(x[!is.na(x) & nzchar(x)]))
}

run_fgsea29 <- function(pathways, label) {
  pathways <- lapply(pathways, function(x) intersect(x, names(rank_stats)))
  pathways <- pathways[lengths(pathways) >= 15L & lengths(pathways) <= 500L]
  if (!length(pathways)) return(data.frame())
  set.seed(robust_seed)
  fg <- suppressWarnings(fgsea::fgsea(pathways = pathways, stats = rank_stats,
    minSize = 15, maxSize = 500))
  fg <- as.data.frame(fg)
  if ("leadingEdge" %in% names(fg)) {
    fg$leadingEdge <- vapply(fg$leadingEdge, function(x) paste(x, collapse = ";"), character(1))
  }
  fg$collection <- label
  fg$ranking <- "Spearman rho of each detected gene with continuous AATMS29 ssGSEA"
  fg <- fg[order(fg$padj, -abs(fg$NES), fg$pathway), ]
  rownames(fg) <- NULL
  fg
}

msig_root <- file.path(source_project_root, "data", "raw", "external", "msigdbr_cache", "R", "msigdbr")
h_df <- readRDS(file.path(msig_root, "msigdb.2026.1.Hs.H.rds"))
c2_df <- readRDS(file.path(msig_root, "msigdb.2026.1.Hs.C2.rds"))
c5_df <- readRDS(file.path(msig_root, "msigdb.2026.1.Hs.C5.rds"))
hallmark <- run_fgsea29(prepare_pathways29(h_df), "Hallmark")
reactome <- run_fgsea29(prepare_pathways29(c2_df,
  grepl("REACTOME", c2_df$gs_subcollection, ignore.case = TRUE) |
    grepl("^REACTOME_", c2_df$gs_name)), "Reactome")
go_bp <- run_fgsea29(prepare_pathways29(c5_df, c5_df$gs_subcollection == "GO:BP"), "GO_BP")
kegg <- run_fgsea29(prepare_pathways29(c2_df,
  grepl("KEGG", c2_df$gs_subcollection, ignore.case = TRUE) |
    grepl("^KEGG_", c2_df$gs_name)), "KEGG")

gsea_list <- list(Hallmark = hallmark, Reactome = reactome, GO_BP = go_bp, KEGG = kegg)
for (name in names(gsea_list)) {
  fg <- gsea_list[[name]]
  write_tsv29(fg, file.path(paths29$results, paste0("AATMS29_", name, "_GSEA.tsv")))
  if (nrow(fg)) {
    top <- fg[seq_len(min(20L, nrow(fg))), , drop = FALSE]
    top$pathway <- factor(top$pathway, levels = rev(top$pathway))
    p <- ggplot2::ggplot(top, ggplot2::aes(pathway, NES, fill = NES > 0)) +
      ggplot2::geom_col(width = 0.75) + ggplot2::coord_flip() +
      ggplot2::scale_fill_manual(values = c("TRUE" = "#B91C1C", "FALSE" = "#374151"),
        guide = "none") + ggplot2::theme_bw(base_size = 8) +
      ggplot2::labs(x = "Gene set", y = "Normalized enrichment score",
        title = paste(name, "GSEA top terms"))
    ggplot2::ggsave(file.path(paths29$figures, paste0("AATMS29_", name, "_GSEA_top.png")),
      p, width = 8.5, height = 6.5, dpi = 300, bg = "white")
    ggplot2::ggsave(file.path(paths29$figures, paste0("AATMS29_", name, "_GSEA_top.pdf")),
      p, width = 8.5, height = 6.5, bg = "white")
  }
}

gsea_summary <- do.call(rbind, lapply(names(gsea_list), function(name) {
  fg <- gsea_list[[name]]
  if (!nrow(fg)) return(data.frame(collection = name, eligible_sets = 0L,
    FDR_lt_0_05 = 0L, top_pathway = NA_character_, top_NES = NA_real_, top_FDR = NA_real_))
  data.frame(collection = name, eligible_sets = nrow(fg), FDR_lt_0_05 = sum(fg$padj < 0.05),
    top_pathway = fg$pathway[1], top_NES = fg$NES[1], top_FDR = fg$padj[1],
    stringsAsFactors = FALSE)
}))
robustness_summary <- data.frame(
  metric = c("primary_gene_count", "score_methods_compared", "LOO_runs", "bootstrap_runs",
    "bootstrap_seed", "LOO_min_rho", "bootstrap_median_rho", "bootstrap_q05_rho",
    "genes_overlapping_any_strict_C8", "macrophage_marker_like_overlap"),
  value = c(29L, length(method_names), nrow(loo), nrow(bootstrap), robust_seed,
    min(loo$rho), median(bootstrap$rho_with_primary_ssGSEA),
    stats::quantile(bootstrap$rho_with_primary_ssGSEA, 0.05),
    paste(immune_overlap_genes, collapse = ";"),
    paste(intersect(genes29, macrophage_like), collapse = ";")), stringsAsFactors = FALSE)
write_tsv29(gsea_summary, file.path(paths29$results, "AATMS29_GSEA_summary.tsv"))
write_tsv29(robustness_summary, file.path(paths29$results, "AATMS29_robustness_summary.tsv"))
save(score_methods, score_comparison, loo, bootstrap, nonimmune_sensitivity, rank_stats,
  hallmark, reactome, go_bp, kegg, gsea_summary, robustness_summary,
  file = file.path(paths29$derived, "robustness_GSEA_29gene.RData"))
writeLines(capture.output(sessionInfo()), file.path(paths29$logs, "sessionInfo_06_robustness_GSEA_29gene.txt"),
  useBytes = TRUE)
cat("PASS: robustness and four-collection continuous GSEA completed\n")
