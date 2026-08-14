#!/usr/bin/env Rscript

# Plot-only build for the study figures.
# This script reads aggregate outputs and single-cell summary scores. It
# does not fit models, recompute scores, regenerate random sets, or rerun GSEA.

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (!length(script_arg)) stop("Cannot determine script path")
script_path <- normalizePath(sub("^--file=", "", script_arg[[1]]), winslash = "/", mustWork = TRUE)
project_root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
input_root <- Sys.getenv("AATMS_INPUT_ROOT", unset = file.path(project_root, "external_inputs"))
project_lib <- Sys.getenv("AATMS_R_LIB", unset = file.path(input_root, "BLCA_AATMS_Study", "R_packages"))
if (dir.exists(project_lib)) .libPaths(unique(c(project_lib, .libPaths())))
required <- c("data.table", "ggplot2", "patchwork", "scales", "stringr",
              "svglite", "ragg", "SeuratObject")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
out_root <- file.path(project_root, "figures")
main_dir <- file.path(out_root, "main")
supp_dir <- file.path(out_root, "supplementary")
source_dir <- file.path(project_root, "figure_source_data")
dir.create(main_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

read_tsv <- function(name) {
  path <- file.path(project_root, "results", name)
  if (!file.exists(path)) stop("Missing aggregate result: ", path)
  data.table::fread(path, sep = "\t", header = TRUE, na.strings = c("NA", ""))
}
write_source <- function(x, name) {
  data.table::fwrite(x, file.path(source_dir, name), sep = "\t", quote = FALSE, na = "NA")
}
assert_close <- function(actual, expected, label, tol = 1e-10) {
  if (length(actual) != length(expected) || any(!is.finite(actual)) ||
      any(abs(actual - expected) > tol)) {
    stop("Value mismatch for ", label, ": ", paste(actual, collapse = ", "))
  }
}
fmt_p <- function(x) {
  ifelse(x < 0.001, format(x, scientific = TRUE, digits = 2), sprintf("%.3f", x))
}
theme_pub <- function(base_size = 9) {
  ggplot2::theme_classic(base_size = base_size, base_family = "Arial") +
    ggplot2::theme(
      text = ggplot2::element_text(colour = "#17202A"),
      axis.text = ggplot2::element_text(colour = "#17202A"),
      axis.title = ggplot2::element_text(colour = "#17202A"),
      plot.title = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_text(size = base_size - 0.5, margin = ggplot2::margin(b = 4)),
      plot.tag = ggplot2::element_text(face = "bold", size = base_size + 2),
      plot.tag.position = c(0.01, 0.99),
      legend.title = ggplot2::element_text(size = base_size - 0.5),
      legend.text = ggplot2::element_text(size = base_size - 0.7),
      plot.margin = ggplot2::margin(7, 8, 7, 7)
    )
}
save_figure <- function(plot, stem, width_mm = 183, height_mm = 160) {
  base <- file.path(if (grepl("^Figure", stem)) main_dir else supp_dir, stem)
  ggplot2::ggsave(paste0(base, ".pdf"), plot, width = width_mm, height = height_mm,
                  units = "mm", device = grDevices::cairo_pdf, bg = "white")
  svglite::svglite(paste0(base, ".svg"), width = width_mm / 25.4, height = height_mm / 25.4)
  print(plot); grDevices::dev.off()
  ggplot2::ggsave(paste0(base, ".png"), plot, width = width_mm, height = height_mm,
                  units = "mm", dpi = 600, device = ragg::agg_png, bg = "white")
  ggplot2::ggsave(paste0(base, ".tiff"), plot, width = width_mm, height = height_mm,
                  units = "mm", dpi = 600, device = ragg::agg_tiff,
                  compression = "lzw", bg = "white")
}

# ---------------------------------------------------------------------------
# Figure 1: locked marker panels and locked deconvolution model outputs.
# ---------------------------------------------------------------------------
marker <- read_tsv("TCGA_AATMS_29gene_marker_correlations.tsv")
panel_ids <- c("EMT_markers", "stroma_CAF_markers", "inflammatory_pathway_markers",
               "luminal_markers", "antigen_presentation_markers", "basal_squamous_markers")
panel_labels <- c("EMT", "Stromal/CAF", "Inflammation\u2020", "Luminal", "Antigen presentation", "Basal/squamous")
panel <- marker[feature_type == "predefined_marker_set_score" & marker_set %in% panel_ids]
panel <- panel[match(panel_ids, marker_set)]
panel[, display_label := panel_labels]
assert_close(panel$spearman_rho, c(0.601203173616967, 0.578957909992393, 0.489839503632607,
                          -0.373581552891898, 0.366091035056552, 0.1034834207248),
             "Figure 1a marker correlations")
panel_source <- panel[, .(panel_id = marker_set, display_label, n, spearman_rho,
                           p_value, FDR_BH, requested_gene_count = requested_genes,
                           detected_gene_count = available_genes,
                           detected_genes = available_gene_symbols)]
panel_source[, `:=`(
  overlap_count_with_AATMS = data.table::fifelse(panel_id == "inflammatory_pathway_markers", 1L, 0L),
  overlapping_genes = data.table::fifelse(panel_id == "inflammatory_pathway_markers", "TNF", "")
)]
write_source(panel_source, "Figure1a_marker_panels_source_data_v5_0.tsv")

deconv <- read_tsv("TCGA_AATMS_29gene_ESTIMATE_quanTIseq_associations.tsv")
base_targets <- c("estimate__stroma.score", "estimate__immune.score", "estimate__tumor.purity",
                  "quantiseq__Macrophages.M1", "quantiseq__Macrophages.M2")
base_models <- deconv[outcome_score %in% base_targets & adjustment_added == "none"]
base_models <- base_models[match(base_targets, outcome_score)]
if (nrow(base_models) != 5L) stop("Expected five Figure 1 base models")
assert_close(base_models$beta_AATMS_z,
  c(532.722445894389, 366.942915382682, -0.0536123139167999,
    0.0116162572399961, 0.0100085914295853), "Figure 1b-d coefficients")
base_models[, `:=`(CI_lower95 = beta_AATMS_z - 1.96 * se,
                   CI_upper95 = beta_AATMS_z + 1.96 * se)]
base_models[, display_label := c("Stromal score", "Immune score", "Estimated tumor purity",
                                 "M1 macrophages", "M2 macrophages")]
write_source(base_models[, .(outcome_score, display_label, n, beta_per_1SD_AATMS = beta_AATMS_z,
                              SE = se, CI_lower95, CI_upper95, p_value, FDR_BH,
                              adjustment_added, model, source_script)],
             "Figure1b_d_deconvolution_source_data_v5_0.tsv")

panel[, ypos := data.table::frank(spearman_rho, ties.method = "first")]
p1a_dot <- ggplot2::ggplot(panel, ggplot2::aes(x = spearman_rho, y = ypos)) +
  ggplot2::geom_vline(xintercept = 0, linewidth = 0.35, colour = "#7F8C8D") +
  ggplot2::geom_segment(ggplot2::aes(x = 0, xend = spearman_rho, yend = ypos),
                        linewidth = 0.8, colour = "#9AB6C8") +
  ggplot2::geom_point(size = 2.5, colour = "#21618C") +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%+.3f", spearman_rho)), hjust = ifelse(panel$spearman_rho >= 0, 1.25, -0.25),
                     size = 2.6, family = "Arial") +
  ggplot2::scale_y_continuous(breaks = panel$ypos, labels = panel$display_label,
                              limits = c(0.5, max(panel$ypos) + 0.5)) +
  ggplot2::coord_cartesian(xlim = c(-0.48, 0.72), clip = "off") +
  ggplot2::labs(x = "Spearman \u03c1", y = NULL, tag = "a") + theme_pub() +
  ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8.2))
p1a_fdr <- ggplot2::ggplot(panel, ggplot2::aes(x = 0, y = ypos,
                                                label = paste0("FDR ", fmt_p(FDR_BH)))) +
  ggplot2::geom_text(hjust = 0, size = 2.4, family = "Arial", colour = "#34495E") +
  ggplot2::scale_y_continuous(limits = c(0.5, max(panel$ypos) + 0.5)) +
  ggplot2::coord_cartesian(xlim = c(0, 1), clip = "off") +
  ggplot2::theme_void(base_family = "Arial") +
  ggplot2::theme(plot.margin = ggplot2::margin(7, 6, 26, 0))
p1a <- p1a_dot | p1a_fdr
p1a <- p1a + patchwork::plot_layout(widths = c(0.72, 0.28))

coef_panel <- function(d, xlab, tag, digits = 1) {
  d <- data.table::copy(d)
  d[, ypos := seq_len(.N)]
  ggplot2::ggplot(d, ggplot2::aes(x = beta_AATMS_z, y = ypos)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.35, colour = "#7F8C8D") +
    ggplot2::geom_segment(ggplot2::aes(x = CI_lower95, xend = CI_upper95, yend = ypos),
                          linewidth = 0.8, colour = "#4F6D7A") +
    ggplot2::geom_point(size = 2.6, colour = "#C44E52") +
    ggplot2::scale_y_continuous(breaks = d$ypos, labels = d$display_label,
                                limits = c(0.5, max(d$ypos) + 0.5)) +
    ggplot2::labs(x = xlab, y = NULL, tag = tag) + theme_pub() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8.1))
}
p1b <- coef_panel(base_models[1:2], "\u03b2 per 1-SD higher AATMS", "b")
p1c <- coef_panel(base_models[3], "\u03b2 per 1-SD higher AATMS", "c")
p1d <- coef_panel(base_models[4:5], "\u03b2 per 1-SD higher AATMS", "d")
fig1 <- (patchwork::wrap_elements(full = p1a) | p1b) / (p1c | p1d) +
  patchwork::plot_layout(widths = c(1.2, 0.8))
save_figure(fig1, "Figure1_molecular_stromal_context_v5_0", 183, 160)

# ---------------------------------------------------------------------------
# Figure 2: locked C8 correlations and locked empirical null distributions.
# ---------------------------------------------------------------------------
c8 <- read_tsv("TCGA_29gene_C8_strict_Spearman.tsv")
top10 <- c8[1:10]
expected_names <- c(
  "LAKE_ADULT_KIDNEY_C30_IMMUNE_CELLS_MACROPHAGES",
  "TRAVAGLINI_LUNG_IGSF21_DENDRITIC_CELL",
  "DESCARTES_MAIN_FETAL_MICROGLIA",
  "TRAVAGLINI_LUNG_CLASSICAL_MONOCYTE_CELL",
  "SU_HO_CONV_CENT_CHONDROSARCOMA_LEUKOCYTE_C0_M1_MACROPHAGE",
  "TRAVAGLINI_LUNG_EREG_DENDRITIC_CELL",
  "HE_LIM_SUN_FETAL_LUNG_C2_SPP1_POS_MACROPHAGE_CELL",
  "TRAVAGLINI_LUNG_MYELOID_DENDRITIC_TYPE_1_CELL",
  "AIZARANI_LIVER_C2_KUPFFER_CELLS_1",
  "AIZARANI_LIVER_C6_KUPFFER_CELLS_2")
if (!identical(top10$gs_name, expected_names)) stop("Locked C8 top-10 order changed")
top10[, display_label := c(
  "Lake adult kidney macrophages",
  "Travaglini lung IGSF21 dendritic cells",
  "Descartes fetal microglia",
  "Travaglini lung classical monocytes",
  "Su/Ho chondrosarcoma M1 macrophages",
  "Travaglini lung EREG dendritic cells",
  "He/Lim/Sun fetal lung SPP1+ macrophages",
  "Travaglini lung myeloid DC1",
  "Aizarani liver Kupffer cells 1",
  "Aizarani liver Kupffer cells 2")]
assert_close(top10$spearman_rho[1], 0.658755038065383, "Figure 2 observed rho")
write_source(top10[, .(rank = .I, full_MSigDB_name = gs_name, display_label, n,
                        rho = spearman_rho,
                        p_value, FDR_BH)], "Figure2a_C8_top10_source_data_v5_0.tsv")

null_detail <- read_tsv("random_29gene_specificity_detail.tsv")
if (nrow(null_detail) != 1001L) stop("Expected one observed plus 1000 random rows")
cond <- null_detail[score_type == "matched_random_29gene_set",
                    .(score_id, absolute_rho = abs(rho_top_signature))]
glob <- null_detail[score_type == "matched_random_29gene_set",
                    .(score_id, max_absolute_rho = global_max_abs_rho_all_138_strict_C8,
                      signature_at_max = signature_at_global_max)]
if (nrow(cond) != 1000L || nrow(glob) != 1000L) stop("Null distributions must contain 1000 random sets")
cond_q95 <- as.numeric(stats::quantile(cond$absolute_rho, 0.95, names = FALSE, type = 7))
glob_q95 <- as.numeric(stats::quantile(glob$max_absolute_rho, 0.95, names = FALSE, type = 7))
assert_close(cond_q95, 0.551178818765025, "conditional null q95")
assert_close(glob_q95, 0.629512270891581, "global null q95")
observed <- 0.658755038065383
if (sum(cond$absolute_rho >= observed) != 3L || sum(glob$max_absolute_rho >= observed) != 31L)
  stop("Null exceedance counts changed")
write_source(cond, "Figure2b_conditional_null_source_data_v5_0.tsv")
write_source(glob, "Figure2c_global_null_source_data_v5_0.tsv")

p2a <- ggplot2::ggplot(top10, ggplot2::aes(x = spearman_rho, y = reorder(display_label, spearman_rho))) +
  ggplot2::geom_segment(ggplot2::aes(x = 0, xend = spearman_rho, yend = reorder(display_label, spearman_rho)),
                        linewidth = 0.8, colour = "#9AB6C8") +
  ggplot2::geom_point(size = 2.5, colour = "#21618C") +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", spearman_rho)), hjust = -0.25,
                     size = 2.5, family = "Arial") +
  ggplot2::coord_cartesian(xlim = c(0, 0.72), clip = "off") +
  ggplot2::labs(x = "Spearman \u03c1", y = NULL, tag = "a") + theme_pub() +
  ggplot2::theme(axis.text.y = ggplot2::element_text(size = 7.6))

null_panel <- function(d, value_col, q95, tag, annotation) {
  ggplot2::ggplot(d, ggplot2::aes(x = .data[[value_col]])) +
    ggplot2::geom_histogram(bins = 34, fill = "#B8C9D6", colour = "white", linewidth = 0.2) +
    ggplot2::geom_vline(xintercept = observed, colour = "#B03A2E", linewidth = 0.8) +
    ggplot2::geom_vline(xintercept = q95, colour = "#1F618D", linewidth = 0.8, linetype = "dashed") +
    ggplot2::annotate("text", x = -Inf, y = Inf, label = annotation, hjust = -0.02, vjust = 1.15,
                      family = "Arial", size = 2.55, lineheight = 1.05) +
    ggplot2::labs(x = "Absolute Spearman \u03c1", y = "Random sets", tag = tag) + theme_pub()
}
p2b <- null_panel(cond, "absolute_rho", cond_q95, "b",
                  "Observed = 0.6588 (solid)\n95th percentile = 0.5512 (dashed)\n3/1000 exceeded; empirical P = 0.0040")
p2c <- null_panel(glob, "max_absolute_rho", glob_q95, "c",
                  "Observed = 0.6588 (solid)\n95th percentile = 0.6295 (dashed)\n31/1000 exceeded; empirical P = 0.0320")
fig2 <- p2a / (p2b | p2c) + patchwork::plot_layout(heights = c(1.25, 1))
save_figure(fig2, "Figure2_C8_null_distributions_v5_0", 183, 165)

# ---------------------------------------------------------------------------
# Figure 3: locked primary GEO analyses and locked clinical models.
# ---------------------------------------------------------------------------
geo <- read_tsv("external_C8_validation_primary_all_tumor_29gene.tsv")
top_sig <- expected_names[[1]]
geo_main <- geo[analysis_scope == "primary_only" & immune_signature == top_sig]
geo_order <- c("GSE120736", "GSE13507", "GSE31684", "GSE32894", "GSE48075", "GSE83586")
geo_main <- geo_main[match(geo_order, dataset_id)]
coverage <- read_tsv("external_GEO_manual_sample_category_rules_29gene.tsv")
geo_main <- merge(geo_main, coverage[, .(dataset_id, AATMS_gene_coverage_count)], by = "dataset_id", all.x = TRUE)
geo_main <- geo_main[match(geo_order, dataset_id)]
assert_close(geo_main$rho, c(0.643304518678397, 0.670034461571341, 0.554191161111277,
                             0.544684056337704, 0.609384921341769, 0.469293432504776),
             "Figure 3 GEO correlations")
write_source(geo_main[, .(dataset_id, platform, analysis_scope, n, rho, p_value,
                           FDR_BH_within_dataset_scope, AATMS_gene_coverage_count,
                           detected_signature_genes, immune_signature)],
             "Figure3a_GEO_directional_consistency_source_data_v5_0.tsv")

tcga_os <- read_tsv("TCGA_29gene_survival_cox_results.tsv")
tcga_row <- tcga_os[model_id == "primary_multivariable_AATMS_ssGSEA_per_1SD_age_gender_stage0I_merged" &
                    term == "AATMS_ssGSEA_sd"][1]
im_resp <- read_tsv("IMvigor210_binary_models_29gene.tsv")[endpoint == "RESPONDER"][1]
im_os <- read_tsv("IMvigor210_survival_model_29gene.tsv")[1]
clinical <- data.table::data.table(
  outcome = c("TCGA-BLCA adjusted OS", "IMvigor210 atezolizumab response", "IMvigor210 OS"),
  measure = c("HR", "OR", "HR"),
  estimate = c(tcga_row$HR, im_resp$OR_per_1SD, im_os$HR_per_1SD),
  lower = c(tcga_row$CI_lower, im_resp$CI_lower_Wald95, im_os$CI_lower95),
  upper = c(tcga_row$CI_upper, im_resp$CI_upper_Wald95, im_os$CI_upper95),
  p_value = c(tcga_row$p_value, im_resp$p_value_two_sided_Wald, im_os$p_value_two_sided_Wald),
  n = c(tcga_row$n, im_resp$n_complete, im_os$n),
  events = c(tcga_row$events, im_resp$events, im_os$events),
  event_label = c("deaths", "responders", "deaths")
)
if (any(clinical$estimate <= 0 | clinical$lower <= 0 | clinical$upper <= 0))
  stop("Log-scale clinical estimates and confidence limits must be positive")
assert_close(clinical$estimate, c(1.09391728580386, 0.948862863048399, 1.02699578456546),
             "Figure 3 clinical estimates")
write_source(clinical, "Figure3b_clinical_outcomes_source_data_v5_0.tsv")

geo_main[, ypos := rev(seq_len(.N))]
geo_main[, label := sprintf("n=%d; FDR %s; AATMS %d/29", n,
                            fmt_p(FDR_BH_within_dataset_scope), AATMS_gene_coverage_count)]
p3a_dot <- ggplot2::ggplot(geo_main, ggplot2::aes(x = rho, y = ypos)) +
  ggplot2::geom_vline(xintercept = 0, linewidth = 0.35, colour = "#7F8C8D") +
  ggplot2::geom_segment(ggplot2::aes(x = 0, xend = rho, yend = ypos),
                        linewidth = 0.8, colour = "#9AB6C8") +
  ggplot2::geom_point(size = 2.6, colour = "#21618C") +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", rho)), hjust = -0.25,
                     size = 2.5, family = "Arial") +
  ggplot2::scale_y_continuous(breaks = geo_main$ypos, labels = geo_main$dataset_id,
                              limits = c(0.5, max(geo_main$ypos) + 0.5)) +
  ggplot2::coord_cartesian(xlim = c(0, 0.73), clip = "off") +
  ggplot2::labs(x = "Spearman \u03c1", y = NULL, tag = "a") + theme_pub() +
  ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8.2))
p3a_text <- ggplot2::ggplot(geo_main, ggplot2::aes(x = 0, y = ypos, label = label)) +
  ggplot2::geom_text(hjust = 0, size = 2.45, family = "Arial", colour = "#34495E") +
  ggplot2::scale_y_continuous(limits = c(0.5, max(geo_main$ypos) + 0.5)) +
  ggplot2::coord_cartesian(xlim = c(0, 1), clip = "off") +
  ggplot2::theme_void(base_family = "Arial") +
  ggplot2::theme(plot.margin = ggplot2::margin(7, 8, 26, 0))
p3a <- p3a_dot | p3a_text
p3a <- p3a + patchwork::plot_layout(widths = c(0.58, 0.42))

clinical[, ypos := rev(seq_len(.N))]
clinical[, right_label := sprintf("%s %.3f (%.3f\u2013%.3f); P=%.3f\nn=%d; %s=%d",
                                   measure, estimate, lower, upper, p_value, n, event_label, events)]
p3b <- ggplot2::ggplot(clinical, ggplot2::aes(x = estimate, y = ypos, shape = measure)) +
  ggplot2::geom_vline(xintercept = 1, linewidth = 0.45, colour = "#7F8C8D", linetype = "dashed") +
  ggplot2::geom_segment(ggplot2::aes(x = lower, xend = upper, yend = ypos),
                        linewidth = 0.8, colour = "#4F6D7A") +
  ggplot2::geom_point(size = 2.7, colour = "#C44E52", fill = "white") +
  ggplot2::scale_shape_manual(values = c(HR = 16, OR = 17), name = "Effect measure") +
  ggplot2::scale_x_log10(breaks = c(0.7, 1.0, 1.4), limits = c(0.65, 1.5)) +
  ggplot2::scale_y_continuous(breaks = clinical$ypos, labels = clinical$outcome,
                              limits = c(0.5, max(clinical$ypos) + 0.5)) +
  ggplot2::geom_text(ggplot2::aes(x = 1.48, label = right_label), hjust = 1, size = 2.3,
                     lineheight = 0.95, family = "Arial", show.legend = FALSE) +
  ggplot2::labs(x = "Effect estimate per 1-SD higher AATMS (log scale)", y = NULL, tag = "b") +
  theme_pub() + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 7.6),
                               legend.position = "top")
fig3 <- p3a / p3b + patchwork::plot_layout(heights = c(1, 1.05))
save_figure(fig3, "Figure3_cross_cohort_clinical_v5_0", 183, 165)

# ---------------------------------------------------------------------------
# Supplementary Figure S1: unchanged locked top-20 rows, display-only styling.
# ---------------------------------------------------------------------------
gsea_names <- c(Hallmark = "AATMS29_Hallmark_GSEA.tsv",
                Reactome = "AATMS29_Reactome_GSEA.tsv",
                GO_BP = "AATMS29_GO_BP_GSEA.tsv",
                KEGG = "AATMS29_KEGG_GSEA.tsv")
clean_pathway <- function(x) {
  y <- sub("^(HALLMARK_|REACTOME_|GOBP_|GO_|KEGG_)", "", x)
  y <- gsub("_", " ", y, fixed = TRUE)
  y <- tools::toTitleCase(tolower(y))
  y <- gsub("Tnf", "TNF", y, fixed = TRUE)
  y <- gsub("Dna", "DNA", y, fixed = TRUE)
  y <- gsub("Rna", "RNA", y, fixed = TRUE)
  y <- gsub("Mapk", "MAPK", y, fixed = TRUE)
  y <- gsub("Mhc", "MHC", y, fixed = TRUE)
  stringr::str_wrap(y, width = 38)
}
gsea_top <- lapply(names(gsea_names), function(collection) {
  x <- read_tsv(gsea_names[[collection]])
  x <- x[order(padj, -abs(NES), pathway)]
  x <- x[1:min(20L, .N)]
  x[, `:=`(collection = collection, display_pathway = clean_pathway(pathway), display_rank = .I)]
  x
})
names(gsea_top) <- names(gsea_names)
gsea_source <- data.table::rbindlist(gsea_top, use.names = TRUE, fill = TRUE)
write_source(gsea_source, "Supplementary_Figure_S1_GSEA_top20_source_data_v5_0.tsv")
gsea_panel <- function(x, tag, collection_label) {
  x[, display_pathway := factor(display_pathway, levels = rev(display_pathway))]
  ggplot2::ggplot(x, ggplot2::aes(x = display_pathway, y = NES, fill = NES > 0)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.3, colour = "#7F8C8D") +
    ggplot2::geom_col(width = 0.72) + ggplot2::coord_flip(clip = "off") +
    ggplot2::scale_fill_manual(values = c(`TRUE` = "#B03A2E", `FALSE` = "#4D6473"), guide = "none") +
    ggplot2::labs(x = NULL, y = "Normalized enrichment score", subtitle = collection_label, tag = tag) +
    theme_pub(8.5) +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6.4, lineheight = 0.9),
                   axis.title.x = ggplot2::element_text(size = 7.6),
                   plot.subtitle = ggplot2::element_text(face = "bold", size = 8.5))
}
s1_panels <- list(
  gsea_panel(gsea_top$Hallmark, "a", "Hallmark"),
  gsea_panel(gsea_top$Reactome, "b", "Reactome"),
  gsea_panel(gsea_top$GO_BP, "c", "Gene Ontology Biological\nProcess"),
  gsea_panel(gsea_top$KEGG, "d", "KEGG"))
s1 <- (s1_panels[[1]] | s1_panels[[2]]) / (s1_panels[[3]] | s1_panels[[4]])
save_figure(s1, "Supplementary_Figure_S1_AATMS29_GSEA_v5_0", 183, 285)

# ---------------------------------------------------------------------------
# Supplementary Figure S2: locked per-cell scores and fixed UMAP; plot-only.
# ---------------------------------------------------------------------------
cell_path <- file.path(project_root, "data_derived", "GSE222315_cell_metadata_AATMS29.tsv.gz")
object_path <- file.path(input_root, "paper_inputs_enriched", "GSE222315_single_cell_formal",
                         "objects", "GSE222315_seurat_harmony_AATMS_compact_20260629.rds")
if (!file.exists(cell_path) || !file.exists(object_path)) stop("Missing locked GSE222315 plot input")
cells <- data.table::fread(cell_path, sep = "\t")
if (nrow(cells) != 89867L) stop("Locked GSE222315 cell count changed")
if (data.table::uniqueN(cells$sample_id) != 13L || data.table::uniqueN(cells$patient_id) != 9L)
  stop("Locked GSE222315 sample/patient count changed")
if (!identical(sort(unique(cells$tissue)), c("BCa", "NAT"))) stop("Unexpected tissue labels")
label_map <- c(
  Smooth_muscle_pericyte = "Smooth muscle/pericyte",
  Epithelial_malignant_like = "Epithelial/malignant-like",
  T_NK = "T/NK",
  B_plasma = "B/plasma",
  Fibroblast = "Fibroblast", Endothelial = "Endothelial", Myeloid = "Myeloid",
  Mast = "Mast", Cycling = "Cycling")
cells[, display_cell_type := unname(label_map[broad_cell_type])]
if (anyNA(cells$display_cell_type)) stop("Unmapped broad cell type labels")
score_col <- "AATMS29_AddModuleScore1"
order_levels <- cells[, .(median_score = stats::median(get(score_col), na.rm = TRUE)), by = display_cell_type][order(median_score)]$display_cell_type
cells[, display_cell_type := factor(display_cell_type, levels = order_levels)]

obj <- readRDS(object_path)
if (!"umap" %in% names(obj@reductions)) stop("Fixed UMAP not found")
emb <- data.table::as.data.table(SeuratObject::Embeddings(obj, reduction = "umap"), keep.rownames = "cell_id")
if (nrow(emb) != 89867L) stop("Fixed UMAP cell count changed")
umap_cols <- setdiff(names(emb), "cell_id")[1:2]
data.table::setnames(emb, umap_cols, c("UMAP_1", "UMAP_2"))
umap <- merge(emb, cells[, .(cell_id, score = get(score_col))], by = "cell_id", all.x = TRUE, sort = FALSE)
if (nrow(umap) != 89867L || anyNA(umap$score)) stop("Cell-score/UMAP alignment failed")

cell_summary <- cells[, .(
  n_cells = .N,
  n_samples = data.table::uniqueN(sample_id),
  n_patients = data.table::uniqueN(patient_id),
  median_AddModuleScore = stats::median(get(score_col), na.rm = TRUE),
  mean_AddModuleScore = mean(get(score_col), na.rm = TRUE)
), by = .(broad_cell_type, display_cell_type)]
write_source(cell_summary, "Supplementary_Figure_S2_celltype_summary_source_data_v5_0.tsv")
write_source(data.table::data.table(
  metric = c("cells", "samples", "patients", "tumor_samples", "adjacent_normal_samples",
             "AATMS_genes_detected", "score_recalculated", "UMAP_recomputed"),
  value = c("89867", "13", "9", "9", "4", "29/29", "FALSE", "FALSE")),
  "Supplementary_Figure_S2_plot_provenance_v5_0.tsv")

pS2a <- ggplot2::ggplot(cells, ggplot2::aes(x = display_cell_type, y = .data[[score_col]])) +
  ggplot2::geom_boxplot(outlier.shape = NA, fill = "#5B8DB8", alpha = 0.82, linewidth = 0.3) +
  ggplot2::coord_flip() +
  ggplot2::labs(x = NULL, y = "29-gene AATMS AddModuleScore", tag = "a") + theme_pub() +
  ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8.0))
pS2b <- ggplot2::ggplot(umap, ggplot2::aes(x = UMAP_1, y = UMAP_2, colour = score)) +
  ggplot2::geom_point(size = 0.12, alpha = 0.65, stroke = 0) +
  ggplot2::scale_colour_viridis_c(option = "C", name = "29-gene AATMS\nAddModuleScore") +
  ggplot2::labs(x = "UMAP 1", y = "UMAP 2", tag = "b") + theme_pub() +
  ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                 axis.text = ggplot2::element_blank(), legend.position = "right")
s2 <- pS2a | pS2b
save_figure(s2, "Supplementary_Figure_S2_GSE222315_AATMS29_v5_0", 183, 95)

cat("PASS: created three main figures and two supplementary figures from aggregate and configured external inputs\n")
