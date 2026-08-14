# Re-score the locked GSE222315 compact Seurat object without redoing QC/integration.

source(file.path("scripts", "00_config.R"), encoding = "UTF-8")
use_project_library29()

required <- c("Seurat", "SeuratObject", "UCell", "Matrix", "data.table", "ggplot2")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))

object_path <- file.path(workspace_root, "paper_inputs_enriched", "GSE222315_single_cell_formal",
  "objects", "GSE222315_seurat_harmony_AATMS_compact_20260629.rds")
if (!file.exists(object_path)) stop("Missing compact Seurat object: ", object_path)
obj <- readRDS(object_path)
if (!inherits(obj, "Seurat")) stop("Input is not a Seurat object")
if (!"RNA" %in% names(obj@assays)) stop("RNA assay missing")
required_meta <- c("sample_id", "patient_id", "tissue", "broad_cell_type")
if (length(setdiff(required_meta, colnames(obj@meta.data)))) {
  stop("Compact object lacks required fixed annotations: ",
    paste(setdiff(required_meta, colnames(obj@meta.data)), collapse = ";"))
}

get_assay_data29 <- function(object, assay, layer) {
  tryCatch(SeuratObject::GetAssayData(object = object, assay = assay, layer = layer),
    error = function(e) SeuratObject::GetAssayData(object = object, assay = assay, slot = layer))
}
safe_mean_local <- function(x) if (!length(x) || all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
safe_median_local <- function(x) if (!length(x) || all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)

feature_base_symbol <- toupper(sub("(-dup|_dup)[0-9]+$", "", rownames(obj[["RNA"]])))
aatms_features <- rownames(obj[["RNA"]])[feature_base_symbol %in% genes29]
detected_symbols <- unique(feature_base_symbol[feature_base_symbol %in% genes29])
gene_status <- data.frame(
  locked_gene = genes29,
  detected_in_RNA_assay = genes29 %in% detected_symbols,
  matching_RNA_features = vapply(genes29, function(g) {
    paste(rownames(obj[["RNA"]])[feature_base_symbol == g], collapse = ";")
  }, character(1)),
  stringsAsFactors = FALSE)
if (!length(aatms_features)) stop("No locked 29-gene feature detected")

set.seed(20260629L)
before_add <- colnames(obj@meta.data)
obj <- Seurat::AddModuleScore(object = obj, features = list(aatms_features), assay = "RNA",
  name = "AATMS29_AddModuleScore", search = FALSE, seed = 1L)
new_add <- setdiff(colnames(obj@meta.data), before_add)
add_col <- grep("^AATMS29_AddModuleScore", new_add, value = TRUE)[1]
if (is.na(add_col)) stop("AddModuleScore column not created")

before_ucell <- colnames(obj@meta.data)
obj <- UCell::AddModuleScore_UCell(obj = obj, features = list(AATMS29 = aatms_features),
  assay = "RNA", slot = "counts", ncores = 1, chunk.size = 500, force.gc = TRUE,
  name = "_UCell")
new_ucell <- setdiff(colnames(obj@meta.data), before_ucell)
ucell_col <- grep("AATMS29.*UCell|UCell.*AATMS29", new_ucell, value = TRUE)[1]
if (is.na(ucell_col)) stop("UCell column not created")

rna_data <- get_assay_data29(obj, "RNA", "data")
rna_counts <- get_assay_data29(obj, "RNA", "counts")
obj$AATMS29_mean_log_normalized_expression <- as.numeric(
  Matrix::colMeans(rna_data[aatms_features, , drop = FALSE]))
obj$AATMS29_detected_gene_count <- as.numeric(
  Matrix::colSums(rna_counts[aatms_features, , drop = FALSE] > 0))
obj$AATMS29_any_gene_detected <- obj$AATMS29_detected_gene_count > 0

meta <- data.table::as.data.table(obj@meta.data, keep.rownames = "cell_id")
sample_celltype <- meta[, .(
  n_cells = .N,
  mean_AATMS29_AddModuleScore = safe_mean_local(get(add_col)),
  median_AATMS29_AddModuleScore = safe_median_local(get(add_col)),
  mean_AATMS29_UCell = safe_mean_local(get(ucell_col)),
  median_AATMS29_UCell = safe_median_local(get(ucell_col)),
  mean_AATMS29_log_normalized_expression = safe_mean_local(AATMS29_mean_log_normalized_expression),
  median_AATMS29_log_normalized_expression = safe_median_local(AATMS29_mean_log_normalized_expression),
  mean_AATMS29_detected_gene_count = safe_mean_local(AATMS29_detected_gene_count),
  fraction_any_AATMS29_gene_detected = mean(AATMS29_any_gene_detected, na.rm = TRUE)
), by = .(sample_id, patient_id, tissue, broad_cell_type)]

tissue_celltype <- sample_celltype[, .(
  n_sample_celltype_rows = .N,
  n_samples = data.table::uniqueN(sample_id),
  total_cells = sum(n_cells),
  mean_of_sample_mean_AddModuleScore = safe_mean_local(mean_AATMS29_AddModuleScore),
  median_of_sample_median_AddModuleScore = safe_median_local(median_AATMS29_AddModuleScore),
  mean_of_sample_mean_UCell = safe_mean_local(mean_AATMS29_UCell),
  median_of_sample_median_UCell = safe_median_local(median_AATMS29_UCell),
  mean_of_sample_mean_log_normalized_expression = safe_mean_local(mean_AATMS29_log_normalized_expression),
  mean_fraction_any_AATMS29_gene_detected = safe_mean_local(fraction_any_AATMS29_gene_detected)
), by = .(tissue, broad_cell_type)]

overall_celltype <- meta[, .(
  n_cells = .N,
  n_samples = data.table::uniqueN(sample_id),
  n_patients = data.table::uniqueN(patient_id),
  mean_AATMS29_AddModuleScore = safe_mean_local(get(add_col)),
  median_AATMS29_AddModuleScore = safe_median_local(get(add_col)),
  mean_AATMS29_UCell = safe_mean_local(get(ucell_col)),
  median_AATMS29_UCell = safe_median_local(get(ucell_col)),
  mean_AATMS29_log_normalized_expression = safe_mean_local(AATMS29_mean_log_normalized_expression),
  fraction_any_AATMS29_gene_detected = mean(AATMS29_any_gene_detected, na.rm = TRUE)
), by = .(broad_cell_type)]

cell_indices <- split(seq_len(ncol(obj)), obj$broad_cell_type)
gene_expression_by_celltype <- data.table::rbindlist(lapply(aatms_features, function(feature) {
  symbol <- toupper(sub("(-dup|_dup)[0-9]+$", "", feature))
  data.table::rbindlist(lapply(names(cell_indices), function(cell_type) {
    idx <- cell_indices[[cell_type]]
    counts_vec <- rna_counts[feature, idx]
    data.frame(feature_name = feature, gene_symbol = symbol, broad_cell_type = cell_type,
      n_cells = length(idx),
      mean_log_normalized_expression = Matrix::mean(rna_data[feature, idx, drop = FALSE]),
      mean_raw_count = Matrix::mean(rna_counts[feature, idx, drop = FALSE]),
      fraction_cells_count_gt0 = sum(counts_vec > 0) / length(idx), stringsAsFactors = FALSE)
  }))
}))

metadata_cols <- unique(c("cell_id", required_meta, "gsm_id", "main_cluster",
  "annotation_confidence", add_col, ucell_col, "AATMS29_mean_log_normalized_expression",
  "AATMS29_detected_gene_count", "AATMS29_any_gene_detected"))
metadata_cols <- intersect(metadata_cols, names(meta))
cell_metadata_path <- file.path(paths29$derived, "GSE222315_cell_metadata_AATMS29.tsv.gz")
data.table::fwrite(meta[, ..metadata_cols], file = cell_metadata_path, sep = "\t",
  quote = FALSE, na = "NA", compress = "gzip")

write_tsv29(gene_status, file.path(paths29$results, "GSE222315_AATMS29_gene_detection.tsv"))
write_tsv29(as.data.frame(sample_celltype), file.path(paths29$results, "GSE222315_sample_celltype_AATMS29.tsv"))
write_tsv29(as.data.frame(tissue_celltype), file.path(paths29$results, "GSE222315_tissue_celltype_AATMS29.tsv"))
write_tsv29(as.data.frame(overall_celltype), file.path(paths29$results, "GSE222315_overall_celltype_AATMS29.tsv"))
write_tsv29(as.data.frame(gene_expression_by_celltype),
  file.path(paths29$results, "GSE222315_AATMS29_gene_expression_by_celltype.tsv"))

plot_df <- as.data.frame(meta[, .(broad_cell_type, score = get(add_col))])
plot_df$broad_cell_type <- reorder(plot_df$broad_cell_type, plot_df$score, FUN = median, na.rm = TRUE)
p_box <- ggplot2::ggplot(plot_df, ggplot2::aes(broad_cell_type, score)) +
  ggplot2::geom_boxplot(outlier.shape = NA, fill = "#4C78A8", alpha = 0.75) +
  ggplot2::coord_flip() + ggplot2::theme_classic(base_size = 10) +
  ggplot2::labs(x = NULL, y = "29-gene AATMS AddModuleScore",
    title = "GSE222315: AATMS29 by broad cell type")
ggplot2::ggsave(file.path(paths29$figures, "GSE222315_AATMS29_by_celltype.png"), p_box,
  width = 7, height = 5.5, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(paths29$figures, "GSE222315_AATMS29_by_celltype.pdf"), p_box,
  width = 7, height = 5.5, bg = "white")
if ("umap" %in% names(obj@reductions)) {
  p_umap <- Seurat::FeaturePlot(obj, features = add_col, reduction = "umap") +
    ggplot2::ggtitle("GSE222315: 29-gene AATMS AddModuleScore")
  ggplot2::ggsave(file.path(paths29$figures, "GSE222315_UMAP_AATMS29.png"), p_umap,
    width = 7, height = 6, dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(paths29$figures, "GSE222315_UMAP_AATMS29.pdf"), p_umap,
    width = 7, height = 6, bg = "white")
}

object_summary <- data.frame(
  metric = c("cells", "samples", "patients", "broad_cell_types", "locked_genes",
    "detected_symbols", "missing_symbols", "RNA_features_used", "script_seed",
    "AddModuleScore_seed",
    "QC_integration_clustering_recomputed"),
  value = c(ncol(obj), length(unique(obj$sample_id)), length(unique(obj$patient_id)),
    length(unique(obj$broad_cell_type)), 29L, length(detected_symbols),
    paste(setdiff(genes29, detected_symbols), collapse = ";"), length(aatms_features),
    20260629L, 1L, FALSE),
  stringsAsFactors = FALSE)
write_tsv29(object_summary, file.path(paths29$audit, "GSE222315_AATMS29_object_summary.tsv"))
writeLines(capture.output(sessionInfo()), file.path(paths29$logs, "sessionInfo_09_single_cell_29gene.txt"),
  useBytes = TRUE)
cat("PASS: re-scored", ncol(obj), "cells using", length(detected_symbols), "of 29 symbols\n")
