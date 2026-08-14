# Shared configuration for the 29-gene AATMS public analysis code.

find_script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit) == 0L) return(NA_character_)
  normalizePath(sub("^--file=", "", hit[1]), winslash = "/", mustWork = TRUE)
}

script_path <- find_script_path()
if (is.na(script_path)) {
  analysis_root <- normalizePath(".", winslash = "/", mustWork = TRUE)
} else {
  analysis_root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
}
input_root_env <- Sys.getenv("AATMS_INPUT_ROOT", unset = "")
input_root <- if (nzchar(input_root_env)) {
  normalizePath(input_root_env, winslash = "/", mustWork = TRUE)
} else {
  file.path(analysis_root, "external_inputs")
}
workspace_root <- input_root
source_project_root <- file.path(input_root, "BLCA_AATMS_Study")

paths29 <- list(
  root = analysis_root,
  external_inputs = input_root,
  source_project = source_project_root,
  config = file.path(analysis_root, "config"),
  scripts = file.path(analysis_root, "scripts"),
  derived = file.path(analysis_root, "data_derived"),
  results = file.path(analysis_root, "results"),
  figures = file.path(analysis_root, "figures"),
  logs = file.path(analysis_root, "logs"),
  audit = file.path(analysis_root, "audit"),
  docs = file.path(analysis_root, "docs"),
  manuscript = file.path(analysis_root, "manuscript")
)

invisible(lapply(paths29[c("derived", "results", "figures", "logs", "audit", "manuscript")], dir.create,
  recursive = TRUE, showWarnings = FALSE))

project_lib_env <- Sys.getenv("AATMS_R_LIB", unset = "")
project_lib <- if (nzchar(project_lib_env)) project_lib_env else file.path(source_project_root, "R_packages")
use_project_library29 <- function() {
  if (dir.exists(project_lib)) .libPaths(unique(c(project_lib, .libPaths())))
  invisible(.libPaths())
}

panel_file <- file.path(paths29$config, "AATMS_29genes.txt")
if (!file.exists(panel_file)) stop("Missing 29-gene panel: ", panel_file)
genes29 <- unique(trimws(readLines(panel_file, warn = FALSE, encoding = "UTF-8")))
genes29 <- genes29[nzchar(genes29)]
if (length(genes29) != 29L) stop("Expected exactly 29 genes; found ", length(genes29))
if ("ATF6" %in% genes29) stop("ATF6 is not part of the predefined 29-gene panel")
if (anyDuplicated(genes29)) stop("Duplicated symbols in the 29-gene panel")

run_date29 <- "20260811"
random_seed29 <- 20260702L
n_random29 <- 1000L

write_tsv29 <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE,
    fileEncoding = "UTF-8", na = "")
  invisible(path)
}

safe_scale29 <- function(x) {
  x <- as.numeric(x)
  s <- stats::sd(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(NA_real_, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / s)
}

safe_cor29 <- function(x, y, method = "spearman") {
  x <- as.numeric(x); y <- as.numeric(y)
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L || stats::sd(x[ok]) == 0 || stats::sd(y[ok]) == 0) {
    return(c(n = sum(ok), estimate = NA_real_, p_value = NA_real_))
  }
  z <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = method, exact = FALSE))
  c(n = sum(ok), estimate = unname(z$estimate), p_value = z$p.value)
}

make_symbol_matrix29 <- function(logCPM_tmm, symbol_table) {
  required <- c("gene_name", "mean_logCPM")
  missing <- setdiff(required, names(symbol_table))
  if (length(missing)) stop("symbol_table missing: ", paste(missing, collapse = ", "))
  if (nrow(logCPM_tmm) != nrow(symbol_table)) stop("Expression/symbol row mismatch")
  valid <- !is.na(symbol_table$gene_name) & symbol_table$gene_name != ""
  st <- symbol_table[valid, , drop = FALSE]
  ex <- logCPM_tmm[valid, , drop = FALSE]
  best <- integer(0); symbols <- character(0)
  for (sym in sort(unique(st$gene_name))) {
    idx <- which(st$gene_name == sym)
    best <- c(best, idx[which.max(st$mean_logCPM[idx])])
    symbols <- c(symbols, sym)
  }
  out <- ex[best, , drop = FALSE]
  rownames(out) <- toupper(symbols)
  out
}

rel_path29 <- function(path) {
  p <- normalizePath(path, winslash = "/", mustWork = FALSE)
  repo_prefix <- paste0(analysis_root, "/")
  input_prefix <- paste0(normalizePath(input_root, winslash = "/", mustWork = FALSE), "/")
  if (identical(p, analysis_root)) return(".")
  if (startsWith(p, repo_prefix)) return(sub(repo_prefix, "", p, fixed = TRUE))
  if (startsWith(p, input_prefix)) return(file.path("external_inputs", sub(input_prefix, "", p, fixed = TRUE)))
  basename(p)
}
