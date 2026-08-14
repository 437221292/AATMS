# AATMS-BLCA 29-gene analysis

This repository contains the analysis code, prespecified parameter file, and aggregate result tables supporting a public-data study of a 29-gene anxiety-associated transcriptomic score (AATMS) in bladder cancer.

## Repository scope

Included:

- the 29-gene panel and analysis parameters;
- a gene-to-CTD/PubMed provenance table containing public database identifiers and links;
- R scripts for TCGA-BLCA scoring, survival analysis, MSigDB C8 analysis, empirical null benchmarks, robustness analyses, GEO analyses, IMvigor210 analyses, single-cell descriptive localization, tissue-context analyses, and figure construction;
- aggregate tables used to report the study results.

Excluded:

- individual-level expression, clinical, survival, sample, patient, and cell-level records;
- locally cached public datasets and serialized analysis objects;
- manuscripts, submission forms, author information, institutional information, correspondence, and local execution logs;
- operating-system paths, credentials, tokens, and local package libraries.

The excluded inputs are public-data derivatives but are omitted to keep the release minimal and to avoid redistributing individual-level records. Dataset accessions and required input categories are listed in `docs/DATA_SOURCES.md`.

## Directory structure

```text
config/   29-gene panel and analysis parameters
docs/     data-source, method, and release-scope documentation
scripts/  analysis and figure-building code
results/  aggregate result tables
```

## Running the code

Run scripts from the repository root with R 4.5.x. Required packages depend on the module and include GSVA, survival, fgsea, Biobase, ggplot2, Seurat, SeuratObject, UCell, Matrix, data.table, patchwork, scales, stringr, svglite, and ragg.

The code expects external inputs under `external_inputs/` by default. A different input root can be supplied without editing the scripts:

```powershell
$env:AATMS_INPUT_ROOT = (Resolve-Path '.\external_inputs').Path
Rscript scripts/02_score_tcga_29gene.R
```

An optional local R library can be supplied with `AATMS_R_LIB`. The repository does not install packages automatically.

Principal script order:

1. `02_score_tcga_29gene.R`
2. `03_tcga_survival_29gene.R`
3. `04_tcga_c8_immune_29gene.R`
4. `05_random_and_global_null_29gene.R`
5. `06_robustness_gsea_29gene.R`
6. `07b_geo_manual_scope_29gene.R`
7. `08_imvigor210_29gene.R`
8. `09_single_cell_29gene.R`
9. `10_tcga_context_deconv_29gene.R`
10. `25_build_discover_oncology_figures_v5.R`

Some modules require intermediate objects produced by preceding scripts and public-data caches described in `docs/DATA_SOURCES.md`. The aggregate tables in `results/` permit direct verification of reported numerical values without access to individual-level records.

## Reproducibility boundary

The repository records the implemented study procedures and aggregate outputs. It does not redistribute third-party source files, MSigDB content, or individual-level public-dataset derivatives. Users must obtain those resources from their original providers and comply with the applicable access and licensing terms.
