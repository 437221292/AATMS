# Data sources

The study uses previously published, de-identified public datasets. Source files are not redistributed in this repository.

## Bulk transcriptomic and clinical data

- TCGA-BLCA RNA-sequencing and clinical data: Genomic Data Commons, bladder urothelial carcinoma project.
- GEO validation cohorts: GSE120736, GSE13507, GSE31684, GSE32894, GSE48075, and GSE83586.
- IMvigor210 atezolizumab cohort: expression and clinical data obtained from the public cBioPortal/iAtlas distribution used by the analysis scripts.

## Single-cell data

- GSE222315: the analysis uses a locally prepared compact object with the published cell annotations and fixed UMAP coordinates. The object comprises 89,867 cells from 13 samples and 9 patients; the 13 samples include 9 tumor samples and 4 adjacent-normal samples.

## Gene-set resources

- Molecular Signatures Database (MSigDB) release 2026.1.Hs: C8 cell-type signatures, Hallmark, Reactome, Gene Ontology Biological Process, and KEGG collections.
- Comparative Toxicogenomics Database and linked PubMed records: source documentation for the predefined gene panel.

## Expected local layout

By default, external inputs are resolved below `external_inputs/`. The same layout may be placed elsewhere and selected through the `AATMS_INPUT_ROOT` environment variable.

```text
external_inputs/
  BLCA_AATMS_Study/
    data/processed/rebuild/
    data/raw/external/
    R_packages/                  optional local R library
  paper_inputs_enriched/
    imvigor210_cbioportal/
    GSE222315_single_cell_formal/
```

The scripts perform file-existence, dimensions, identifiers, gene coverage, and event-count checks before modelling. Third-party downloads remain subject to the providers' access and licensing terms.

