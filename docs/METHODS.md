# Analysis methods

## AATMS definition and scoring

The predefined AATMS comprises the 29 symbols listed in `config/AATMS_29genes.txt`. In TCGA-BLCA, the primary score was calculated by single-sample gene set enrichment analysis (ssGSEA) from TMM-normalized log2-CPM expression values. In each GEO cohort, available panel genes were scored by ssGSEA after platform-specific probe-to-gene mapping. Absolute scores were interpreted within each dataset; cross-dataset analyses compared association directions and ranks rather than raw score magnitudes.

For IMvigor210, each gene's log2(TPM+1) values were standardized across the 347 expression-profiled samples. The 29 standardized values were averaged for each sample, and the resulting score was standardized across the same 347 samples. Thus, reported odds ratios and hazard ratios correspond to a one-standard-deviation increase in AATMS.

## Molecular and immune context

Spearman correlations were calculated between the continuous TCGA-BLCA AATMS and predefined marker-panel scores. Associations with ESTIMATE and quanTIseq outputs were fitted using the prespecified clinical adjustment described in the code. The MSigDB C8 analysis evaluated 138 predefined immune-related cell-type signatures. Benjamini-Hochberg false discovery rate (FDR) correction was applied across the tested C8 signatures.

For the C8 signature with the largest absolute correlation, the analysis recorded its complete MSigDB name, database identifier, total and detected gene-set size, direct overlap with AATMS, and a de-overlap sensitivity result. The highest signature contained no AATMS member, so the de-overlap result equalled the primary correlation.

## Empirical null benchmarks

One thousand 29-gene random sets were sampled after matching genes by TCGA mean-expression decile. Within this benchmark, the observed AATMS and every random set were scored using the same ssGSEA call with `minSize=10`. The conditional benchmark compared the observed top C8 correlation with the corresponding random-set correlations. The global maximum-correlation null used each random set's maximum absolute Spearman correlation across the same 138 C8 signatures.

## External cohorts and clinical outcomes

GEO analyses used prespecified tumor-scope rules derived from dataset metadata. Primary-only results were used as the main cross-cohort comparison, with all-tumor analyses as sensitivity results. Associations were evaluated within 68 prespecified C8 signatures in each dataset and scope, with within-analysis FDR correction.

TCGA overall survival was analysed with Cox proportional hazards regression. The adjusted model included age, sex, and AJCC stage, with Stage 0/I combined. IMvigor210 response was analysed by univariable binomial logistic regression with CR/PR coded as 1 and SD/PD as 0; samples with missing response were excluded without imputation. IMvigor210 overall survival was analysed by univariable Cox regression.

## Pathway and single-cell analyses

Genes were ranked by their Spearman correlation with continuous TCGA-BLCA AATMS. Gene set enrichment analysis used MSigDB 2026.1.Hs Hallmark, Reactome, Gene Ontology Biological Process, and KEGG collections. Single-cell analyses in GSE222315 retained the published object, annotations, and coordinates and calculated descriptive AddModuleScore and UCell summaries. No cell-type hypothesis test was performed.

