# rnaseq-qc

RNA-seq Quality Control pipeline: annotation, bias detection, correction and normalization.

Refactored from a monolithic ROSMAP preprocessing script into a modular, configurable, parallelizable pipeline.

## Pipeline overview

```
Raw counts + Metadata
        │
        ├── 1. Clean metadata (exclude, batch filter, NA filter)
        ├── 2. Clean gene IDs (strip Ensembl versions, deduplicate by median)
        ├── 3. Match counts ↔ metadata
        ├── 4. Annotate genes (Ensembl via biomaRt)
        ├── 5. Pre-QC diagnostics (NOISeq: counts, GC bias, length bias)
        ├── 6. Filter low-expression genes (CPM)
        ├── 7. Batch correction (ComBat_seq on RAW integer counts)
        ├── 8. Within-lane GC correction (EDASeq)
        ├── 9. TMM normalization
        ├── 10. Post-QC diagnostics
        └── 11. Save results
```

## Quick start

### Single tissue

```bash
# Edit config for your data
cp config/config_template.yaml config/config_DLPFC.yaml
# ... edit paths and parameters ...

# Run
Rscript run_qc.R config/config_DLPFC.yaml
```

### Multiple tissues in parallel

```bash
# Run all configs at once
bash scripts/run_parallel.sh config/config_DLPFC.yaml config/config_PCC.yaml

# Or use a glob
bash scripts/run_parallel.sh config/config_*.yaml

# Limit parallel jobs
bash scripts/run_parallel.sh -j 2 config/config_*.yaml
```

## Project structure

```
rnaseq-qc/
├── run_qc.R                    # Main orchestrator
├── R/
│   ├── utils.R                 # Config loading, logging, biomaRt retry
│   ├── io.R                    # Read/write counts, metadata, results
│   ├── cleaning.R              # Metadata cleaning, gene dedup, sample matching
│   ├── annotation.R            # Ensembl annotation via biomaRt
│   ├── normalization.R         # CPM filter, ComBat, GC correction, TMM
│   ├── diagnostics.R           # NOISeq bias detection plots
│   └── plotting.R              # PCA visualization
├── config/
│   ├── config_template.yaml    # Template — copy and edit
│   ├── config_DLPFC.yaml       # ROSMAP DLPFC example
│   └── config_PCC.yaml         # ROSMAP PCC example
├── scripts/
│   └── run_parallel.sh         # Parallel runner (GNU parallel or background jobs)
├── .gitignore
└── README.md
```

## Output structure

Each run produces:

```
results/<tissue>/
├── data/
│   ├── <prefix>_counts_QC.rds
│   ├── <prefix>_metadata_QC.txt
│   └── <prefix>_annotation_QC.txt
└── plots/
    ├── counts_boxplot_pre.png
    ├── counts_barplot_pre.png
    ├── GC_bias_pre.png
    ├── length_bias_pre.png
    ├── PCA_pre_QC.png
    ├── counts_boxplot_post.png
    ├── counts_barplot_post.png
    ├── GC_bias_post.png
    ├── length_bias_post.png
    └── PCA_post_QC.png
```

## Bugs fixed from original script

| # | Bug | Fix |
|---|-----|-----|
| 1 | Hardcoded paths override `commandArgs` | Config YAML replaces both |
| 2 | `select(1, ...)` after `column_to_rownames` selects a sample column, not "feature" | `match_counts_metadata()` subsets by name before moving to rownames |
| 3 | `exprs()` on NOISeq object (not a standard ExpressionSet) | Removed; ComBat receives the count matrix directly |
| 4 | ComBat_seq received TMM-normalized counts instead of raw integers | Pipeline reordered: ComBat runs on raw filtered counts |
| 5 | `ncol(counts)` in M-values plot uses stale variable | `run_diagnostics()` uses `ncol()` of the matrix it receives |
| 6 | `mygc`/`mylength`/`mybiotype` created before deduplicating `myannot` | `annotate_genes()` deduplicates first, then `build_feature_vectors()` |
| 7 | PCA `factors` could mismatch `lessbatch` dimensions | `run_pca()` has `stopifnot(ncol == nrow)` guard |
| 8 | No error handling for biomaRt | `retry_biomart()` with 3 retries |
| 9 | `set.seed()` declared but unused | Removed |
| 10 | All outputs dumped to working directory | Structured `results/<tissue>/{data,plots}/` |

## Dependencies

```r
install.packages(c("tidyverse", "vroom", "yaml", "ggplot2"))

if (!require("BiocManager")) install.packages("BiocManager")
BiocManager::install(c("biomaRt", "NOISeq", "edgeR", "EDASeq", "sva"))
```

## Configuration reference

See `config/config_template.yaml` for all options with comments.

Key parameters:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `skip_header_rows` | 4 | Metadata rows at top of count matrix (ROSMAP-specific) |
| `cpm_cutoff` | 1 | CPM threshold for low-expression filter |
| `correct_gc` | true | EDASeq within-lane GC correction |
| `correct_length` | false | EDASeq within-lane length correction |
| `run_cd_diagnostic` | false | NOISeq CD test (slow, optional) |
| `ensembl_version` | 110 | Ensembl release (null for latest) |

## Credits

Original script by paulinapglz.99@gmail.com, adapted from [CSB-IG/SGCCA](https://github.com/CSB-IG/SGCCA/blob/main/prepro-mRNA.R).

- [NOISeq vignette](https://www.bioconductor.org/packages/release/bioc/vignettes/NOISeq/inst/doc/NOISeq.pdf)
- [ComBat_seq documentation](https://rdrr.io/bioc/sva/man/ComBat.html)
