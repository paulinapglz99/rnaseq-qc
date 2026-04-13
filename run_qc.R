#!/usr/bin/env Rscript
# run_qc.R
# RNA-seq Quality Control Pipeline
# Usage: Rscript run_qc.R config/config_DLPFC.yaml
#
# Pipeline order:
#   1. Read data
#   2. Clean metadata & gene IDs
#   3. Match counts <-> metadata
#   4. Annotate genes (Ensembl)
#   5. Pre-QC diagnostics
#   6. Filter low-expression genes
#   7. Align counts & annotation
#   8. Batch correction (ComBat_seq on RAW integer counts)
#   9. Within-lane GC/length correction (EDASeq)
#  10. TMM normalization
#  11. Post-QC diagnostics
#  12. Save results

# --- Libraries ---
suppressPackageStartupMessages({
  library(tidyverse)
  library(biomaRt)
  library(NOISeq)
  library(edgeR)
  library(EDASeq)
  library(sva)
  library(ggplot2)
  library(vroom)
  library(yaml)
})

# --- Source modules ---
script_dir <- dirname(sys.frame(1)$ofile %||% ".")
source(file.path(script_dir, "R", "utils.R"))
source(file.path(script_dir, "R", "io.R"))
source(file.path(script_dir, "R", "cleaning.R"))
source(file.path(script_dir, "R", "annotation.R"))
source(file.path(script_dir, "R", "normalization.R"))
source(file.path(script_dir, "R", "diagnostics.R"))
source(file.path(script_dir, "R", "plotting.R"))

# --- Parse arguments ---
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript run_qc.R <config.yaml>")
}
config <- load_config(args[1])
dirs   <- setup_output_dirs(config$output_dir)

log_msg("=== RNA-seq QC Pipeline ===")
log_msg("Config: ", args[1])
log_msg("Output: ", config$output_dir)

# --- 1. Read data ---
counts   <- read_counts(config$counts_path, skip_rows = config$skip_header_rows %||% 4)
metadata <- read_metadata(config$metadata_path)

# --- 2. Clean ---
metadata <- clean_metadata(metadata, config)
counts   <- clean_gene_ids(counts)

# --- 3. Match ---
matched <- match_counts_metadata(counts, metadata, config)
counts  <- matched$counts    # matrix: genes x samples (rownames = gene IDs)
factors <- matched$factors   # data frame aligned with colnames(counts)

# --- 4. Annotate ---
annot    <- annotate_genes(rownames(counts), config)
features <- build_feature_vectors(annot)

# --- 5. Pre-QC diagnostics ---
run_diagnostics(counts, factors, features, dirs, suffix = "pre",
                config = config, normalized = FALSE)

run_pca(counts, factors, batch_col = config$batch_column %||% "sequencingBatch",
        title = paste0(config$prefix, " — PCA pre-QC"),
        dirs = dirs, filename = "PCA_pre_QC.png")

# --- 6. Filter low expression ---
counts_filtered <- filter_low_expression(counts, factors, config)

# --- 7. Align with annotation ---
aligned          <- align_counts_annotation(counts_filtered, annot)
counts_filtered  <- aligned$counts
annot            <- aligned$annot
features         <- build_feature_vectors(annot)  # rebuild with aligned genes

# --- 8. Batch correction (ComBat_seq on RAW filtered counts) ---
counts_batch <- correct_batch(counts_filtered, factors, config)

# --- 9. Within-lane GC correction ---
counts_gc <- within_lane_correction(counts_batch, annot, factors, config)

# --- 10. TMM normalization ---
counts_norm <- tmm_normalize(counts_gc, config)

# --- 11. Post-QC diagnostics ---
run_diagnostics(counts_norm, factors, features, dirs, suffix = "post",
                config = config, normalized = TRUE)

run_pca(counts_norm, factors, batch_col = config$batch_column %||% "sequencingBatch",
        title = paste0(config$prefix, " — PCA post-QC"),
        dirs = dirs, filename = "PCA_post_QC.png")

# --- 12. Save ---
final_metadata <- metadata[match(colnames(counts_norm), metadata$specimenID), ]
save_results(counts_norm, final_metadata, annot, dirs, config$prefix)

log_msg("=== QC Pipeline finished ===")
