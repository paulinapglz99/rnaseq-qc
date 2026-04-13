# R/normalization.R
# Gene filtering, within-lane correction, TMM normalization, batch correction
#
# KEY FIX: ComBat_seq receives raw filtered integer counts, not TMM-normalized.
# Pipeline order:
#   1. Filter low-expression genes (raw counts)
#   2. ComBat_seq batch correction (raw filtered counts — integer input required)
#   3. Within-lane GC correction (EDASeq)
#   4. TMM normalization

#' Filter low-expression genes using NOISeq CPM method
#' @param counts Count matrix (genes x samples)
#' @param factors Factors data frame
#' @param config Configuration list
#' @return Filtered count matrix
filter_low_expression <- function(counts, factors, config) {
  log_msg("Filtering low-expression genes (CPM)...")
  
  dx_col <- (config$required_columns %||% c("ceradsc"))[[1]]
  factor_vec <- setNames(factors$specimenID, factors[[dx_col]])
  
  filtered <- NOISeq::filtered.data(
    counts,
    factor = factor_vec,
    norm   = FALSE,
    method = 1,
    cpm    = config$cpm_cutoff %||% 1,
    p.adj  = config$fdr_method %||% "fdr"
  )
  
  log_msg("After CPM filter: ", nrow(filtered), " genes (removed ", nrow(counts) - nrow(filtered), ")")
  return(filtered)
}

#' Align count matrix and annotation to shared genes
#' @param counts Filtered count matrix (genes as rownames)
#' @param annot Annotation data frame
#' @return List: counts, annot (aligned)
align_counts_annotation <- function(counts, annot) {
  shared <- intersect(rownames(counts), annot$feature)
  log_msg("Genes in both counts & annotation: ", length(shared))
  counts <- counts[shared, , drop = FALSE]
  annot  <- annot[match(shared, annot$feature), ]
  return(list(counts = counts, annot = annot))
}

#' Batch correction using ComBat_seq on RAW integer counts
#' @param counts Raw filtered count matrix (integer)
#' @param factors Factors data frame
#' @param config Configuration list
#' @return Batch-corrected integer count matrix
correct_batch <- function(counts, factors, config) {
  batch_col <- config$batch_column %||% "sequencingBatch"
  log_msg("Batch correction (ComBat_seq) on '", batch_col, "'...")
  
  # Ensure integer input — ComBat_seq requires it
  counts_int <- apply(counts, 2, as.integer)
  rownames(counts_int) <- rownames(counts)
  
  corrected <- sva::ComBat_seq(
    counts = counts_int,
    batch  = factors[[batch_col]]
  )
  
  log_msg("Batch correction complete")
  return(corrected)
}

#' Within-lane GC (and optionally length) correction via EDASeq
#' @param counts Count matrix (after batch correction)
#' @param annot Aligned annotation
#' @param factors Factors data frame
#' @param config Configuration list
#' @return Corrected count matrix
within_lane_correction <- function(counts, annot, factors, config) {
  log_msg("Within-lane correction (EDASeq)...")
  
  # Build featureData
  feat_df <- data.frame(
    percentage_gene_gc_content = annot$percentage_gene_gc_content[match(rownames(counts), annot$feature)],
    length = annot$length[match(rownames(counts), annot$feature)],
    row.names = rownames(counts)
  )
  
  # Build phenoData
  pheno_df <- factors[, setdiff(colnames(factors), "specimenID"), drop = FALSE]
  rownames(pheno_df) <- factors$specimenID
  
  eda_obj <- EDASeq::newSeqExpressionSet(
    counts      = as.matrix(counts),
    featureData = feat_df,
    phenoData   = pheno_df
  )
  
  result <- eda_obj
  if (isTRUE(config$correct_gc)) {
    log_msg("  Correcting GC bias")
    result <- EDASeq::withinLaneNormalization(result, "percentage_gene_gc_content", which = "full")
  }
  if (isTRUE(config$correct_length)) {
    log_msg("  Correcting length bias")
    result <- EDASeq::withinLaneNormalization(result, "length", which = "full")
  }
  
  return(EDASeq::normCounts(result))
}

#' TMM normalization via NOISeq
#' @param counts Corrected count matrix
#' @param config Configuration list
#' @return TMM-normalized count matrix
tmm_normalize <- function(counts, config) {
  log_msg("TMM normalization...")
  NOISeq::tmm(counts,
              long = config$tmm_long %||% 1000,
              lc   = config$tmm_lc %||% 0,
              k    = 0)
}
