# R/io.R
# Input/output: reading and writing data

#' Read count matrix from RDS
#' @param path Path to RDS file
#' @param skip_rows Number of header rows to skip (e.g., 4 for ROSMAP)
#' @return Data frame with 'feature' column and sample columns
read_counts <- function(path, skip_rows = 4) {
  log_msg("Reading counts: ", path)
  counts <- as.data.frame(readRDS(path))
  
  if (skip_rows > 0 && nrow(counts) > skip_rows) {
    log_msg("Skipping first ", skip_rows, " rows")
    counts <- counts[-seq_len(skip_rows), ]
  }
  
  if (!"feature" %in% colnames(counts)) {
    stop("Count matrix must have a 'feature' column")
  }
  
  log_msg("Raw counts: ", nrow(counts), " genes x ", ncol(counts) - 1, " samples")
  return(counts)
}

#' Read metadata
#' @param path Path to tab-delimited metadata file
#' @return Data frame
read_metadata <- function(path) {
  log_msg("Reading metadata: ", path)
  metadata <- as.data.frame(vroom::vroom(path, show_col_types = FALSE))
  log_msg("Metadata: ", nrow(metadata), " samples x ", ncol(metadata), " columns")
  return(metadata)
}

#' Save all final outputs
#' @param counts Final count matrix
#' @param metadata Final metadata data frame
#' @param annotation Annotation data frame
#' @param dirs Output directory list
#' @param prefix File name prefix
save_results <- function(counts, metadata, annotation, dirs, prefix) {
  f_counts <- file.path(dirs$data, paste0(prefix, "_counts_QC.rds"))
  f_meta   <- file.path(dirs$data, paste0(prefix, "_metadata_QC.txt"))
  f_annot  <- file.path(dirs$data, paste0(prefix, "_annotation_QC.txt"))
  
  saveRDS(counts, file = f_counts)
  log_msg("Saved counts: ", f_counts)
  
  vroom::vroom_write(metadata, file = f_meta)
  log_msg("Saved metadata: ", f_meta)
  
  vroom::vroom_write(annotation, file = f_annot)
  log_msg("Saved annotation: ", f_annot)
}
