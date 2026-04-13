# R/cleaning.R
# Data cleaning: metadata filtering, duplicate resolution, sample matching

#' Clean and filter metadata
#' @param metadata Data frame
#' @param config Configuration list
#' @return Filtered metadata
clean_metadata <- function(metadata, config) {
  log_msg("Cleaning metadata...")
  
  # Rename sex column if needed (e.g., msex -> sex)
  sex_col <- config$sex_column %||% "msex"
  if (sex_col %in% colnames(metadata) && sex_col != "sex") {
    colnames(metadata)[colnames(metadata) == sex_col] <- "sex"
    log_msg("Renamed '", sex_col, "' -> 'sex'")
  }
  
  # Homogenize exclude column: NA -> FALSE, anything else -> TRUE
  excl_col <- config$exclude_column
  if (!is.null(excl_col) && excl_col %in% colnames(metadata)) {
    metadata[[excl_col]] <- ifelse(is.na(metadata[[excl_col]]), FALSE, TRUE)
    n_excl <- sum(metadata[[excl_col]])
    metadata <- metadata[metadata[[excl_col]] == FALSE, ]
    log_msg("Excluded ", n_excl, " samples by '", excl_col, "'")
  }
  
  # Filter batches below minimum size
  batch_col <- config$batch_column %||% "sequencingBatch"
  min_size  <- config$min_batch_size %||% 2
  if (batch_col %in% colnames(metadata)) {
    batch_tab <- table(metadata[[batch_col]])
    valid     <- names(batch_tab[batch_tab >= min_size])
    n_before  <- nrow(metadata)
    metadata  <- metadata[metadata[[batch_col]] %in% valid, ]
    log_msg("Batch filter: removed ", n_before - nrow(metadata), " samples from small batches")
  }
  
  # Drop rows with NA in required columns
  req_cols <- intersect(config$required_columns %||% c("ceradsc", "sex"),
                        colnames(metadata))
  if (length(req_cols) > 0) {
    n_before <- nrow(metadata)
    metadata <- metadata[complete.cases(metadata[, req_cols, drop = FALSE]), ]
    log_msg("NA filter (", paste(req_cols, collapse = ", "), "): removed ",
            n_before - nrow(metadata), " samples")
  }
  
  log_msg("Metadata after cleaning: ", nrow(metadata), " samples")
  return(metadata)
}

#' Strip Ensembl version suffix and resolve duplicated gene IDs by median
#' @param counts Data frame with 'feature' column
#' @return Deduplicated count data frame with 'feature' column
clean_gene_ids <- function(counts) {
  log_msg("Cleaning gene IDs...")
  counts$feature <- sub("\\..*$", "", counts$feature)
  
  dup_ids <- unique(counts$feature[duplicated(counts$feature)])
  if (length(dup_ids) > 0) {
    log_msg("Resolving ", length(dup_ids), " duplicated gene IDs by median")
    is_dup      <- counts$feature %in% dup_ids
    unique_rows <- counts[!is_dup, ]
    dup_rows    <- counts[is_dup, ] |>
      dplyr::group_by(feature) |>
      dplyr::summarize(dplyr::across(dplyr::everything(),
                                     \(x) median(x, na.rm = TRUE)),
                       .groups = "drop")
    counts <- dplyr::bind_rows(unique_rows, dup_rows)
  }
  
  # Median can produce non-integer; round back
  counts <- counts |> dplyr::mutate(dplyr::across(-feature, as.integer))
  log_msg("Genes after dedup: ", nrow(counts))
  return(counts)
}

#' Match counts and metadata, build factors table
#' Fixes original bug: no more select(1, ...) after column_to_rownames
#' @param counts Data frame with 'feature' column
#' @param metadata Cleaned metadata
#' @param config Configuration list
#' @return List with: counts (matrix, genes as rownames), factors (data frame)
match_counts_metadata <- function(counts, metadata, config) {
  log_msg("Matching counts <-> metadata...")
  
  # Subset counts to samples in metadata (feature is still a column here)
  sample_cols <- intersect(colnames(counts), metadata$specimenID)
  if (length(sample_cols) == 0) stop("No shared sample IDs between counts and metadata")
  
  counts <- counts[, c("feature", sample_cols), drop = FALSE]
  
  # Move feature to rownames
  rownames(counts) <- NULL
  counts <- tibble::column_to_rownames(counts, var = "feature")
  
  # Build factors aligned with count columns
  batch_col <- config$batch_column %||% "sequencingBatch"
  keep_cols <- unique(c("specimenID",
                        config$required_columns %||% c("ceradsc", "sex"),
                        "pmi", "RIN", batch_col))
  keep_cols <- intersect(keep_cols, colnames(metadata))
  
  factors <- metadata[match(colnames(counts), metadata$specimenID), keep_cols, drop = FALSE]
  rownames(factors) <- NULL
  
  # Sanity checks
  stopifnot("Dimension mismatch" = ncol(counts) == nrow(factors))
  stopifnot("Order mismatch"     = all(colnames(counts) == factors$specimenID))
  
  log_msg("Matched: ", ncol(counts), " samples, ", nrow(counts), " genes")
  return(list(counts = counts, factors = factors))
}
