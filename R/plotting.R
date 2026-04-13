# R/plotting.R
# PCA and other visualization functions

#' PCA scatterplot colored by batch
#' @param counts Count matrix (genes x samples)
#' @param factors Factors data frame (must have same samples as counts columns)
#' @param batch_col Column in factors to color by
#' @param title Plot title
#' @param dirs Output directories (if NULL, plot is not saved)
#' @param filename PNG filename (without path)
#' @return List: pca_df, variance_table, plot
run_pca <- function(counts, factors, batch_col = "sequencingBatch",
                    title = "PCA", dirs = NULL, filename = "PCA.png") {
  
  # Sanity: dimensions must match
  stopifnot("PCA: ncol(counts) != nrow(factors)" = ncol(counts) == nrow(factors))
  
  pca_res <- prcomp(t(counts), retx = TRUE, center = TRUE, scale. = FALSE)
  pca_df  <- as.data.frame(pca_res$x)
  pca_df$specimenID <- rownames(pca_df)
  
  var_pct <- pca_res$sdev^2 / sum(pca_res$sdev^2) * 100
  variance_table <- data.frame(
    PC = seq_along(var_pct),
    Variance_Pct = var_pct,
    Cumulative_Pct = cumsum(var_pct)
  )
  
  p <- ggplot2::ggplot(pca_df, ggplot2::aes(x = PC1, y = PC2,
                                              colour = as.factor(factors[[batch_col]]))) +
    ggplot2::geom_point(size = 2) +
    ggplot2::labs(
      title    = title,
      subtitle = "PC1 vs PC2",
      colour   = batch_col,
      x = sprintf("PC1 (%.2f%%)", var_pct[1]),
      y = sprintf("PC2 (%.2f%%)", var_pct[2])
    ) +
    ggplot2::theme_minimal()
  
  if (!is.null(dirs)) {
    ggplot2::ggsave(filename = file.path(dirs$plots, filename),
                    plot = p, width = 10, height = 8, dpi = 300)
    log_msg("Saved PCA: ", filename)
  }
  
  return(list(pca_df = pca_df, variance_table = variance_table, plot = p))
}
