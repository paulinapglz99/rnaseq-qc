# R/diagnostics.R
# Bias detection diagnostics using NOISeq

#' Run full NOISeq diagnostic suite
#' @param counts Count matrix (genes x samples)
#' @param factors Factors data frame
#' @param features List with gc, length, biotype named vectors
#' @param dirs Output directories
#' @param suffix Plot suffix (e.g., "pre" or "post")
#' @param config Configuration list
#' @param normalized Are counts already normalized?
#' @return NOISeq data object (invisible)
run_diagnostics <- function(counts, factors, features, dirs, suffix, config,
                            normalized = FALSE) {
  log_msg("--- Diagnostics [", suffix, "] ---")
  n_plot <- min(config$n_samples_plot %||% 12, ncol(counts))
  
  # Create NOISeq object
  noiseq_data <- NOISeq::readData(
    data    = counts,
    factors = factors,
    gc      = features$gc,
    biotype = features$biotype,
    length  = features$length
  )
  
  # 1. Count distribution (boxplot + barplot)
  log_msg("  countsbio [", suffix, "]")
  countsbio <- NOISeq::dat(noiseq_data, type = "countsbio",
                           norm = normalized, factor = NULL)
  
  save_png(dirs, paste0("counts_boxplot_", suffix),
           NOISeq::explo.plot(countsbio, plottype = "boxplot", samples = 1:n_plot))
  
  save_png(dirs, paste0("counts_barplot_", suffix),
           NOISeq::explo.plot(countsbio, plottype = "barplot", samples = 1:n_plot))
  
  # 2. GC bias
  log_msg("  GC bias [", suffix, "]")
  gc_bias <- NOISeq::dat(noiseq_data, k = 0, type = "GCbias",
                         factor = NULL, norm = normalized)
  save_png(dirs, paste0("GC_bias_", suffix),
           NOISeq::explo.plot(gc_bias, samples = 1:n_plot, toplot = "global"),
           width = 12)
  
  # 3. Length bias
  log_msg("  Length bias [", suffix, "]")
  len_bias <- NOISeq::dat(noiseq_data, k = 0, type = "lengthbias",
                          factor = NULL, norm = normalized)
  save_png(dirs, paste0("length_bias_", suffix),
           NOISeq::explo.plot(len_bias, samples = 1:n_plot, toplot = "global"),
           width = 12)
  
  # 4. CD diagnostic (optional — slow)
  if (isTRUE(config$run_cd_diagnostic)) {
    log_msg("  CD diagnostic [", suffix, "] (slow)")
    cd <- NOISeq::dat(noiseq_data, type = "cd", norm = normalized)
    diag_table <- table(cd@dat$DiagnosticTest[, "Diagnostic Test"])
    log_msg("  CD result: ", paste(names(diag_table), diag_table, collapse = ", "))
    
    # Fix: use ncol of the CURRENT counts matrix, not a stale variable
    n_cd <- min(10, ncol(counts))
    save_png(dirs, paste0("Mvalues_", suffix),
             NOISeq::explo.plot(cd, samples = sample(seq_len(ncol(counts)), n_cd)))
  }
  
  invisible(noiseq_data)
}
