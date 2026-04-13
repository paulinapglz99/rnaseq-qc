# R/utils.R
# Utility functions: config loading, logging, directory setup

#' Load YAML configuration file
#' @param config_path Path to YAML config file
#' @return Named list with configuration values
load_config <- function(config_path) {
  if (!file.exists(config_path)) stop("Config file not found: ", config_path)
  config <- yaml::read_yaml(config_path)
  required <- c("counts_path", "metadata_path", "output_dir", "prefix")
  missing <- setdiff(required, names(config))
  if (length(missing) > 0) stop("Missing config fields: ", paste(missing, collapse = ", "))
  return(config)
}

#' Set up output directory structure
#' @param output_dir Base output directory
#' @return Named list of subdirectory paths
setup_output_dirs <- function(output_dir) {
  dirs <- list(
    base  = output_dir,
    plots = file.path(output_dir, "plots"),
    data  = file.path(output_dir, "data")
  )
  lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE)
  return(dirs)
}

#' Log message with timestamp
log_msg <- function(...) {
  message(paste0("[", Sys.time(), "] ", ...))
}

#' Safe wrapper for biomaRt calls with retries
#' @param expr Quoted expression to evaluate
#' @param retries Number of retry attempts
#' @param delay Seconds between retries
retry_biomart <- function(expr, retries = 3, delay = 10) {
  for (i in seq_len(retries)) {
    result <- tryCatch(eval(expr, envir = parent.frame()), error = function(e) e)
    if (!inherits(result, "error")) return(result)
    log_msg("biomaRt attempt ", i, "/", retries, " failed: ", result$message)
    if (i < retries) Sys.sleep(delay)
  }
  stop("biomaRt failed after ", retries, " attempts: ", result$message)
}

#' Save a base R plot to PNG
#' @param dirs Output directories list (needs $plots)
#' @param name File name without extension
#' @param expr Plot expression (evaluated in caller's environment)
#' @param width Width in inches
#' @param height Height in inches
save_png <- function(dirs, name, expr, width = 10, height = 8) {
  filepath <- file.path(dirs$plots, paste0(name, ".png"))
  png(filepath, width = width, height = height, units = "in", res = 300)
  on.exit(dev.off(), add = TRUE)
  force(expr)
  log_msg("Saved: ", filepath)
}
