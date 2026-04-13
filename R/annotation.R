# R/annotation.R
# Gene annotation via Ensembl/biomaRt
# Fixes original bug: deduplicates BEFORE creating mygc/mylength/mybiotype vectors

#' Annotate genes with GC content, biotype, and length
#' @param gene_ids Character vector of Ensembl gene IDs
#' @param config Configuration list
#' @return Data frame: feature, percentage_gene_gc_content, gene_biotype,
#'         start_position, end_position, hgnc_symbol, length (one row per gene)
annotate_genes <- function(gene_ids, config) {
  log_msg("Annotating ", length(gene_ids), " genes via Ensembl...")
  
  dataset <- config$ensembl_dataset %||% "hsapiens_gene_ensembl"
  version <- config$ensembl_version   # NULL = latest
  mirror  <- config$ensembl_mirror %||% "useast"
  
  mart <- retry_biomart(quote(
    biomaRt::useEnsembl("ensembl", dataset = dataset,
                        mirror = mirror, version = version)
  ))
  
  annot <- retry_biomart(quote(
    biomaRt::getBM(
      attributes = c("ensembl_gene_id", "percentage_gene_gc_content",
                      "gene_biotype", "start_position", "end_position",
                      "hgnc_symbol"),
      filters = "ensembl_gene_id",
      values  = gene_ids,
      mart    = mart)
  ))
  
  colnames(annot)[colnames(annot) == "ensembl_gene_id"] <- "feature"
  annot$length <- abs(annot$end_position - annot$start_position)
  
  # DEDUPLICATE HERE — one row per gene (keep first)
  annot <- annot[!duplicated(annot$feature), ]
  
  log_msg("Annotated: ", nrow(annot), " / ", length(gene_ids), " genes")
  return(annot)
}

#' Build named vectors for NOISeq from (already deduplicated) annotation
#' @param annot Annotation data frame from annotate_genes()
#' @return List: gc, length, biotype (named vectors keyed by gene ID)
build_feature_vectors <- function(annot) {
  list(
    gc      = setNames(annot$percentage_gene_gc_content, annot$feature),
    length  = setNames(annot$length, annot$feature),
    biotype = setNames(annot$gene_biotype, annot$feature)
  )
}
