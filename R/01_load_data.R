#' Load the pasilla RNA-seq dataset
#'
#' The `pasilla` Bioconductor package distributes RNA-seq read counts
#' from Brooks et al. (2011, Genome Research; GEO GSM461176-GSM461181):
#' Drosophila melanogaster S2-DRSC cells with the *pasilla* gene (the
#' fly ortholog of mammalian splicing factors NOVA1/NOVA2) knocked down
#' by RNAi, compared to untreated controls. It is small (7 samples),
#' publicly available, and one of the standard second teaching datasets
#' for differential expression analysis (after `airway`).
#'
#' Also writes the counts and metadata to `data/` as plain CSV files, so
#' the raw inputs are inspectable outside R even though downstream
#' pipeline steps consume the returned list directly.
#'
#' @param data_dir directory to write the human-readable CSV copies to.
#' @return list(counts = gene x sample matrix, coldata = sample metadata data.frame)
load_pasilla_data <- function(data_dir = "data") {
  library(pasilla)

  if (!dir.exists(data_dir)) dir.create(data_dir)

  pasilla_dir <- system.file("extdata", package = "pasilla")

  counts_matrix <- as.matrix(read.table(
    file.path(pasilla_dir, "pasilla_gene_counts.tsv"),
    header = TRUE, row.names = 1
  ))

  sample_metadata <- read.csv(
    file.path(pasilla_dir, "pasilla_sample_annotation.csv"),
    row.names = 1
  )
  # Sample annotation rownames have a trailing "fb" (e.g. "treated1fb")
  # that the count matrix's column names don't; strip it so the two can
  # be matched up.
  rownames(sample_metadata) <- sub("fb$", "", rownames(sample_metadata))
  sample_metadata <- sample_metadata[, c("condition", "type")]

  write.csv(counts_matrix, file.path(data_dir, "pasilla_counts.csv"))
  write.csv(sample_metadata, file.path(data_dir, "pasilla_coldata.csv"))

  list(counts = counts_matrix, coldata = sample_metadata)
}
