#' Differential expression analysis with DESeq2
#'
#' Builds a DESeqDataSet from the raw counts and sample metadata returned
#' by `load_pasilla_data()` and tests for differential expression between
#' pasilla-knockdown and control Drosophila cells.
#'
#' The design formula `~ type + condition` includes `type` (whether the
#' library was sequenced single-read or paired-end) as a blocking factor
#' before the variable of interest `condition` (knockdown vs. control).
#' Sequencing type differs systematically between some samples in this
#' dataset, so modeling it removes that technical variation before
#' testing for the biological effect — the same role `cell` plays in the
#' airway/DESeq2 analysis, just a technical covariate here rather than a
#' biological one (donor identity).
#'
#' @param counts gene x sample raw count matrix
#' @param coldata sample metadata data.frame with `condition` and `type` columns
#' @return a fitted DESeqDataSet
run_deseq2 <- function(counts, coldata) {
  library(DESeq2)

  coldata <- coldata[colnames(counts), ]
  coldata$condition <- factor(coldata$condition, levels = c("untreated", "treated"))
  coldata$type <- factor(coldata$type)

  dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = coldata,
    design = ~ type + condition
  )

  # Drop genes with near-zero counts across all samples; they cannot
  # yield reliable statistics and only add to the multiple-testing burden.
  dds <- dds[rowSums(counts(dds)) >= 10, ]

  DESeq(dds)
}

#' Extract and save the knockdown-vs-control results table
#'
#' @param dds a fitted DESeqDataSet, from run_deseq2()
#' @param output_dir directory to write the human-readable results CSV to
#' @return a DESeqResults object, ordered by adjusted p-value
get_deseq_results <- function(dds, output_dir = "output") {
  library(DESeq2)

  if (!dir.exists(output_dir)) dir.create(output_dir)

  results_table <- results(dds, contrast = c("condition", "treated", "untreated"))
  results_table <- results_table[order(results_table$padj), ]

  write.csv(as.data.frame(results_table), file.path(output_dir, "deseq2_results.csv"))

  n_significant <- sum(results_table$padj < 0.05, na.rm = TRUE)
  message(
    "Tested ", nrow(results_table), " genes; ", n_significant,
    " significant at padj < 0.05"
  )

  results_table
}

#' Variance-stabilizing transformation, for PCA and heatmap visualization
#'
#' Unlike raw or log2 counts, VST stabilizes variance across the full
#' range of mean expression, so distances between samples are comparable.
#'
#' @param dds a fitted DESeqDataSet, from run_deseq2()
#' @return a DESeqTransform object
get_vst <- function(dds) {
  library(DESeq2)
  vst(dds, blind = FALSE)
}
