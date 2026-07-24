#' Visualize DESeq2 differential expression results
#'
#' Four standard RNA-seq QC/results plots, each a `tarchetypes` file
#' target: the function saves the PNG and returns its path.

#' PCA plot: samples should separate primarily along PC1 by knockdown
#' status (condition) if the treatment effect is the dominant source of
#' variation.
#'
#' @param vst_data a DESeqTransform, from get_vst()
#' @return path to the saved PNG
plot_pca <- function(vst_data, output_dir = "output") {
  library(DESeq2)
  library(ggplot2)

  if (!dir.exists(output_dir)) dir.create(output_dir)

  pca_plot <- plotPCA(vst_data, intgroup = c("condition", "type")) +
    ggtitle("PCA of variance-stabilized counts")

  path <- file.path(output_dir, "pca_plot.png")
  ggsave(path, pca_plot, width = 7, height = 5)
  path
}

#' MA plot: log2 fold change vs. mean expression. Points colored blue are
#' significant at padj < 0.05.
#'
#' @param results_table a DESeqResults, from get_deseq_results()
#' @return path to the saved PNG
plot_ma <- function(results_table, output_dir = "output") {
  library(DESeq2)

  if (!dir.exists(output_dir)) dir.create(output_dir)

  path <- file.path(output_dir, "ma_plot.png")
  png(path, width = 800, height = 600)
  plotMA(results_table, alpha = 0.05, main = "MA Plot: pasilla knockdown vs. control")
  dev.off()
  path
}

#' Volcano plot: fold change vs. significance for every tested gene.
#'
#' @param results_table a DESeqResults, from get_deseq_results()
#' @return path to the saved PNG
plot_volcano <- function(results_table, output_dir = "output") {
  library(ggplot2)

  if (!dir.exists(output_dir)) dir.create(output_dir)

  volcano_data <- as.data.frame(results_table)
  volcano_data$significant <- !is.na(volcano_data$padj) & volcano_data$padj < 0.05

  volcano_plot <- ggplot(volcano_data, aes(x = log2FoldChange, y = -log10(pvalue))) +
    geom_point(aes(color = significant), alpha = 0.5, size = 1) +
    scale_color_manual(values = c("FALSE" = "grey60", "TRUE" = "firebrick")) +
    labs(
      title = "Volcano plot: pasilla knockdown vs. control",
      x = "log2 fold change",
      y = "-log10(p-value)",
      color = "padj < 0.05"
    ) +
    theme_minimal()

  path <- file.path(output_dir, "volcano_plot.png")
  ggsave(path, volcano_plot, width = 7, height = 5)
  path
}

#' Heatmap of the top 20 genes by adjusted p-value, mean-centered per
#' gene so the heatmap shows relative expression pattern across samples
#' rather than absolute expression level (which varies hugely by gene).
#'
#' @param dds a fitted DESeqDataSet, from run_deseq2()
#' @param vst_data a DESeqTransform, from get_vst()
#' @param results_table a DESeqResults, from get_deseq_results()
#' @return path to the saved PNG
plot_heatmap <- function(dds, vst_data, results_table, output_dir = "output") {
  library(DESeq2)
  library(pheatmap)

  if (!dir.exists(output_dir)) dir.create(output_dir)

  top_genes <- rownames(results_table)[seq_len(min(20, nrow(results_table)))]
  heatmap_matrix <- assay(vst_data)[top_genes, ]
  heatmap_matrix <- heatmap_matrix - rowMeans(heatmap_matrix)

  annotation_col <- as.data.frame(colData(dds)[, c("condition", "type")])

  path <- file.path(output_dir, "top_genes_heatmap.png")
  png(path, width = 800, height = 800)
  pheatmap(
    heatmap_matrix,
    annotation_col = annotation_col,
    main = "Top 20 differentially expressed genes",
    fontsize_row = 8
  )
  dev.off()
  path
}
