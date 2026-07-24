#' Gene Set Enrichment Analysis (GSEA) on the DESeq2 results
#'
#' Differential expression testing asks "is this gene significant on its
#' own?" GSEA instead asks "as a group, is this biological pathway
#' shifted up or down by treatment?" — it can detect coordinated, modest
#' shifts across many genes in a pathway that no single gene's p-value
#' would flag as significant.

#' Pre-ranked gene list for fgsea: named vector of the DESeq2 Wald
#' statistic, sorted from most upregulated to most downregulated. The
#' Wald statistic already combines effect size and significance into one
#' signed value, which is what fgsea's pre-ranked mode expects.
#'
#' @param results_table a DESeqResults, from get_deseq_results()
#' @return named numeric vector, sorted decreasing
rank_genes_for_gsea <- function(results_table) {
  results_df <- as.data.frame(results_table)
  results_df <- results_df[!is.na(results_df$stat), ]

  gene_ranks <- results_df$stat
  names(gene_ranks) <- rownames(results_df)
  sort(gene_ranks, decreasing = TRUE)
}

#' MSigDB Hallmark gene sets, mapped to Drosophila melanogaster.
#'
#' The Hallmark collection is curated for human biology; `msigdbr` maps
#' it to fly genes via one-to-one orthologs (using the `babelgene`
#' package's ortholog calls). This is a reasonable approximation for
#' broadly conserved processes (cell cycle, hypoxia, apoptosis) but a
#' weaker one for pathways with no clean fly equivalent (e.g. several
#' immune and hormone-response sets) — some genes and even whole
#' pathways will have few or no fly orthologs, and those show up here as
#' small or absent gene sets, not because the underlying biology is
#' truly weaker.
#'
#' @return named list of pathways, each a character vector of FlyBase gene IDs
get_hallmark_pathways <- function() {
  library(msigdbr)

  hallmark_sets <- msigdbr(species = "Drosophila melanogaster", collection = "H")
  pathways <- split(hallmark_sets$ensembl_gene, hallmark_sets$gs_name)
  lapply(pathways, unique)
}

#' Run fgsea and save the full results table.
#'
#' @param gene_ranks named ranked vector, from rank_genes_for_gsea()
#' @param pathways named list of pathways, from get_hallmark_pathways()
#' @return an fgsea results data.table, ordered by adjusted p-value
run_gsea <- function(gene_ranks, pathways, output_dir = "output") {
  library(fgsea)

  if (!dir.exists(output_dir)) dir.create(output_dir)

  # minSize/maxSize exclude pathways too small or too large to interpret
  # or test reliably with a dataset of this size. The lower bound matters
  # more here than for a human dataset: ortholog-mapped Hallmark sets can
  # end up quite small once mapped to fly, and tiny gene sets produce
  # unstable enrichment estimates.
  set.seed(1)
  gsea_results <- fgsea(pathways = pathways, stats = gene_ranks, minSize = 15, maxSize = 500)
  gsea_results <- gsea_results[order(gsea_results$padj), ]

  # leadingEdge is a list-column (the genes driving each pathway's
  # enrichment score); flatten it to a single string so it can round-trip
  # through CSV.
  results_for_csv <- as.data.frame(gsea_results)
  results_for_csv$leadingEdge <- vapply(
    results_for_csv$leadingEdge, paste, character(1), collapse = "; "
  )
  write.csv(results_for_csv, file.path(output_dir, "gsea_results.csv"), row.names = FALSE)

  message(
    "Tested ", nrow(gsea_results), " Hallmark pathways; ",
    sum(gsea_results$padj < 0.05, na.rm = TRUE), " significant at padj < 0.05"
  )

  gsea_results
}

#' NES bar plot: normalized enrichment score for every significantly
#' enriched pathway (padj < 0.05), colored by direction. NES accounts for
#' differences in pathway size and gene correlation, so it's the value to
#' compare across pathways (raw ES is not).
#'
#' @param gsea_results fgsea results, from run_gsea()
#' @return path to the saved PNG
plot_gsea_nes_barplot <- function(gsea_results, output_dir = "output") {
  library(ggplot2)

  if (!dir.exists(output_dir)) dir.create(output_dir)

  significant_pathways <- gsea_results[gsea_results$padj < 0.05, ]
  significant_pathways$direction <- ifelse(significant_pathways$NES > 0, "Up in knockdown", "Down in knockdown")
  significant_pathways$pathway <- factor(
    significant_pathways$pathway,
    levels = significant_pathways$pathway[order(significant_pathways$NES)]
  )

  nes_barplot <- ggplot(significant_pathways, aes(x = NES, y = pathway, fill = direction)) +
    geom_col() +
    scale_fill_manual(values = c("Up in knockdown" = "firebrick", "Down in knockdown" = "steelblue")) +
    labs(
      title = "Hallmark pathways significantly enriched (padj < 0.05)",
      x = "Normalized Enrichment Score (NES)",
      y = NULL,
      fill = NULL
    ) +
    theme_minimal()

  path <- file.path(output_dir, "gsea_nes_barplot.png")
  ggsave(path, nes_barplot, width = 9, height = max(4, 0.3 * nrow(significant_pathways) + 1))
  path
}

#' Classic running enrichment score plot for the single most significant
#' pathway: shows where that pathway's genes fall along the ranked list
#' (bottom rug) and the running enrichment score (green line) as fgsea
#' walks the ranking.
#'
#' @param gene_ranks named ranked vector, from rank_genes_for_gsea()
#' @param pathways named list of pathways, from get_hallmark_pathways()
#' @param gsea_results fgsea results, from run_gsea()
#' @return path to the saved PNG
plot_gsea_top_pathway_enrichment <- function(gene_ranks, pathways, gsea_results, output_dir = "output") {
  library(fgsea)
  library(ggplot2)

  if (!dir.exists(output_dir)) dir.create(output_dir)

  top_pathway_name <- gsea_results$pathway[1]
  enrichment_plot <- plotEnrichment(pathways[[top_pathway_name]], gene_ranks) +
    ggtitle(paste0(
      top_pathway_name, "\nNES = ", round(gsea_results$NES[1], 2),
      ", padj = ", format(gsea_results$padj[1], digits = 3)
    ))

  path <- file.path(output_dir, "gsea_top_pathway_enrichment.png")
  ggsave(path, enrichment_plot, width = 7, height = 5)
  path
}

#' fgsea's standard multi-pathway summary table: one running-score
#' sparkline per pathway alongside its size, ES, NES, and p-value — the
#' conventional "GSEA table" figure for reporting several pathways at once.
#'
#' @param gene_ranks named ranked vector, from rank_genes_for_gsea()
#' @param pathways named list of pathways, from get_hallmark_pathways()
#' @param gsea_results fgsea results, from run_gsea()
#' @return path to the saved PNG
plot_gsea_table <- function(gene_ranks, pathways, gsea_results, output_dir = "output") {
  library(fgsea)

  if (!dir.exists(output_dir)) dir.create(output_dir)

  top_pathways <- gsea_results$pathway[seq_len(min(10, nrow(gsea_results)))]

  # plotGseaTable() builds and returns a cowplot object rather than
  # drawing directly, so it must be saved explicitly like any other
  # ggplot-family object.
  table_plot <- plotGseaTable(pathways[top_pathways], gene_ranks, gsea_results, gseaParam = 0.5)

  path <- file.path(output_dir, "gsea_top_pathways_table.png")
  ggplot2::ggsave(path, table_plot, width = 12, height = 6)
  path
}
