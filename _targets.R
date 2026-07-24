#' targets pipeline definition
#'
#' Defines the full RNA-seq analysis as a dependency graph rather than a
#' linear script: `targets` tracks each step's inputs/outputs and only
#' reruns the steps whose upstream code or data actually changed, rather
#' than blindly re-executing everything from scratch. Function
#' definitions live in R/ (auto-sourced below); this file only wires
#' them together.
#'
#' Run the pipeline with:
#'   targets::tar_make()
#' Inspect the dependency graph with:
#'   targets::tar_visnetwork()
#' Read a target's value after building with:
#'   targets::tar_read(<target_name>)

library(targets)
library(tarchetypes)

tar_source()

tar_option_set(
  packages = c(
    "pasilla", "DESeq2", "ggplot2", "pheatmap",
    "fgsea", "msigdbr", "STRINGdb", "igraph"
  )
)

list(
  # Step 1: load data
  tar_target(pasilla_data, load_pasilla_data()),

  # Step 2: differential expression
  tar_target(dds, run_deseq2(pasilla_data$counts, pasilla_data$coldata)),
  tar_target(deseq_results, get_deseq_results(dds)),
  tar_target(vst_data, get_vst(dds)),

  # Step 3: visualize DESeq2 results
  tar_target(pca_plot_file, plot_pca(vst_data), format = "file"),
  tar_target(ma_plot_file, plot_ma(deseq_results), format = "file"),
  tar_target(volcano_plot_file, plot_volcano(deseq_results), format = "file"),
  tar_target(heatmap_file, plot_heatmap(dds, vst_data, deseq_results), format = "file"),

  # Step 4: gene set enrichment analysis
  tar_target(gene_ranks, rank_genes_for_gsea(deseq_results)),
  tar_target(hallmark_pathways, get_hallmark_pathways()),
  tar_target(gsea_results, run_gsea(gene_ranks, hallmark_pathways)),
  tar_target(gsea_nes_plot_file, plot_gsea_nes_barplot(gsea_results), format = "file"),
  tar_target(
    gsea_enrichment_plot_file,
    plot_gsea_top_pathway_enrichment(gene_ranks, hallmark_pathways, gsea_results),
    format = "file"
  ),
  tar_target(
    gsea_table_plot_file,
    plot_gsea_table(gene_ranks, hallmark_pathways, gsea_results),
    format = "file"
  ),

  # Step 5: protein-protein interaction network / hub genes
  tar_target(ppi_network, build_ppi_network(deseq_results)),
  tar_target(hub_genes, get_hub_genes(ppi_network)),
  tar_target(hub_genes_csv_file, save_hub_genes_csv(ppi_network), format = "file"),
  tar_target(network_plot_file, plot_ppi_network(ppi_network), format = "file"),
  tar_target(hub_genes_plot_file, plot_hub_genes_barplot(hub_genes), format = "file")
)
