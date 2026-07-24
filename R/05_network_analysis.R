#' Protein-protein interaction (PPI) network analysis
#'
#' Differential expression and GSEA treat genes independently or grouped
#' only by shared pathway membership. This step adds a third lens: which
#' significant genes' *protein products are known to physically interact*,
#' and among those, which genes are "hubs" — connected to many others,
#' and therefore plausible regulatory bottlenecks worth following up on
#' experimentally.
#'
#' We query STRING (https://string-db.org), a public database of known
#' and predicted protein-protein interactions, via the `STRINGdb`
#' Bioconductor package, and rank genes by network degree (number of
#' interaction partners) using `igraph`.

#' Build a STRING PPI network from the most significant DESeq2 genes.
#'
#' Of the genes significant at padj < 0.05, we take only the `top_n`
#' most significant: a full-size network would be too dense and slow to
#' query/plot meaningfully for an introductory analysis, and the
#' strongest hits are the most trustworthy candidates for hub detection
#' anyway.
#'
#' @param results_table a DESeqResults, from get_deseq_results()
#' @param top_n how many of the most significant genes to include
#' @param score_threshold STRING interaction confidence (0-1000); 400 is
#'   STRING's own "medium confidence" cutoff
#' @param cache_dir where STRINGdb caches its downloaded reference files,
#'   so repeated runs don't re-download them
#' @return list(graph = igraph network, node_table = data.frame of every
#'   mapped gene with its network degree, sorted most- to least-connected)
build_ppi_network <- function(results_table, top_n = 150, score_threshold = 400,
                               cache_dir = "data/string_db") {
  library(STRINGdb)
  library(igraph)

  if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)

  results_df <- as.data.frame(results_table)
  results_df$gene_id <- rownames(results_df)
  results_df <- results_df[!is.na(results_df$padj) & results_df$padj < 0.05, ]
  results_df <- results_df[order(results_df$padj), ]
  top_genes <- head(results_df, top_n)

  # species = 7227 is Drosophila melanogaster's NCBI taxonomy ID.
  string_db <- STRINGdb$new(
    version = "12.0", species = 7227,
    score_threshold = score_threshold, input_directory = cache_dir
  )
  mapped <- string_db$map(top_genes, "gene_id", removeUnmappedRows = TRUE)
  graph <- string_db$get_subnetwork(mapped$STRING_id)

  # STRING IDs (e.g. "7227.FBpp0...") aren't readable on their own; join
  # in the common gene symbol for labeling plots and tables.
  proteins <- string_db$get_proteins()
  node_table <- merge(
    mapped, proteins[, c("protein_external_id", "preferred_name")],
    by.x = "STRING_id", by.y = "protein_external_id", all.x = TRUE
  )
  node_table$degree <- degree(graph)[node_table$STRING_id]
  node_table <- node_table[order(-node_table$degree), ]
  node_table <- node_table[, c(
    "preferred_name", "gene_id", "STRING_id", "degree",
    "log2FoldChange", "padj"
  )]
  colnames(node_table)[1] <- "gene_symbol"
  rownames(node_table) <- NULL

  message(
    "Built PPI network: ", vcount(graph), " of ", nrow(top_genes),
    " top significant genes mapped to STRING, ", ecount(graph), " interactions"
  )

  list(graph = graph, node_table = node_table)
}

#' The most-connected genes in the PPI network — the candidate hub genes.
#'
#' @param network_result output of build_ppi_network()
#' @param top_n how many top hub genes to return
#' @return data.frame, the top_n rows of node_table
get_hub_genes <- function(network_result, top_n = 15) {
  head(network_result$node_table, top_n)
}

#' Save the full ranked node table (every mapped gene and its network
#' degree, sorted most- to least-connected).
#'
#' @param network_result output of build_ppi_network()
#' @return path to the saved CSV
save_hub_genes_csv <- function(network_result, output_dir = "output") {
  if (!dir.exists(output_dir)) dir.create(output_dir)
  path <- file.path(output_dir, "network_hub_genes.csv")
  write.csv(network_result$node_table, path, row.names = FALSE)
  path
}

#' Visualize the PPI network: node size by degree, node color by
#' direction of regulation, labels shown only for hub genes to keep a
#' ~150-gene network legible.
#'
#' Genes with no known interactions among this gene set (degree 0) are
#' dropped from the plot only — they contribute nothing to a network
#' picture, though they're still recorded in network_hub_genes.csv.
#'
#' @param network_result output of build_ppi_network()
#' @param top_n_labels how many top hub genes to label
#' @return path to the saved PNG
plot_ppi_network <- function(network_result, top_n_labels = 15, output_dir = "output") {
  library(igraph)

  if (!dir.exists(output_dir)) dir.create(output_dir)

  graph <- network_result$graph
  node_table <- network_result$node_table

  connected_graph <- induced_subgraph(graph, V(graph)[degree(graph) > 0])

  node_order <- match(V(connected_graph)$name, node_table$STRING_id)
  gene_symbol <- node_table$gene_symbol[node_order]
  log2fc <- node_table$log2FoldChange[node_order]
  gene_degree <- degree(connected_graph)

  hub_ids <- head(node_table, top_n_labels)$STRING_id
  V(connected_graph)$label <- ifelse(V(connected_graph)$name %in% hub_ids, gene_symbol, NA)
  V(connected_graph)$size <- 3 + 12 * (gene_degree / max(gene_degree))
  V(connected_graph)$color <- ifelse(log2fc > 0, "firebrick", "steelblue")

  path <- file.path(output_dir, "ppi_network.png")
  png(path, width = 1000, height = 1000)
  plot(
    connected_graph,
    layout = layout_with_fr(connected_graph),
    vertex.label.cex = 0.8,
    vertex.label.color = "black",
    vertex.frame.color = NA,
    edge.color = "grey80",
    edge.width = 0.5,
    main = paste0(
      "STRING PPI network (top ", top_n_labels, " hub genes labeled)\n",
      "red = upregulated, blue = downregulated in knockdown"
    )
  )
  dev.off()
  path
}

#' Bar chart of the top hub genes by network degree, colored by direction
#' of regulation.
#'
#' @param hub_genes data.frame, from get_hub_genes()
#' @return path to the saved PNG
plot_hub_genes_barplot <- function(hub_genes, output_dir = "output") {
  library(ggplot2)

  if (!dir.exists(output_dir)) dir.create(output_dir)

  hub_genes$direction <- ifelse(hub_genes$log2FoldChange > 0, "Up in knockdown", "Down in knockdown")
  hub_genes$gene_symbol <- factor(hub_genes$gene_symbol, levels = rev(hub_genes$gene_symbol))

  hub_barplot <- ggplot(hub_genes, aes(x = degree, y = gene_symbol, fill = direction)) +
    geom_col() +
    scale_fill_manual(values = c("Up in knockdown" = "firebrick", "Down in knockdown" = "steelblue")) +
    labs(
      title = "Top hub genes by STRING network degree",
      x = "Degree (number of known interaction partners)",
      y = NULL,
      fill = NULL
    ) +
    theme_minimal()

  path <- file.path(output_dir, "hub_genes_barplot.png")
  ggsave(path, hub_barplot, width = 8, height = max(4, 0.3 * nrow(hub_genes) + 1))
  path
}
