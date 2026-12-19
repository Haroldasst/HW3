library(clusterProfiler)
library(msigdbr)
library(ggplot2)

res <- read.delim(
  "HW4/results/deseq2/DESeq2_all_results.tsv",
  stringsAsFactors = FALSE
)

res$gene_id <- as.character(res$gene_id)

keep <- !is.na(res$stat) &
  is.finite(res$stat) &
  !is.na(res$gene_id)

ranked <- res$stat[keep]
names(ranked) <- res$gene_id[keep]

if (anyDuplicated(names(ranked))) {
  stop("Duplicated gene IDs in ranked list.")
}

ranked <- sort(ranked, decreasing = TRUE)

hallmark <- msigdbr(
  db_species = "HS",
  species = "Homo sapiens",
  collection = "H"
)

term2gene <- unique(data.frame(
  term = hallmark$gs_name,
  gene = as.character(hallmark$ncbi_gene)
))

term2gene <- subset(
  term2gene,
  !is.na(gene) & gene != ""
)

term2name <- unique(data.frame(
  term = hallmark$gs_name,
  name = hallmark$gs_description
))

matched_genes <- intersect(
  names(ranked),
  term2gene$gene
)

if (length(matched_genes) == 0) {
  stop("No matching genes between DESeq2 and Hallmark.")
}

gsea <- GSEA(
  geneList = ranked,
  TERM2GENE = term2gene,
  TERM2NAME = term2name,
  minGSSize = 15,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  eps = 0,
  seed = TRUE,
  by = "fgsea",
  verbose = TRUE
)

gsea_df <- as.data.frame(gsea)

significant <- subset(
  gsea_df,
  !is.na(p.adjust) & p.adjust < 0.05
)

positive <- subset(
  significant,
  NES > 0
)

negative <- subset(
  significant,
  NES < 0
)

dir.create(
  "HW4/results/enrichment/GSEA",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "HW4/figures/GSEA",
  recursive = TRUE,
  showWarnings = FALSE
)

write.table(
  gsea_df,
  "HW4/results/enrichment/GSEA/Hallmark_GSEA_all.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  significant,
  "HW4/results/enrichment/GSEA/Hallmark_GSEA_significant.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  data.frame(
    gene_id = names(ranked),
    Wald_statistic = as.numeric(ranked)
  ),
  "HW4/results/enrichment/GSEA/ranked_genes.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  term2gene,
  "HW4/results/enrichment/GSEA/Hallmark_TERM2GENE.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

summary_table <- data.frame(
  ranked_genes = length(ranked),
  matched_genes = length(matched_genes),
  tested_gene_sets = nrow(gsea_df),
  significant_gene_sets = nrow(significant),
  positively_enriched = nrow(positive),
  negatively_enriched = nrow(negative),
  msigdb_version = paste(unique(hallmark$db_version), collapse = ",")
)

write.table(
  summary_table,
  "HW4/results/enrichment/GSEA/GSEA_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

if (nrow(gsea_df) > 0) {

  plot_data <- gsea_df[
    order(gsea_df$p.adjust),
  ]

  plot_data <- head(plot_data, 20)

  plot_data$neg_log10_padj <- -log10(
    pmax(plot_data$p.adjust, .Machine$double.xmin)
  )

  p1 <- ggplot(
    plot_data,
    aes(
      x = NES,
      y = reorder(Description, NES),
      size = setSize,
      color = neg_log10_padj
    )
  ) +
    geom_point() +
    scale_color_gradient(low = "blue", high = "red") +
    labs(
      title = "GSEA Hallmark: Top 20 gene sets",
      x = "Normalized Enrichment Score (NES)",
      y = NULL,
      size = "Gene set size",
      color = "-log10 adjusted p-value"
    ) +
    theme_bw()

  p2 <- ggplot(
    plot_data,
    aes(
      x = reorder(Description, NES),
      y = NES,
      fill = NES > 0
    )
  ) +
    geom_col() +
    geom_hline(yintercept = 0, linetype = 2) +
    coord_flip() +
    scale_fill_manual(
      values = c("TRUE" = "firebrick", "FALSE" = "steelblue"),
      labels = c("FALSE" = "Negative", "TRUE" = "Positive")
    ) +
    labs(
      title = "GSEA Hallmark: Enrichment direction",
      x = NULL,
      y = "NES",
      fill = "Enrichment"
    ) +
    theme_bw()

  ggsave(
    "HW4/figures/GSEA/Hallmark_dotplot.png",
    p1,
    width = 12,
    height = 9,
    dpi = 180
  )

  ggsave(
    "HW4/figures/GSEA/Hallmark_NES_barplot.png",
    p2,
    width = 12,
    height = 9,
    dpi = 180
  )
}

saveRDS(
  gsea,
  "HW4/results/enrichment/GSEA/Hallmark_GSEA.rds"
)

print(summary_table)
print(significant[, c(
  "ID", "Description", "NES", "pvalue", "p.adjust"
)])

cat("GSEA completed successfully.\n")
