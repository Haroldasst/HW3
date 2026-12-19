library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)
library(ggplot2)

res <- read.delim(
  "HW4/results/deseq2/DESeq2_all_results.tsv",
  stringsAsFactors = FALSE
)

res$gene_id <- as.character(res$gene_id)

stopifnot(
  is.numeric(res$padj),
  is.numeric(res$log2FoldChange)
)

universe <- unique(res$gene_id)

significant <- subset(
  res,
  !is.na(padj) & padj < 0.05
)

upregulated <- unique(
  significant$gene_id[
    significant$log2FoldChange > 0
  ]
)

downregulated <- unique(
  significant$gene_id[
    significant$log2FoldChange < 0
  ]
)

ora_up <- enrichGO(
  gene = upregulated,
  universe = universe,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  minGSSize = 10,
  maxGSSize = 500,
  readable = TRUE
)

ora_down <- enrichGO(
  gene = downregulated,
  universe = universe,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  minGSSize = 10,
  maxGSSize = 500,
  readable = TRUE
)

dir.create(
  "HW4/results/enrichment/ORA",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "HW4/figures/ORA",
  recursive = TRUE,
  showWarnings = FALSE
)

write.table(
  as.data.frame(ora_up),
  "HW4/results/enrichment/ORA/GO_BP_upregulated.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  as.data.frame(ora_down),
  "HW4/results/enrichment/ORA/GO_BP_downregulated.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

plot_ora <- function(result, name, title) {

  if (nrow(as.data.frame(result)) == 0) {
    cat("No enriched terms:", name, "\n")
    return(invisible(NULL))
  }

  p1 <- enrichplot::dotplot(
    result,
    showCategory = 20,
    title = title
  )

  p2 <- barplot(
    result,
    showCategory = 20,
    title = title
  )

  ggsave(
    paste0("HW4/figures/ORA/", name, "_dotplot.png"),
    p1,
    width = 11,
    height = 8,
    dpi = 180
  )

  ggsave(
    paste0("HW4/figures/ORA/", name, "_barplot.png"),
    p2,
    width = 11,
    height = 8,
    dpi = 180
  )
}

plot_ora(
  ora_up,
  "upregulated",
  "GO BP enrichment – Upregulated genes"
)

plot_ora(
  ora_down,
  "downregulated",
  "GO BP enrichment – Downregulated genes"
)

summary_table <- data.frame(
  category = c("Upregulated", "Downregulated"),
  input_genes = c(
    length(upregulated),
    length(downregulated)
  ),
  enriched_terms = c(
    nrow(as.data.frame(ora_up)),
    nrow(as.data.frame(ora_down))
  )
)

write.table(
  summary_table,
  "HW4/results/enrichment/ORA/ORA_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(summary_table)
