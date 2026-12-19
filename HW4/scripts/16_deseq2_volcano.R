library(AnnotationDbi)
library(org.Hs.eg.db)

res <- read.delim(
  "HW4/results/deseq2/DESeq2_all_results.tsv"
)

res$gene_id <- as.character(res$gene_id)

res$SYMBOL <- mapIds(
  org.Hs.eg.db,
  keys = res$gene_id,
  column = "SYMBOL",
  keytype = "ENTREZID",
  multiVals = "first"
)

res$significance <- "Not significant"

res$significance[
  !is.na(res$padj) &
  res$padj < 0.05 &
  res$log2FoldChange > 0
] <- "Upregulated"

res$significance[
  !is.na(res$padj) &
  res$padj < 0.05 &
  res$log2FoldChange < 0
] <- "Downregulated"

res$neg_log10_padj <- -log10(
  pmax(res$padj, .Machine$double.xmin)
)

dir.create(
  "HW4/figures",
  showWarnings = FALSE,
  recursive = TRUE
)

png(
  "HW4/figures/DESeq2_volcano.png",
  width = 1800,
  height = 1400,
  res = 180
)

plot(
  res$log2FoldChange,
  res$neg_log10_padj,
  col = ifelse(
    res$significance == "Upregulated", "red",
    ifelse(
      res$significance == "Downregulated",
      "blue", "grey"
    )
  ),
  pch = 16,
  cex = 0.5,
  xlab = "Log2 Fold Change (Dex vs Control)",
  ylab = "-Log10 adjusted p-value",
  main = "Differential Gene Expression: Dex vs Control"
)

abline(h = -log10(0.05), lty = 2)
abline(v = 0, lty = 2)

legend(
  "topright",
  legend = c(
    "Upregulated",
    "Downregulated",
    "Not significant"
  ),
  col = c("red", "blue", "grey"),
  pch = 16,
  cex = 0.8,
  bty = "n"
)

dev.off()

top_genes <- res[
  !is.na(res$padj) & res$padj < 0.05,
]

top_genes <- top_genes[
  order(top_genes$padj),
]

write.table(
  head(top_genes, 30),
  "HW4/results/deseq2/DESeq2_top30_genes.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("Significant genes:", nrow(top_genes), "\n")
cat("Upregulated:", sum(top_genes$log2FoldChange > 0), "\n")
cat("Downregulated:", sum(top_genes$log2FoldChange < 0), "\n")
cat("Volcano plot created.\n")
