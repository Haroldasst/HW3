top30 <- read.delim(
  "HW4/results/deseq2/DESeq2_top30_genes.tsv",
  colClasses = c("character", rep("numeric", 0))
)

normalized <- read.delim(
  "HW4/results/deseq2/DESeq2_normalized_counts.tsv",
  check.names = FALSE
)

metadata <- read.delim(
  "HW4/data/samples_metadata_deseq2.tsv",
  stringsAsFactors = FALSE
)

selected_symbols <- c("DUSP1", "PER1", "FKBP5")

selected <- top30[
  match(selected_symbols, top30$SYMBOL),
]

if (anyNA(selected$gene_id)) {
  stop("Selected genes not found.")
}

samples <- colnames(normalized)[-1]

metadata <- metadata[
  match(samples, metadata$sample_id),
]

if (anyNA(metadata$sample_id)) {
  stop("Metadata does not match.")
}

counts <- as.matrix(normalized[, samples])
storage.mode(counts) <- "numeric"

rownames(counts) <- as.character(normalized$gene_id)

gene_ids <- as.character(selected$gene_id)

expression <- counts[gene_ids, , drop = FALSE]

rownames(expression) <- selected_symbols

log_expression <- log2(expression + 1)

heatmap_matrix <- t(scale(t(log_expression)))

heatmap_matrix[!is.finite(heatmap_matrix)] <- 0

dir.create(
  "HW4/figures",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "HW4/results/deseq2",
  recursive = TRUE,
  showWarnings = FALSE
)

write.table(
  selected,
  "HW4/results/deseq2/selected_genes.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  data.frame(
    gene = selected_symbols,
    log_expression,
    check.names = FALSE
  ),
  "HW4/results/deseq2/selected_gene_expression.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

png(
  "HW4/figures/DESeq2_selected_genes_heatmap.png",
  width = 1800,
  height = 1200,
  res = 180
)

heatmap(
  heatmap_matrix,
  Rowv = NA,
  Colv = NA,
  scale = "none",
  col = colorRampPalette(
    c("navy", "white", "firebrick3")
  )(100),
  margins = c(10, 8),
  main = "Expression of selected genes: Dex vs Control"
)

dev.off()

png(
  "HW4/figures/DESeq2_selected_genes_boxplots.png",
  width = 2100,
  height = 900,
  res = 180
)

par(mfrow = c(1, 3), mar = c(5, 4, 4, 1))

for (i in seq_along(selected_symbols)) {

  gene_expression <- log2(
    as.numeric(expression[i, ]) + 1
  )

  boxplot(
    gene_expression ~ metadata$treatment,
    col = c("lightblue", "mistyrose"),
    names = c("Control", "Dex"),
    xlab = "Treatment",
    ylab = "Log2 normalized counts + 1",
    main = selected_symbols[i]
  )

  stripchart(
    gene_expression ~ metadata$treatment,
    vertical = TRUE,
    method = "jitter",
    add = TRUE,
    pch = 19,
    col = "black"
  )
}

dev.off()

cat("Selected genes:", paste(selected_symbols, collapse = ", "), "\n")
cat("Heatmap and boxplots created.\n")
