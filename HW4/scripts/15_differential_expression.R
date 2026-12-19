library(DESeq2)

counts_data <- read.delim(
  "HW4/data/DEG_data_lung_V3.tsv",
  check.names = FALSE,
  colClasses = c("character", rep("numeric", 16))
)

metadata <- read.delim(
  "HW4/data/samples_metadata_deseq2.tsv",
  stringsAsFactors = FALSE
)

metadata$treatment <- factor(
  metadata$treatment,
  levels = c("Control", "Dex")
)

rownames(metadata) <- metadata$sample_id

if (!all(metadata$sample_id %in% colnames(counts_data))) {
  stop("Some sample IDs missing.")
}

counts <- as.matrix(
  counts_data[, metadata$sample_id]
)

rownames(counts) <- counts_data$gene

if (anyNA(counts) || any(counts < 0)) {
  stop("Invalid count values.")
}

if (any(counts != round(counts))) {
  stop("Counts must be integers.")
}

storage.mode(counts) <- "integer"

keep <- rowSums(counts) >= 10

counts <- counts[keep, , drop = FALSE]

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = metadata,
  design = ~ treatment
)

dds <- DESeq(dds)

res <- results(
  dds,
  contrast = c("treatment", "Dex", "Control"),
  alpha = 0.05
)

results_df <- as.data.frame(res)
results_df$gene_id <- rownames(results_df)

results_df <- results_df[
  order(results_df$padj, na.last = TRUE),
]

significant <- subset(
  results_df,
  !is.na(padj) & padj < 0.05
)

upregulated <- subset(
  significant,
  log2FoldChange > 0
)

downregulated <- subset(
  significant,
  log2FoldChange < 0
)

normalized_counts <- counts(dds, normalized = TRUE)

dir.create(
  "HW4/results/deseq2",
  recursive = TRUE,
  showWarnings = FALSE
)

write.table(
  results_df,
  "HW4/results/deseq2/DESeq2_all_results.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  significant,
  "HW4/results/deseq2/DESeq2_significant_genes.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  data.frame(
    gene_id = rownames(normalized_counts),
    normalized_counts,
    check.names = FALSE
  ),
  "HW4/results/deseq2/DESeq2_normalized_counts.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

summary_table <- data.frame(
  total_genes_input = nrow(counts_data),
  genes_after_filtering = nrow(counts),
  significant_DEGs = nrow(significant),
  upregulated = nrow(upregulated),
  downregulated = nrow(downregulated)
)

write.table(
  summary_table,
  "HW4/results/deseq2/DESeq2_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(summary_table)
print(resultsNames(dds))
