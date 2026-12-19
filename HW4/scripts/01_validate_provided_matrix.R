counts <- read.delim(
  "data/DEG_data_lung_V3.tsv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

metadata <- read.delim(
  "data/samples_metadata_16.tsv",
  stringsAsFactors = FALSE
)

sample_cols <- setdiff(colnames(counts), "gene")

if (nrow(counts) != 39376) {
  stop("Unexpected number of genes.")
}

if (length(sample_cols) != 16) {
  stop("Expected 16 samples.")
}

if (anyDuplicated(counts$gene)) {
  stop("Duplicated gene identifiers.")
}

if (anyDuplicated(sample_cols)) {
  stop("Duplicated sample identifiers.")
}

if (!setequal(sample_cols, metadata$sample_id)) {
  stop("Sample IDs do not match metadata.")
}

count_matrix <- do.call(
  cbind,
  lapply(counts[sample_cols], as.numeric)
)

rownames(count_matrix) <- counts$gene
colnames(count_matrix) <- sample_cols

if (any(count_matrix < 0)) {
  stop("Negative counts.")
}

if (any(count_matrix != round(count_matrix))) {
  stop("Non-integer counts.")
}

metadata <- metadata[match(sample_cols, metadata$sample_id), ]

sample_summary <- data.frame(
  sample_id = sample_cols,
  donor = metadata$donor,
  treatment = metadata$treatment,
  library_size = colSums(count_matrix),
  genes_count_ge_1 = colSums(count_matrix >= 1),
  genes_count_ge_10 = colSums(count_matrix >= 10)
)

dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)

write.table(
  sample_summary,
  "results/qc/provided_matrix_sample_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  metadata,
  "results/qc/samples_metadata_16_ordered.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("Genes:", nrow(count_matrix), "\n")
cat("Samples:", ncol(count_matrix), "\n")
cat("Zero-count genes:", sum(rowSums(count_matrix) == 0), "\n")
