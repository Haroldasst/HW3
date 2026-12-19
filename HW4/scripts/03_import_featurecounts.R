fc <- read.delim(
  "results/featurecounts/gene_counts.txt",
  comment.char = "#",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

sample_cols <- grep(
  "results/alignment/.*\\.sorted\\.bam$",
  colnames(fc),
  value = TRUE
)

if (length(sample_cols) != 4) {
  stop("Expected 4 featureCounts samples.")
}

counts <- as.matrix(fc[, sample_cols])
storage.mode(counts) <- "numeric"

rownames(counts) <- fc$Geneid

colnames(counts) <- c(
  "N61311_untreated",
  "N61311_dex",
  "N61311_albuterol",
  "N052611_untreated"
)

if (anyDuplicated(rownames(counts))) {
  stop("Duplicated gene IDs.")
}

if (anyNA(counts) || any(counts < 0)) {
  stop("Invalid count values.")
}

sample_summary <- data.frame(
  sample_id = colnames(counts),
  library_size = colSums(counts),
  genes_count_ge_1 = colSums(counts >= 1),
  genes_count_ge_10 = colSums(counts >= 10)
)

dir.create(
  "HW4/results/integrated",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "HW4/results/qc",
  recursive = TRUE,
  showWarnings = FALSE
)

write.table(
  data.frame(
    gene_id = rownames(counts),
    counts,
    check.names = FALSE
  ),
  "HW4/results/integrated/featurecounts_gene_counts.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  sample_summary,
  "HW4/results/qc/featurecounts_sample_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(dim(counts))
print(sample_summary)
