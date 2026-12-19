library(tximport)

samples <- c(
  "N61311_untreated",
  "N61311_dex",
  "N61311_albuterol",
  "N052611_untreated"
)

files <- file.path(
  "results/kallisto",
  samples,
  "abundance.tsv"
)

names(files) <- samples

if (!all(file.exists(files))) {
  stop("Kallisto files not found.")
}

tx2gene <- read.delim(
  "HW4/data/tx2gene_full.tsv",
  stringsAsFactors = FALSE
)

if (anyDuplicated(tx2gene$transcript_id)) {
  stop("Duplicated transcript IDs.")
}

txi <- tximport(
  files,
  type = "kallisto",
  tx2gene = tx2gene,
  ignoreAfterBar = TRUE
)

counts <- txi$counts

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
  data.frame(gene_id = rownames(counts), counts,
             check.names = FALSE),
  "HW4/results/integrated/kallisto_gene_counts.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  sample_summary,
  "HW4/results/qc/kallisto_sample_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(dim(counts))
print(sample_summary)
