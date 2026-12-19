counts_data <- read.delim(
  "HW4/results/integrated/count_matrix_24_profiles.tsv",
  check.names = FALSE
)

metadata <- read.delim(
  "HW4/results/integrated/metadata_24_profiles.tsv"
)

counts <- as.matrix(counts_data[, -1])
storage.mode(counts) <- "numeric"

methods <- metadata$quantification_method[
  match(colnames(counts), metadata$profile_id)
]

result <- data.frame(
  sample_id = colnames(counts),
  method = methods,
  non_integer_values = colSums(
    abs(counts - round(counts)) > 1e-8
  ),
  total_values = nrow(counts)
)

print(result)

write.table(
  result,
  "HW4/results/qc/count_types_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
