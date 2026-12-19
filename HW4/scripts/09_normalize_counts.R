library(edgeR)

counts_data <- read.delim(
  "HW4/results/integrated/count_matrix_24_profiles.tsv",
  check.names = FALSE
)

metadata <- read.delim(
  "HW4/results/integrated/metadata_24_profiles.tsv",
  stringsAsFactors = FALSE
)

counts <- as.matrix(counts_data[, -1])
storage.mode(counts) <- "numeric"

rownames(counts) <- counts_data$gene_id

metadata <- metadata[
  match(colnames(counts), metadata$profile_id),
]

if (anyNA(metadata$profile_id)) {
  stop("Metadata does not match count matrix.")
}

y <- DGEList(counts = counts)

y <- calcNormFactors(
  y,
  method = "TMM"
)

logCPM <- cpm(
  y,
  log = TRUE,
  prior.count = 2,
  normalized.lib.sizes = TRUE
)

normalization_summary <- data.frame(
  sample_id = colnames(counts),
  method = metadata$quantification_method,
  library_size = y$samples$lib.size,
  TMM_factor = y$samples$norm.factors,
  effective_library_size = y$samples$lib.size *
    y$samples$norm.factors
)

write.table(
  data.frame(
    gene_id = rownames(logCPM),
    logCPM,
    check.names = FALSE
  ),
  "HW4/results/integrated/logCPM_24_profiles.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  normalization_summary,
  "HW4/results/qc/tmm_normalization_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(normalization_summary)
cat("Dimensions:", dim(logCPM), "\n")
