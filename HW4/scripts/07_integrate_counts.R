provided <- read.delim(
  "HW4/data/DEG_data_lung_V3.tsv",
  check.names = FALSE,
  colClasses = c("character", rep("numeric", 16))
)

metadata <- read.delim(
  "HW4/data/samples_metadata_16.tsv",
  colClasses = "character"
)

mapping <- read.delim(
  "HW4/results/qc/common_gene_mapping.tsv",
  colClasses = "character"
)

fc <- read.delim(
  "HW4/results/integrated/featurecounts_gene_counts.tsv",
  check.names = FALSE
)

kal <- read.delim(
  "HW4/results/integrated/kallisto_gene_counts.tsv",
  check.names = FALSE
)

if (anyDuplicated(mapping$ENTREZID) ||
    anyDuplicated(mapping$ENSEMBL)) {
  stop("Mapping is not one-to-one.")
}

fc_ids <- sub("\\..*$", "", fc$gene_id)
kal_ids <- sub("\\..*$", "", kal$gene_id)

if (anyDuplicated(fc_ids) || anyDuplicated(kal_ids)) {
  stop("Duplicated gene IDs after removing version suffixes.")
}

provided_ids <- match(mapping$ENTREZID, provided$gene)
fc_indices <- match(mapping$ENSEMBL, fc_ids)
kal_indices <- match(mapping$ENSEMBL, kal_ids)

if (anyNA(provided_ids) ||
    anyNA(fc_indices) ||
    anyNA(kal_indices)) {
  stop("Some genes cannot be matched.")
}

provided_samples <- metadata$sample_id

provided_counts <- as.matrix(
  provided[provided_ids, provided_samples]
)

fc_counts <- as.matrix(
  fc[fc_indices, 2:5]
)

kal_counts <- as.matrix(
  kal[kal_indices, 2:5]
)

storage.mode(provided_counts) <- "numeric"
storage.mode(fc_counts) <- "numeric"
storage.mode(kal_counts) <- "numeric"

rownames(provided_counts) <- mapping$ENTREZID
rownames(fc_counts) <- mapping$ENTREZID
rownames(kal_counts) <- mapping$ENTREZID

colnames(fc_counts) <- paste0(
  colnames(fc_counts),
  "_featureCounts"
)

colnames(kal_counts) <- paste0(
  colnames(kal_counts),
  "_Kallisto"
)

counts_24 <- cbind(
  provided_counts,
  fc_counts,
  kal_counts
)

if (anyNA(counts_24) || any(!is.finite(counts_24))) {
  stop("Invalid values in integrated matrix.")
}

if (any(counts_24 < 0)) {
  stop("Negative counts detected.")
}

hw3_metadata <- data.frame(
  biological_sample = c(
    "N61311_untreated",
    "N61311_dex",
    "N61311_albuterol",
    "N052611_untreated"
  ),
  donor = c(
    "N61311", "N61311", "N61311", "N052611"
  ),
  treatment = c(
    "Control", "Dex", "Albuterol", "Control"
  ),
  stringsAsFactors = FALSE
)

make_metadata <- function(method) {
  result <- hw3_metadata
  result$profile_id <- paste0(
    result$biological_sample, "_", method
  )
  result$quantification_method <- method
  result
}

provided_metadata <- data.frame(
  profile_id = metadata$sample_id,
  biological_sample = metadata$sample_id,
  donor = metadata$donor,
  treatment = metadata$treatment,
  quantification_method = "Provided",
  stringsAsFactors = FALSE
)

fc_metadata <- make_metadata("featureCounts")
kal_metadata <- make_metadata("Kallisto")

metadata_24 <- rbind(
  provided_metadata,
  fc_metadata,
  kal_metadata
)

metadata_24 <- metadata_24[
  match(colnames(counts_24), metadata_24$profile_id),
]

if (anyNA(metadata_24$profile_id)) {
  stop("Metadata does not match count matrix.")
}

dir.create(
  "HW4/results/integrated",
  recursive = TRUE,
  showWarnings = FALSE
)

write.table(
  data.frame(
    gene_id = rownames(counts_24),
    counts_24,
    check.names = FALSE
  ),
  "HW4/results/integrated/count_matrix_24_profiles.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  metadata_24,
  "HW4/results/integrated/metadata_24_profiles.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(dim(counts_24))
print(table(metadata_24$quantification_method))
print(table(metadata_24$treatment))
