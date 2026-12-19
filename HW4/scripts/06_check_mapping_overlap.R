mapping <- read.delim(
  "HW4/results/qc/entrez_ensembl_mapping.tsv",
  colClasses = "character"
)

provided <- read.delim(
  "HW4/data/DEG_data_lung_V3.tsv",
  check.names = FALSE,
  colClasses = c("character", rep("numeric", 16))
)

fc <- read.delim(
  "HW4/results/integrated/featurecounts_gene_counts.tsv"
)

kal <- read.delim(
  "HW4/results/integrated/kallisto_gene_counts.tsv"
)

pairs <- unique(mapping[, c("ENTREZID", "ENSEMBL")])

entrez_n <- table(pairs$ENTREZID)
ensembl_n <- table(pairs$ENSEMBL)

one_to_one <- pairs[
  as.integer(entrez_n[pairs$ENTREZID]) == 1 &
  as.integer(ensembl_n[pairs$ENSEMBL]) == 1,
  ,
  drop = FALSE
]

provided_ids <- as.character(provided$gene)

fc_ids <- sub("\\..*$", "", fc$gene_id)
kal_ids <- sub("\\..*$", "", kal$gene_id)

fc_unique <- unique(fc_ids)
kal_unique <- unique(kal_ids)

mapped_provided <- one_to_one[
  one_to_one$ENTREZID %in% provided_ids,
]

common <- mapped_provided[
  mapped_provided$ENSEMBL %in% fc_unique &
  mapped_provided$ENSEMBL %in% kal_unique,
]

summary <- data.frame(
  total_mapping_pairs = nrow(pairs),
  entrez_with_multiple_ensembl = sum(entrez_n > 1),
  ensembl_with_multiple_entrez = sum(ensembl_n > 1),
  one_to_one_pairs = nrow(one_to_one),
  provided_genes_with_one_to_one_mapping = nrow(mapped_provided),
  matched_in_featurecounts = sum(
    mapped_provided$ENSEMBL %in% fc_unique
  ),
  matched_in_kallisto = sum(
    mapped_provided$ENSEMBL %in% kal_unique
  ),
  common_genes_all_three_matrices = nrow(common)
)

write.table(
  one_to_one,
  "HW4/results/qc/entrez_ensembl_one_to_one.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  common,
  "HW4/results/qc/common_gene_mapping.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  summary,
  "HW4/results/qc/gene_overlap_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(summary)
