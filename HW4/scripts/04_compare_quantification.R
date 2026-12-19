fc <- read.delim(
  "HW4/results/qc/featurecounts_sample_summary.tsv"
)

kal <- read.delim(
  "HW4/results/qc/kallisto_sample_summary.tsv"
)

comparison <- merge(
  fc,
  kal,
  by = "sample_id",
  suffixes = c("_featureCounts", "_Kallisto"),
  sort = FALSE
)

comparison$library_size_difference <-
  comparison$library_size_Kallisto -
  comparison$library_size_featureCounts

comparison$library_size_ratio <-
  comparison$library_size_Kallisto /
  comparison$library_size_featureCounts

comparison$genes_ge_1_difference <-
  comparison$genes_count_ge_1_Kallisto -
  comparison$genes_count_ge_1_featureCounts

comparison$genes_ge_10_difference <-
  comparison$genes_count_ge_10_Kallisto -
  comparison$genes_count_ge_10_featureCounts

write.table(
  comparison,
  "HW4/results/qc/quantification_comparison.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(comparison)
