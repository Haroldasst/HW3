data <- read.delim(
  "HW4/results/integrated/logCPM_24_profiles.tsv",
  check.names = FALSE
)

metadata <- read.delim(
  "HW4/results/integrated/metadata_24_profiles.tsv"
)

counts <- as.matrix(data[, -1])
storage.mode(counts) <- "numeric"

rownames(counts) <- data$gene_id

metadata <- metadata[
  match(colnames(counts), metadata$profile_id),
]

cor_matrix <- cor(counts, method = "pearson")

idx <- which(upper.tri(cor_matrix), arr.ind = TRUE)

pairs <- data.frame(
  sample1 = colnames(cor_matrix)[idx[, 1]],
  sample2 = colnames(cor_matrix)[idx[, 2]],
  method1 = metadata$quantification_method[idx[, 1]],
  method2 = metadata$quantification_method[idx[, 2]],
  correlation = cor_matrix[idx]
)

pairs$comparison <- vapply(
  seq_len(nrow(pairs)),
  function(i) {
    paste(
      sort(c(pairs$method1[i], pairs$method2[i])),
      collapse = " vs "
    )
  },
  character(1)
)

groups <- split(pairs, pairs$comparison)

summary <- do.call(
  rbind,
  lapply(names(groups), function(x) {
    values <- groups[[x]]$correlation

    data.frame(
      comparison = x,
      n_pairs = length(values),
      mean_correlation = mean(values),
      sd = sd(values),
      min = min(values),
      max = max(values)
    )
  })
)

write.table(
  summary,
  "HW4/results/pca/correlation_group_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  pairs,
  "HW4/results/pca/sample_pair_correlations.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(summary)
