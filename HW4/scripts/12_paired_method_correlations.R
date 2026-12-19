data <- read.delim(
  "HW4/results/integrated/logCPM_24_profiles.tsv",
  check.names = FALSE
)

counts <- as.matrix(data[, -1])
storage.mode(counts) <- "numeric"
rownames(counts) <- data$gene_id

samples <- data.frame(
  biological_sample = c(
    "N61311_untreated",
    "N61311_dex",
    "N61311_albuterol",
    "N052611_untreated"
  ),
  Provided = c(
    "GSM1275862",
    "GSM1275863",
    "GSM1275864",
    "GSM1275866"
  ),
  featureCounts = c(
    "N61311_untreated_featureCounts",
    "N61311_dex_featureCounts",
    "N61311_albuterol_featureCounts",
    "N052611_untreated_featureCounts"
  ),
  Kallisto = c(
    "N61311_untreated_Kallisto",
    "N61311_dex_Kallisto",
    "N61311_albuterol_Kallisto",
    "N052611_untreated_Kallisto"
  )
)

methods <- list(
  c("Provided", "featureCounts"),
  c("Provided", "Kallisto"),
  c("featureCounts", "Kallisto")
)

results <- do.call(
  rbind,
  lapply(seq_len(nrow(samples)), function(i) {
    do.call(
      rbind,
      lapply(methods, function(m) {
        x <- counts[, samples[[m[1]]][i]]
        y <- counts[, samples[[m[2]]][i]]

        data.frame(
          biological_sample = samples$biological_sample[i],
          comparison = paste(m, collapse = " vs "),
          pearson = cor(x, y, method = "pearson"),
          spearman = cor(x, y, method = "spearman"),
          n_genes = length(x)
        )
      })
    )
  })
)

write.table(
  results,
  "HW4/results/qc/paired_method_correlations.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(results)
