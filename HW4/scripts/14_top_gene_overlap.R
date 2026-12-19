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

top_n <- 100

results <- do.call(
  rbind,
  lapply(seq_len(nrow(samples)), function(i) {
    do.call(
      rbind,
      lapply(methods, function(m) {
        x <- counts[, samples[[m[1]]][i]]
        y <- counts[, samples[[m[2]]][i]]

        top_x <- rownames(counts)[
          order(x, decreasing = TRUE)[1:top_n]
        ]

        top_y <- rownames(counts)[
          order(y, decreasing = TRUE)[1:top_n]
        ]

        overlap <- length(intersect(top_x, top_y))
        union <- length(union(top_x, top_y))

        data.frame(
          biological_sample = samples$biological_sample[i],
          comparison = paste(m, collapse = " vs "),
          top_n = top_n,
          overlapping_genes = overlap,
          jaccard_index = overlap / union
        )
      })
    )
  })
)

summary <- aggregate(
  cbind(overlapping_genes, jaccard_index) ~ comparison,
  data = results,
  FUN = mean
)

write.table(
  results,
  "HW4/results/qc/top100_gene_overlap.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  summary,
  "HW4/results/qc/top100_gene_overlap_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(results)
print(summary)
