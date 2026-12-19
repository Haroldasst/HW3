data <- read.delim(
  "HW4/results/qc/paired_method_correlations.tsv"
)

groups <- split(data, data$comparison)

summary <- do.call(
  rbind,
  lapply(names(groups), function(x) {
    d <- groups[[x]]

    data.frame(
      comparison = x,
      n_samples = nrow(d),
      mean_pearson = mean(d$pearson),
      sd_pearson = sd(d$pearson),
      mean_spearman = mean(d$spearman),
      sd_spearman = sd(d$spearman),
      min_pearson = min(d$pearson),
      max_pearson = max(d$pearson)
    )
  })
)

write.table(
  summary,
  "HW4/results/qc/paired_correlation_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(summary)
