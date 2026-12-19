counts_data <- read.delim(
  "HW4/results/integrated/count_matrix_24_profiles.tsv",
  check.names = FALSE
)

logcpm_data <- read.delim(
  "HW4/results/integrated/logCPM_24_profiles.tsv",
  check.names = FALSE
)

metadata <- read.delim(
  "HW4/results/integrated/metadata_24_profiles.tsv",
  stringsAsFactors = FALSE
)

if (!identical(counts_data$gene_id, logcpm_data$gene_id)) {
  stop("Gene IDs do not match.")
}

counts <- as.matrix(counts_data[, -1])
logCPM <- as.matrix(logcpm_data[, -1])

storage.mode(counts) <- "numeric"
storage.mode(logCPM) <- "numeric"

rownames(counts) <- counts_data$gene_id
rownames(logCPM) <- logcpm_data$gene_id

if (!identical(colnames(counts), metadata$profile_id)) {
  stop("Sample metadata does not match.")
}

keep <- rowSums(counts >= 10) >= 2

counts_filtered <- counts[keep, , drop = FALSE]
logCPM_filtered <- logCPM[keep, , drop = FALSE]

pca <- prcomp(
  t(logCPM_filtered),
  center = TRUE,
  scale. = FALSE
)

variance <- pca$sdev^2 / sum(pca$sdev^2) * 100

pca_results <- data.frame(
  profile_id = colnames(logCPM_filtered),
  metadata,
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

correlation <- cor(
  logCPM_filtered,
  method = "pearson"
)

dir.create(
  "HW4/results/pca",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "HW4/figures",
  recursive = TRUE,
  showWarnings = FALSE
)

write.table(
  pca_results,
  "HW4/results/pca/pca_scores.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  data.frame(
    PC = paste0("PC", seq_along(variance)),
    variance_explained = variance,
    cumulative_variance = cumsum(variance)
  ),
  "HW4/results/pca/pca_variance.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  cbind(
    sample_id = rownames(correlation),
    as.data.frame(correlation, check.names = FALSE)
  ),
  "HW4/results/pca/sample_correlations.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

make_pca_plot <- function(color_by, shape_by, filename) {

  color_group <- factor(metadata[[color_by]])
  shape_group <- factor(metadata[[shape_by]])

  colors <- hcl.colors(
    nlevels(color_group),
    palette = "Dark 3"
  )

  shapes <- c(16, 17, 15, 18, 3, 7, 8, 4)

  labels <- gsub(
    "_featureCounts", "_FC",
    metadata$profile_id
  )

  labels <- gsub(
    "_Kallisto", "_Kal",
    labels
  )

  png(
    paste0("HW4/figures/", filename),
    width = 1800,
    height = 1400,
    res = 180
  )

  plot(
    pca$x[, 1],
    pca$x[, 2],
    col = colors[as.integer(color_group)],
    pch = shapes[as.integer(shape_group)],
    xlab = sprintf("PC1 (%.2f%%)", variance[1]),
    ylab = sprintf("PC2 (%.2f%%)", variance[2]),
    main = paste("PCA:", color_by, "and", shape_by),
    cex = 1.2
  )

  text(
    pca$x[, 1],
    pca$x[, 2],
    labels = labels,
    pos = 3,
    cex = 0.45
  )

  legend(
    "topright",
    legend = levels(color_group),
    col = colors,
    pch = 16,
    title = color_by,
    cex = 0.75
  )

  legend(
    "bottomright",
    legend = levels(shape_group),
    pch = shapes[seq_along(levels(shape_group))],
    title = shape_by,
    cex = 0.75
  )

  dev.off()
}

make_pca_plot(
  "quantification_method",
  "treatment",
  "PCA_by_method.png"
)

make_pca_plot(
  "treatment",
  "quantification_method",
  "PCA_by_treatment.png"
)

make_pca_plot(
  "donor",
  "quantification_method",
  "PCA_by_donor.png"
)

png(
  "HW4/figures/sample_correlation_heatmap.png",
  width = 1800,
  height = 1600,
  res = 180
)

heatmap(
  correlation,
  symm = TRUE,
  scale = "none",
  margins = c(12, 12),
  main = "Sample-to-sample Pearson correlations"
)

dev.off()

cat("Genes before filtering:", nrow(counts), "\n")
cat("Genes after filtering:", sum(keep), "\n")
cat("Samples:", ncol(counts), "\n")
cat("PC1 variance:", round(variance[1], 2), "%\n")
cat("PC2 variance:", round(variance[2], 2), "%\n")
cat(
  "PC1 + PC2:",
  round(sum(variance[1:2]), 2),
  "%\n"
)

cat("PCA and correlation analysis completed.\n")
