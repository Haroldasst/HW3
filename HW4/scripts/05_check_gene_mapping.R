library(AnnotationDbi)
library(org.Hs.eg.db)

counts <- read.delim(
  "HW4/data/DEG_data_lung_V3.tsv",
  check.names = FALSE
)

entrez_ids <- as.character(counts$gene)

mapping <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = entrez_ids,
  keytype = "ENTREZID",
  columns = c("ENSEMBL", "SYMBOL")
)

mapping <- mapping[!is.na(mapping$ENSEMBL), ]

mapping$ENSEMBL <- sub(
  "\\..*$",
  "",
  mapping$ENSEMBL
)

mapping <- unique(
  mapping[, c("ENTREZID", "ENSEMBL", "SYMBOL")]
)

mapping_counts <- aggregate(
  ENSEMBL ~ ENTREZID,
  data = mapping,
  FUN = function(x) length(unique(x))
)

one_to_one <- mapping_counts$ENTREZID[
  mapping_counts$ENSEMBL == 1
]

summary <- data.frame(
  total_entrez = length(entrez_ids),
  mapped_entrez = length(unique(mapping$ENTREZID)),
  unmapped_entrez = length(setdiff(
    entrez_ids,
    mapping$ENTREZID
  )),
  one_to_one_entrez = length(one_to_one),
  multiple_ensembl_entrez = sum(
    mapping_counts$ENSEMBL > 1
  ),
  unique_ensembl = length(unique(mapping$ENSEMBL))
)

dir.create(
  "HW4/results/qc",
  recursive = TRUE,
  showWarnings = FALSE
)

write.table(
  mapping,
  "HW4/results/qc/entrez_ensembl_mapping.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  summary,
  "HW4/results/qc/gene_mapping_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(summary)
