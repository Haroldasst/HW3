library(enrichplot)
library(ggplot2)

gsea <- readRDS(
  "HW4/results/enrichment/GSEA/Hallmark_GSEA.rds"
)

dir.create(
  "HW4/figures/GSEA",
  recursive = TRUE,
  showWarnings = FALSE
)

p1 <- gseaplot2(
  gsea,
  geneSetID = "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  title = "TNF / NF-kB signaling",
  pvalue_table = FALSE
)

p1[[1]] <- p1[[1]] +
  theme(legend.position = "none")

ggsave(
  "HW4/figures/GSEA/GSEA_TNFA_NFKB.png",
  p1,
  width = 10,
  height = 7,
  dpi = 180
)

p2 <- gseaplot2(
  gsea,
  geneSetID = "HALLMARK_E2F_TARGETS",
  title = "E2F targets",
  pvalue_table = FALSE
)

# Pašaliname žalią aprašymo legendą
p2[[1]] <- p2[[1]] +
  theme(legend.position = "none")

ggsave(
  "HW4/figures/GSEA/GSEA_E2F_TARGETS.png",
  p2,
  width = 10,
  height = 7,
  dpi = 180
)
