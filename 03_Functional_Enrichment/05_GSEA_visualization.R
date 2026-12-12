# =============================================================================
# Script: GSEA Enrichment Curve Visualization
# Related Figures: Figure 3, Supplementary Figure 4
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(clusterProfiler)
library(ggplot2)
library(enrichplot)

# setwd("./")  # Set working directory to the folder containing gsego.rds
if (!exists("gsego")) {
  gsego <- readRDS("gsego.rds")
}

target_ids <- c(
  "GO:0006955",  # immune response
  "GO:0002682",  # regulation of immune system process
  "GO:0045087",  # innate immune response
  "GO:0002684",  # positive regulation of immune system process
  "GO:0006954",  # inflammatory response
  "GO:0002250",  # adaptive immune response
  "GO:0050776"   # regulation of immune response
)
avail_ids <- intersect(target_ids, gsego@result$ID)
if (length(avail_ids) == 0) {
  avail_ids <- head(gsego@result$ID, 7)
}

curve_colors <- c("#E495A5", "#86B875", "#7DB0DD", "#F4A261", "#9B5DE5", "#2A9D8F", "#E76F51")[seq_along(avail_ids)]

pdf(file = "GSEA_GO_gseaplot2_up.pdf", width = 7, height = 5.5, bg = "white")
p_gsea <- gseaplot2(
  gsego,
  geneSetID = avail_ids,
  subplots = 1:3,
  pvalue_table = TRUE,
  color = curve_colors,
  ES_geom = "line"
)
print(p_gsea)
dev.off()
