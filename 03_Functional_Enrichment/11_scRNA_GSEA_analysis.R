# =============================================================================
# Script: Single-Cell GSEA Analysis and Enrichment Curve Visualization
# Related Figures: Figure 3, Supplementary Figure 4
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

rm(list = ls())

library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(enrichplot)

# setwd("./")  # Set working directory to the folder containing input files
input <- read.table("id.txt", sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)

if ("entrezID" %in% colnames(input) && "logFC" %in% colnames(input)) {
  entrez_vec <- as.character(input$entrezID)
  logfc_vec <- as.numeric(input$logFC)
} else {
  entrez_vec <- as.character(input[, 1])
  logfc_vec <- as.numeric(input[, 2])
}

valid <- !is.na(entrez_vec) & entrez_vec != "NA" & !is.na(logfc_vec)
entrez_vec <- entrez_vec[valid]
logfc_vec <- logfc_vec[valid]

ord_abs <- order(abs(logfc_vec), decreasing = TRUE)
entrez_vec <- entrez_vec[ord_abs]
logfc_vec <- logfc_vec[ord_abs]
keep <- !duplicated(entrez_vec)

geneList <- logfc_vec[keep]
names(geneList) <- entrez_vec[keep]
geneList <- sort(geneList, decreasing = TRUE)

set.seed(123)
gsego_sc <- gseGO(
  geneList     = geneList,
  OrgDb        = org.Hs.eg.db,
  ont          = "ALL",
  minGSSize    = 100,
  maxGSSize    = 500,
  pvalueCutoff = 1,
  verbose      = FALSE
)

saveRDS(gsego_sc, file = "gsego_scRNA.rds")
write.table(as.data.frame(gsego_sc), file = "scRNA_GSEA_GO_result.txt", sep = "\t", quote = FALSE, row.names = FALSE)

if (nrow(gsego_sc@result) > 0) {
  target_ids <- c("GO:0006955", "GO:0002682", "GO:0045087", "GO:0002684", "GO:0006954", "GO:0002250", "GO:0050776")
  avail_ids <- intersect(target_ids, gsego_sc@result$ID)
  if (length(avail_ids) == 0) {
    avail_ids <- head(gsego_sc@result$ID, 5)
  }
  curve_colors <- c("#E495A5", "#86B875", "#7DB0DD", "#F4A261", "#9B5DE5", "#2A9D8F", "#E76F51")[seq_along(avail_ids)]

  pdf(file = "scRNA_GSEA_GO_gseaplot2.pdf", width = 7, height = 5.5, bg = "white")
  print(gseaplot2(
    gsego_sc,
    geneSetID = avail_ids,
    subplots = 1:3,
    pvalue_table = TRUE,
    color = curve_colors,
    ES_geom = "line"
  ))
  dev.off()
}
