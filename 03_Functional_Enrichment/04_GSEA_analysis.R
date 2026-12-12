# =============================================================================
# Script: Gene Set Enrichment Analysis (GSEA) on Bulk Transcriptome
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
in_file <- ifelse(file.exists("all_id.txt"), "all_id.txt", "id.txt")
input <- read.table(in_file, sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)

# Support both 3-column (gene, logFC, entrezID) and 2-column (entrezID, logFC) tables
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

# Deduplicate Entrez IDs by retaining maximum |logFC| and sort in descending order
ord_abs <- order(abs(logfc_vec), decreasing = TRUE)
entrez_vec <- entrez_vec[ord_abs]
logfc_vec <- logfc_vec[ord_abs]
keep <- !duplicated(entrez_vec)

geneList <- logfc_vec[keep]
names(geneList) <- entrez_vec[keep]
geneList <- sort(geneList, decreasing = TRUE)

set.seed(123)
gsego <- gseGO(
  geneList     = geneList,
  OrgDb        = org.Hs.eg.db,
  ont          = "ALL",
  minGSSize    = 100,
  maxGSSize    = 500,
  pvalueCutoff = 1,
  verbose      = FALSE
)

saveRDS(gsego, file = "gsego.rds")
write.table(as.data.frame(gsego), file = "GSEA_GO_result.txt", sep = "\t", quote = FALSE, row.names = FALSE)
