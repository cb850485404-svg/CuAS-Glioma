# =============================================================================
# Script: Bulk DEG Gene Ontology (GO) Enrichment Analysis
# Related Figures: Figure 3, Supplementary Figure 4
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)

pvalueFilter <- 0.05
qvalueFilter <- 0.05
# setwd("./")  # Set working directory to the folder containing input files

rt <- read.table("id.txt", sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
rt <- rt[!is.na(rt[, "entrezID"]) & rt[, "entrezID"] != "NA", , drop = FALSE]
gene <- as.character(rt$entrezID)
geneFC <- as.numeric(rt$logFC)
names(geneFC) <- gene

colorSel <- ifelse(qvalueFilter > 0.05, "pvalue", "qvalue")

kk <- enrichGO(
  gene = gene,
  OrgDb = org.Hs.eg.db,
  pvalueCutoff = 1,
  qvalueCutoff = 1,
  ont = "all",
  readable = TRUE
)
GO <- as.data.frame(kk)
GO <- GO[GO$pvalue < pvalueFilter & GO$qvalue < qvalueFilter, , drop = FALSE]
write.table(GO, file = "GO_up.txt", sep = "\t", quote = FALSE, row.names = FALSE)

showNum <- min(10, nrow(GO))
if (showNum > 0) {
  pdf(file = "barplot_up.pdf", width = 9, height = 7)
  bar <- barplot(kk, drop = TRUE, showCategory = showNum, split = "ONTOLOGY", color = colorSel) +
    facet_grid(ONTOLOGY ~ ., scale = "free")
  print(bar)
  dev.off()

  pdf(file = "bubble_up.pdf", width = 9, height = 7)
  bub <- dotplot(kk, showCategory = showNum, orderBy = "GeneRatio", split = "ONTOLOGY", color = colorSel) +
    facet_grid(ONTOLOGY ~ ., scale = "free")
  print(bub)
  dev.off()

  pdf(file = "circos_up.pdf", width = 9, height = 6.5)
  cnet <- cnetplot(kk, foldChange = geneFC, showCategory = min(5, showNum), circular = TRUE, colorEdge = TRUE)
  print(cnet)
  dev.off()
}
