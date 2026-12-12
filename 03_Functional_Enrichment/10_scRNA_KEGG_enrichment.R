# =============================================================================
# Script: Single-Cell DEG KEGG Pathway Enrichment and Lollipop Visualization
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
library(dplyr)
library(forcats)

Sys.setenv(LANGUAGE = "en")
pvalueFilter <- 0.05
qvalueFilter <- 1
# setwd("./")  # Set working directory to the folder containing input files

rt <- read.table("id.txt", sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
rt <- rt[!is.na(rt[, "entrezID"]) & rt[, "entrezID"] != "NA", , drop = FALSE]
colnames(rt)[1:2] <- c("Gene", "logFC")
gene <- as.character(rt$entrezID)
geneFC <- as.numeric(rt$logFC)
names(geneFC) <- gene

kk <- enrichKEGG(gene = gene, organism = "hsa", pvalueCutoff = 1, qvalueCutoff = 1)
KEGG <- as.data.frame(kk)
KEGG$geneID <- as.character(vapply(
  KEGG$geneID,
  function(x) paste(rt$Gene[match(strsplit(x, "/")[[1]], as.character(rt$entrezID))], collapse = "/"),
  character(1)
))
KEGG <- KEGG[KEGG$pvalue < pvalueFilter & KEGG$qvalue < qvalueFilter, , drop = FALSE]
write.table(KEGG, file = "KEGG.txt", sep = "\t", quote = FALSE, row.names = FALSE)

showNum <- min(30, nrow(KEGG))
if (showNum > 0) {
  pdf(file = "KEGG_barplot.pdf", width = 9, height = 7)
  print(barplot(kk, drop = TRUE, showCategory = showNum, color = "qvalue"))
  dev.off()

  pdf(file = "KEGG_bubble.pdf", width = 9, height = 7)
  print(dotplot(kk, showCategory = showNum, orderBy = "GeneRatio", color = "qvalue"))
  dev.off()

  pdf(file = "KEGG_circos.pdf", width = 11, height = 7)
  kkx <- setReadable(kk, "org.Hs.eg.db", "ENTREZID")
  print(cnetplot(kkx, foldChange = geneFC, showCategory = min(5, showNum), circular = TRUE, colorEdge = TRUE, node_label = "all"))
  dev.off()

  # Lollipop plot of enriched single-cell KEGG pathways
  top_kegg <- head(KEGG[order(KEGG$pvalue), , drop = FALSE], 20)
  p_kegg <- top_kegg %>%
    ggplot(aes(pvalue, forcats::fct_reorder(Description, pvalue))) +
    geom_segment(aes(xend = 0, yend = Description)) +
    geom_point(aes(col = pvalue, size = abs(Count))) +
    scale_colour_gradientn(colours = c("#482EFA", "#FC0016")) +
    scale_size_continuous(range = c(2, 8)) +
    theme_minimal() +
    ylab(NULL)
  ggsave("scRNA_KEGG_lollipop.pdf", plot = p_kegg, width = 8, height = 6)
}
