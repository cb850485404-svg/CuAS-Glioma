# =============================================================================
# Script: Single-Cell DEG Gene Ontology (GO) Enrichment and Circle/Lollipop Plots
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
library(GOplot)

Sys.setenv(LANGUAGE = "en")
pFilter <- 0.05
qFilter <- 0.05
# setwd("./")  # Set working directory to the folder containing input files

rt <- read.table("id.txt", sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
rt <- rt[!is.na(rt[, "entrezID"]) & rt[, "entrezID"] != "NA", , drop = FALSE]
colnames(rt)[1:2] <- c("gene", "logFC")
gene <- as.character(rt$entrezID)

# 1. Run GO enrichment across BP, CC, and MF
kk <- enrichGO(
  gene = gene,
  OrgDb = org.Hs.eg.db,
  pvalueCutoff = 1,
  qvalueCutoff = 1,
  ont = "all",
  readable = TRUE
)
GO <- as.data.frame(kk)
GO_sig <- GO[GO$pvalue < pFilter & GO$qvalue < qFilter, , drop = FALSE]
write.table(GO_sig, file = "GO_up.txt", sep = "\t", quote = FALSE, row.names = FALSE)

# 2. Lollipop plot of enriched single-cell GO terms
if (nrow(GO_sig) > 0) {
  top_go <- head(GO_sig[order(GO_sig$pvalue), , drop = FALSE], 20)
  p_lollipop <- top_go %>%
    ggplot(aes(pvalue, forcats::fct_reorder(Description, pvalue))) +
    geom_segment(aes(xend = 0, yend = Description)) +
    geom_point(aes(col = pvalue, size = abs(Count))) +
    scale_colour_gradientn(colours = c("#7fc97f", "#984ea3")) +
    scale_size_continuous(range = c(2, 8)) +
    theme_minimal() +
    ylab(NULL)
  ggsave("scRNA_GO_lollipop.pdf", plot = p_lollipop, width = 8, height = 6)

  # 3. GOplot GOCircle and GOChord visualization
  go_df <- data.frame(
    Category = GO_sig$ONTOLOGY,
    ID = GO_sig$ID,
    Term = GO_sig$Description,
    Genes = gsub("/", ", ", GO_sig$geneID),
    adj_pval = GO_sig$p.adjust,
    stringsAsFactors = FALSE
  )
  genelist <- data.frame(ID = rt$gene, logFC = as.numeric(rt$logFC), stringsAsFactors = FALSE)
  genelist <- genelist[!duplicated(genelist$ID), , drop = FALSE]
  rownames(genelist) <- genelist$ID

  termNum <- min(10, nrow(go_df))
  circ <- circle_dat(go_df[seq_len(termNum), , drop = FALSE], genelist)

  pdf(file = "GOCircle.pdf", width = 12, height = 8)
  GOCircle(circ, rad1 = 2.5, rad2 = 3.5, label.size = 5, nsub = termNum)
  dev.off()

  chord <- chord_dat(circ, genelist, go_df$Term[seq_len(termNum)])
  pdf(file = "GOChord.pdf", width = 11, height = 10.6)
  print(GOChord(
    chord,
    space = 0.001,
    gene.order = "logFC",
    gene.space = 0.25,
    gene.size = 5,
    border.size = 0.1,
    process.label = 6
  ))
  dev.off()
}
