# =============================================================================
# Script: Gene Symbol to Entrez ID Conversion for Enrichment Analysis
# Related Figures: Figure 3, Supplementary Figure 4
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(org.Hs.eg.db)

# setwd("./")  # Set working directory to the folder containing input files
convert_symbol_to_entrez <- function(in_file, out_file) {
  rt <- read.table(in_file, sep = "\t", check.names = FALSE, header = TRUE, stringsAsFactors = FALSE)
  rt <- rt[, 1:2, drop = FALSE]
  colnames(rt) <- c("gene", "logFC")
  genes <- as.character(rt$gene)
  entrez_list <- mget(genes, org.Hs.egSYMBOL2EG, ifnotfound = NA)
  entrezIDs <- vapply(entrez_list, function(x) as.character(x[1]), character(1))
  out <- cbind(rt, entrezID = entrezIDs, stringsAsFactors = FALSE)
  out <- out[!is.na(out$entrezID) & out$entrezID != "NA", , drop = FALSE]
  write.table(out, file = out_file, sep = "\t", quote = FALSE, row.names = FALSE)
}

# Convert filtered DEGs (for ORA GO/KEGG) and full ranked gene table (for GSEA)
if (file.exists("diff.txt")) {
  convert_symbol_to_entrez("diff.txt", "id.txt")
}
if (file.exists("all.txt")) {
  convert_symbol_to_entrez("all.txt", "all_id.txt")
}
