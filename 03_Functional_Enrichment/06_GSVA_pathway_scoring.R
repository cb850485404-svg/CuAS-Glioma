# =============================================================================
# Script: Gene Set Variation Analysis (GSVA) of GO and KEGG Pathways
# Related Figures: Figure 3, Supplementary Figures 4, 7
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

rm(list = ls())

library(GSEABase)
library(GSVA)
library(limma)

# setwd("./")  # Set working directory to the folder containing input files
# Input format (data/id.txt): col 1 = Entrez gene ID (or Gene Symbol matching GMT), cols 2..N = normalized sample expression
input <- read.table("data/id.txt", sep = "\t", header = TRUE, check.names = FALSE)
gene_ids <- as.character(input[, 1])
exp_df <- input[, -1, drop = FALSE]
exp <- matrix(
  as.numeric(as.matrix(exp_df)),
  nrow = nrow(exp_df),
  dimnames = list(gene_ids, colnames(exp_df))
)
exp <- avereps(exp)

msigdb_GMTs <- "msigdb_v7.0_GMTs"

# 1. GO GSVA (c5.all.v7.0.entrez.gmt)
go_gmt <- file.path(msigdb_GMTs, "c5.all.v7.0.entrez.gmt")
if (file.exists(go_gmt)) {
  geneset_go <- getGmt(go_gmt)
  es_go <- gsva(exp, geneset_go, mx.diff = FALSE, verbose = FALSE, parallel.sz = 1)
  write.table(es_go, file = "data/GSVA_GO_MsigDb_result.txt", sep = "\t", quote = FALSE, row.names = TRUE)
  save(es_go, file = "data/GSVA_GO_MsigDb_result.Rda")
}

# 2. KEGG GSVA (c2.cp.kegg.v7.0.entrez.gmt)
kegg_gmt <- file.path(msigdb_GMTs, "c2.cp.kegg.v7.0.entrez.gmt")
if (file.exists(kegg_gmt)) {
  geneset_kegg <- getGmt(kegg_gmt)
  es_kegg <- gsva(exp, geneset_kegg, mx.diff = FALSE, verbose = FALSE, parallel.sz = 1)
  write.table(es_kegg, file = "data/GSVA_KEGG_MsigDb_result.txt", sep = "\t", quote = FALSE, row.names = TRUE)
  save(es_kegg, file = "data/GSVA_KEGG_MsigDb_result.Rda")
}
