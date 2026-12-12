# =============================================================================
# Script: Bulk Transcriptome ssGSEA Classification of GBM Molecular Subtypes
# Related Figures: Figure 2, Supplementary Figure 3
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(GSVA)
library(limma)
library(GSEABase)

# setwd("./")  # Set working directory to the folder containing input files
inputFile <- "symbol.txt"
gmtFile <- "glioma_subtypes.gmt"  # GMT file containing MES (MS), PN, and CL GBM subtype gene signatures

rt <- read.table(inputFile, sep = "\t", header = TRUE, check.names = FALSE)
rt <- as.matrix(rt)
rownames(rt) <- rt[, 1]
exp <- rt[, 2:ncol(rt), drop = FALSE]
dimnames_exp <- list(rownames(exp), colnames(exp))
mat <- matrix(as.numeric(as.matrix(exp)), nrow = nrow(exp), dimnames = dimnames_exp)
mat <- avereps(mat)
mat <- mat[rowMeans(mat) > 0, , drop = FALSE]

geneSet <- getGmt(gmtFile, geneIdType = SymbolIdentifier())

ssgseaScore <- gsva(mat, geneSet, method = "ssgsea", kcdf = "Gaussian", abs.ranking = TRUE)
min_max_norm <- function(x) {
  (x - min(x)) / (max(x) - min(x))
}
ssgseaNorm <- min_max_norm(ssgseaScore)

ssgseaOut <- rbind(id = colnames(ssgseaNorm), ssgseaNorm)
write.table(ssgseaOut, file = "ssgseaOut.txt", sep = "\t", quote = FALSE, col.names = FALSE)

# Assign each GBM sample to the molecular subtype with the highest normalized ssGSEA score
assigned_subtypes <- rownames(ssgseaNorm)[apply(ssgseaNorm, 2, which.max)]
subtype_df <- data.frame(
  Sample = colnames(ssgseaNorm),
  Subtype = assigned_subtypes,
  stringsAsFactors = FALSE
)
write.table(subtype_df, file = "subtype_final.txt", sep = "\t", quote = FALSE, row.names = FALSE)
