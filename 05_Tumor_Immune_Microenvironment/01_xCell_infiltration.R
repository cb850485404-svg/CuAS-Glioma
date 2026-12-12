# =============================================================================
# Script: xCell 64 Immune and Stromal Cell Infiltration Estimation
# Related Figures: Figure 4, Supplementary Figures 5-6
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(xCell)
library(limma)

# setwd("./")  # Set working directory to the folder containing input files
rt <- read.table("symbol.txt", sep = "\t", header = TRUE, check.names = FALSE)
rt <- as.matrix(rt)
rownames(rt) <- rt[, 1]
exp <- rt[, 2:ncol(rt), drop = FALSE]
exprMatrix <- matrix(
  as.numeric(as.matrix(exp)),
  nrow = nrow(exp),
  dimnames = list(rownames(exp), colnames(exp))
)
exprMatrix <- avereps(exprMatrix)

xcell <- xCellAnalysis(exprMatrix)
xcellOut <- rbind(id = colnames(xcell), xcell)
write.table(xcellOut, file = "Xcell_result.txt", sep = "\t", quote = FALSE, col.names = FALSE)
