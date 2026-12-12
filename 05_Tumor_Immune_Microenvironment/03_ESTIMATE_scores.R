# =============================================================================
# Script: ESTIMATE Stromal, Immune, and Tumor Purity Scoring
# Related Figures: Figure 4, Supplementary Figures 5-6
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(limma)
library(estimate)

# setwd("./")  # Set working directory to the folder containing input files
inputFile <- "symbol.txt"

rt <- read.table(inputFile, sep = "\t", header = TRUE, check.names = FALSE)
rt <- as.matrix(rt)
rownames(rt) <- rt[, 1]
exp <- rt[, 2:ncol(rt), drop = FALSE]
data <- matrix(
  as.numeric(as.matrix(exp)),
  nrow = nrow(exp),
  dimnames = list(rownames(exp), colnames(exp))
)
data <- avereps(data)

out <- data[rowMeans(data, na.rm = TRUE) > 0, , drop = FALSE]
out <- rbind(ID = colnames(out), out)
write.table(out, file = "uniq.symbol.txt", sep = "\t", quote = FALSE, col.names = FALSE)

# Run ESTIMATE algorithm
filterCommonGenes(
  input.f = "uniq.symbol.txt",
  output.f = "commonGenes.gct",
  id = "GeneSymbol"
)
estimateScore(
  input.ds = "commonGenes.gct",
  output.ds = "estimateScore.gct"
)

scores <- read.table("estimateScore.gct", skip = 2, header = TRUE, check.names = FALSE)
rownames(scores) <- scores[, 1]
scores <- t(scores[, 3:ncol(scores), drop = FALSE])
rownames(scores) <- gsub("\\.", "-", rownames(scores))
out_scores <- rbind(ID = colnames(scores), scores)
write.table(out_scores, file = "scores.txt", sep = "\t", quote = FALSE, col.names = FALSE)
