# =============================================================================
# Script: FPKM to TPM Expression Matrix Conversion
# Related Figures: Figure 6
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(limma)

inputFile <- "symbol.txt"
# setwd("./")  # Set working directory to the folder containing input files

rt <- read.table(inputFile, header = TRUE, sep = "\t", check.names = FALSE)
rt <- as.matrix(rt)
rownames(rt) <- rt[, 1]
exp_mat <- rt[, 2:ncol(rt), drop = FALSE]
data <- matrix(
  as.numeric(as.matrix(exp_mat)),
  nrow = nrow(exp_mat),
  dimnames = list(rownames(exp_mat), colnames(exp_mat))
)
data <- avereps(data)

fpkmToTpm <- function(fpkm) {
  total_fpkm <- sum(fpkm, na.rm = TRUE)
  if (total_fpkm <= 0) return(rep(0, length(fpkm)))
  (fpkm / total_fpkm) * 1e6
}
tpm <- apply(data, 2, fpkmToTpm)

tpmOut <- rbind(ID = colnames(tpm), tpm)
write.table(tpmOut, file = "TCGA.TPM.txt", sep = "\t", col.names = FALSE, quote = FALSE)
