# =============================================================================
# Script: MCP-counter 10 Immune and Stromal Lineage Abundance Estimation
# Related Figures: Figure 4, Supplementary Figures 5-6
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(limma)
library(MCPcounter)

expFile <- "symbol.txt"  # Preprocessed tumor expression matrix with HUGO gene symbols
# setwd("./")  # Set working directory to the folder containing input files
if (!file.exists(expFile) && file.exists("TCGA_matrix_tumor_unique.txt")) {
  expFile <- "TCGA_matrix_tumor_unique.txt"
}

rt <- read.table(expFile, header = TRUE, sep = "\t", check.names = FALSE)
rt <- as.matrix(rt)
rownames(rt) <- rt[, 1]
exp <- rt[, 2:ncol(rt), drop = FALSE]
mat <- matrix(
  as.numeric(as.matrix(exp)),
  nrow = nrow(exp),
  dimnames = list(rownames(exp), colnames(exp))
)
mat <- avereps(mat)
data <- mat[rowMeans(mat, na.rm = TRUE) > 0, , drop = FALSE]

# Use local signature files if present; otherwise fall back to MCPcounter default signatures
if (file.exists("probesets.txt") && file.exists("genesets.txt")) {
  mcp_res <- MCPcounter.estimate(
    data,
    featuresType = "HUGO_symbols",
    probesets = read.table("probesets.txt", sep = "\t", stringsAsFactors = FALSE, colClasses = "character"),
    genes = read.table("genesets.txt", sep = "\t", stringsAsFactors = FALSE, header = TRUE, colClasses = "character", check.names = FALSE)
  )
} else {
  mcp_res <- MCPcounter.estimate(data, featuresType = "HUGO_symbols")
}

out <- rbind(ID = colnames(mcp_res), mcp_res)
write.table(out, file = "MCPcounter.result.txt", sep = "\t", quote = FALSE, col.names = FALSE)
