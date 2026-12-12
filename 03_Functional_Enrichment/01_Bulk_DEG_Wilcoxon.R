# =============================================================================
# Script: Bulk Differential Expression Analysis Between High- and Low-CuAS Groups
# Related Figures: Figure 3, Supplementary Figure 4
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(limma)
library(pheatmap)

inputFile <- "symbol.txt"
fdrFilter <- 0.05
logFCfilter <- 1
conFile <- "sample1.txt"    # Low-CuAS sample IDs (one ID per line)
treatFile <- "sample2.txt"  # High-CuAS sample IDs (one ID per line)
# setwd("./")  # Set working directory to the folder containing input files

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
data <- data[rowMeans(data, na.rm = TRUE) > 0.1, , drop = FALSE]

sample1 <- read.table(conFile, sep = "\t", header = FALSE, check.names = FALSE)
sample2 <- read.table(treatFile, sep = "\t", header = FALSE, check.names = FALSE)
conSamples <- intersect(as.character(sample1[, 1]), colnames(data))
treatSamples <- intersect(as.character(sample2[, 1]), colnames(data))

conData <- data[, conSamples, drop = FALSE]
treatData <- data[, treatSamples, drop = FALSE]
data <- cbind(conData, treatData)
conNum <- ncol(conData)
treatNum <- ncol(treatData)
type <- c(rep(1, conNum), rep(2, treatNum))

outList <- list()
idx <- 0L
for (i in row.names(data)) {
  expr_vec <- as.numeric(data[i, ])
  wilcoxTest <- suppressWarnings(wilcox.test(expr_vec ~ type))
  conGeneMeans <- mean(expr_vec[1:conNum], na.rm = TRUE)
  treatGeneMeans <- mean(expr_vec[(conNum + 1):(conNum + treatNum)], na.rm = TRUE)
  logFC <- log2(treatGeneMeans + 1e-6) - log2(conGeneMeans + 1e-6)
  pvalue <- wilcoxTest$p.value
  conMed <- median(expr_vec[1:conNum], na.rm = TRUE)
  treatMed <- median(expr_vec[(conNum + 1):(conNum + treatNum)], na.rm = TRUE)
  diffMed <- treatMed - conMed
  if (!is.na(pvalue) && (((logFC > 0) && (diffMed > 0)) || ((logFC < 0) && (diffMed < 0)))) {
    idx <- idx + 1L
    outList[[idx]] <- data.frame(
      gene = i,
      logFC = logFC,
      conMean = conGeneMeans,
      treatMean = treatGeneMeans,
      pValue = pvalue,
      stringsAsFactors = FALSE
    )
  }
}

outTab <- do.call(rbind, outList)
outTab$fdr <- p.adjust(outTab$pValue, method = "fdr")

write.table(outTab, file = "all.txt", sep = "\t", row.names = FALSE, quote = FALSE)

outDiff <- outTab[abs(outTab$logFC) > logFCfilter & outTab$fdr < fdrFilter, , drop = FALSE]
write.table(outDiff, file = "diff.txt", sep = "\t", row.names = FALSE, quote = FALSE)

if (nrow(outDiff) > 1) {
  heatmap_mat <- rbind(ID = colnames(data), data[outDiff$gene, , drop = FALSE])
  write.table(heatmap_mat, file = "diffGeneExp.txt", sep = "\t", col.names = FALSE, quote = FALSE)

  geneNum <- 50
  diffSig <- outDiff[order(outDiff$logFC), , drop = FALSE]
  diffGeneName <- diffSig$gene
  diffLength <- length(diffGeneName)
  if (diffLength > (geneNum * 2)) {
    hmGene <- diffGeneName[c(1:geneNum, (diffLength - geneNum + 1):diffLength)]
  } else {
    hmGene <- diffGeneName
  }
  hmExp <- data[hmGene, , drop = FALSE]
  Type <- data.frame(Group = c(rep("Low", conNum), rep("High", treatNum)), row.names = colnames(data))

  pdf(file = "DEG_heatmap.pdf", height = 7, width = 8)
  pheatmap(
    hmExp,
    annotation_col = Type,
    color = colorRampPalette(c("blue", "white", "red"))(50),
    cluster_cols = FALSE,
    show_colnames = FALSE,
    scale = "row",
    fontsize = 8,
    fontsize_row = 6,
    fontsize_col = 8
  )
  dev.off()
}
