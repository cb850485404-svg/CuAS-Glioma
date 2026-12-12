# =============================================================================
# Script: Heatmap Visualization of 64 xCell Immune and Stromal Cell Types by CuAS
# Related Figures: Figure 4, Supplementary Figures 5-6
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(pheatmap)

expFile <- "Xcell_result.txt"   # Output from 01_xCell_infiltration.R (64 cell types x samples)
cliFile <- "merge.txt"          # Clinical and CuAS annotation table
outFile <- "xCell_heatmap.pdf"
var <- "Cu_AS"
# setwd("./")  # Set working directory to the folder containing input files

rt <- read.table(expFile, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
Type <- read.table(cliFile, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)

sameSample <- intersect(colnames(rt), row.names(Type))
rt <- rt[, sameSample, drop = FALSE]
Type <- Type[sameSample, , drop = FALSE]
Type <- Type[order(Type[, var]), , drop = FALSE]
rt <- rt[, row.names(Type), drop = FALSE]

# Exclude rows with zero variance across samples before row-wise z-score scaling
row_sd <- apply(rt, 1, sd, na.rm = TRUE)
rt <- rt[!is.na(row_sd) & row_sd > 0, , drop = FALSE]

bk <- seq(-1, 1, length.out = 201)
hm_colors <- c(
  colorRampPalette(colors = c("#636CB6", "white"))(100),
  colorRampPalette(colors = c("white", "#E2A220"))(100)
)

pdf(outFile, height = 7.5, width = 7)
pheatmap(
  rt,
  annotation_col = Type,
  color = hm_colors,
  cluster_cols = FALSE,
  scale = "row",
  show_colnames = FALSE,
  show_rownames = TRUE,
  fontsize = 7.5,
  fontsize_row = 7,
  fontsize_col = 5,
  breaks = bk
)
dev.off()
