# =============================================================================
# Script: Heatmap of Cuproptosis-Related Genes and Clinical Features by CuAS
# Related Figures: Figure 1, Supplementary Figures 1-2
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(pheatmap)

expFile <- "merge_TCGA.txt"   # Rows = cuproptosis-related genes, Columns = sample IDs
cliFile <- "merge.txt"        # Rows = sample IDs, Columns = Strata, Cu_AS, Cancer, Grade, MGMT, 1p19q, IDH, Age, Gender
outFile <- "heatmap.pdf"
var <- "Cu_AS"                # Sort samples by continuous CuAS score
# setwd("./")  # Set working directory to the folder containing input files

rt <- read.table(expFile, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
Type <- read.table(cliFile, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)

sameSample <- intersect(colnames(rt), row.names(Type))
rt <- rt[, sameSample, drop = FALSE]
Type <- Type[sameSample, , drop = FALSE]
Type <- Type[order(Type[, var]), , drop = FALSE]
rt <- rt[, row.names(Type), drop = FALSE]

# Plot row-scaled expression heatmap ordered by CuAS
bk <- seq(-1, 1, length.out = 201)
hm_colors <- c(
  colorRampPalette(colors = c("#636CB6", "white"))(100),
  colorRampPalette(colors = c("white", "#E2A220"))(100)
)

pdf(outFile, height = 9, width = 7)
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
