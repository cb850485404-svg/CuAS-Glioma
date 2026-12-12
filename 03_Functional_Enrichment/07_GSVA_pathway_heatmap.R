# =============================================================================
# Script: Heatmap Visualization of Bulk GO and KEGG GSVA Pathway Scores by CuAS
# Related Figures: Figure 3, Supplementary Figure 4
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(pheatmap)

# setwd("./")  # Set working directory to the folder containing input files
cliFile <- "merge.txt"  # Clinical annotation table containing Cu_AS and clinical covariates
var <- "Cu_AS"

plot_gsva_heatmap <- function(exp_file, cli_file, out_pdf, sort_var = "Cu_AS") {
  rt <- read.table(exp_file, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
  Type <- read.table(cli_file, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)

  sameSample <- intersect(colnames(rt), row.names(Type))
  rt <- rt[, sameSample, drop = FALSE]
  Type <- Type[sameSample, , drop = FALSE]
  Type <- Type[order(Type[, sort_var]), , drop = FALSE]
  rt <- rt[, row.names(Type), drop = FALSE]

  bk <- seq(-1, 1, length.out = 201)
  hm_colors <- c(
    colorRampPalette(colors = c("#636CB6", "white"))(100),
    colorRampPalette(colors = c("white", "#E2A220"))(100)
  )

  pdf(out_pdf, height = 5, width = 15)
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
}

# Plot GO GSVA heatmap and KEGG GSVA heatmap
if (file.exists("GSVA_GO_selected.txt")) {
  plot_gsva_heatmap("GSVA_GO_selected.txt", cliFile, "GSVA_GO_heatmap.pdf", var)
} else if (file.exists("GSVA_MsigDb_result.txt")) {
  plot_gsva_heatmap("GSVA_MsigDb_result.txt", cliFile, "GSVA_heatmap.pdf", var)
}

if (file.exists("GSVA_KEGG_selected.txt")) {
  plot_gsva_heatmap("GSVA_KEGG_selected.txt", cliFile, "GSVA_KEGG_heatmap.pdf", var)
}
