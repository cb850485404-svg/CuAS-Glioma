# =============================================================================
# Script: Boxplot Comparison of 10 MCP-counter Lineages Between CuAS Groups
# Related Figures: Figure 4, Supplementary Figures 5-6
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(reshape2)
library(ggpubr)

# setwd("./")  # Set working directory to the folder containing input files
inputFile <- "output.txt"       # Rows = samples; Col 1 = Strata (High/Low); Cols 2..11 = 10 MCP-counter lineages
outFile <- "MCPcounter_boxplot.pdf"

rt <- read.table(inputFile, sep = "\t", header = TRUE, check.names = FALSE, row.names = 1)
legend_name <- colnames(rt)[1]
colnames(rt)[1] <- "Type"

data <- melt(rt, id.vars = c("Type"))
colnames(data) <- c("Type", "Lineage", "Abundance")

p <- ggboxplot(
  data,
  x = "Lineage",
  y = "Abundance",
  color = "black",
  ylab = "Estimated abundance",
  xlab = "",
  legend.title = legend_name,
  palette = c("#EE405E", "#F1B738"),
  fill = "Type",
  width = 0.6,
  add = "none"
) +
  rotate_x_text(30) +
  stat_compare_means(
    aes(group = Type),
    method = "wilcox.test",
    symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 1), symbols = c("***", "**", "*", "NS")),
    label = "p.signif"
  )

pdf(file = outFile, width = 12, height = 6)
print(p)
dev.off()
