# =============================================================================
# Script: PD-L1 (CD274) Expression Comparison Between High- and Low-CuAS Groups
# Related Figures: Figure 4, Supplementary Figures 5-6
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(reshape2)
library(ggpubr)

# setwd("./")  # Set working directory to the folder containing input files
inputFile <- "output.txt"   # Rows = samples; Col 1 = Strata (High/Low); Col 2 = CD274 (PD-L1) expression
outFile <- "CD274.pdf"

rt <- read.table(inputFile, sep = "\t", header = TRUE, check.names = FALSE, row.names = 1)
legend_name <- colnames(rt)[1]
colnames(rt)[1] <- "Type"

data <- melt(rt, id.vars = c("Type"))
colnames(data) <- c("Type", "Gene", "Expression")

# Compare PD-L1 expression between High- and Low-CuAS groups via Wilcoxon rank-sum test
p1 <- ggboxplot(
  data,
  x = "Gene",
  y = "Expression",
  color = "black",
  ylab = "Expression",
  xlab = "",
  legend.title = legend_name,
  palette = c("#EE405E", "#F1B738"),
  fill = "Type",
  width = 0.6,
  add = "none"
) +
  rotate_x_text(0) +
  stat_compare_means(
    aes(group = Type),
    method = "wilcox.test",
    symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 1), symbols = c("***", "**", "*", "NS")),
    label = "p.signif"
  )

pdf(file = outFile, width = 5, height = 6)
print(p1)
dev.off()
