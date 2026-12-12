# =============================================================================
# Script: Distribution of CuAS Across Bulk GBM Molecular Subtypes (Violin/Boxplot)
# Related Figures: Figure 2, Supplementary Figure 3
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(ggplot2)
library(ggpubr)

# setwd("./")  # Set working directory to the folder containing input files
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)

tmp <- read.csv("easy_input_multi.csv", row.names = NULL, check.names = FALSE, header = TRUE, stringsAsFactors = FALSE)
table(tmp$subtype)

# Pairwise group comparisons across GBM subtypes (CL, MES/MS, PN)
mes_label <- ifelse("MES" %in% tmp$subtype, "MES", "MS")
my_comparisons <- list(
  c("CL", mes_label),
  c(mes_label, "PN")
)

blue     <- "#5bc0eb"
grey     <- "#8693ab"
lightred <- "#FF7FBF"

p <- ggplot(data = tmp, aes(x = subtype, y = Cu_AS, fill = subtype)) +
  scale_fill_manual(values = c(blue, grey, lightred)) +
  geom_violin(alpha = 0.4, position = position_dodge(width = 0.75), size = 0.8, color = "black") +
  geom_boxplot(notch = TRUE, outlier.size = -1, color = "black", lwd = 0.8, alpha = 0.7) +
  geom_point(shape = 21, size = 2, position = position_jitterdodge(), color = "black", alpha = 1) +
  theme_classic() +
  ylab("Cu_AS") +
  xlab("GBM subtype") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.ticks = element_line(size = 0.2, color = "black"),
    axis.ticks.length = unit(0.2, "cm"),
    legend.position = "none",
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 10)
  ) +
  stat_compare_means(comparisons = my_comparisons) +
  stat_compare_means(method = "kruskal.test", label.y = min(tmp$Cu_AS, na.rm = TRUE))

ggsave("boxViolin_multipleGroups.pdf", plot = p, width = 6, height = 6)
