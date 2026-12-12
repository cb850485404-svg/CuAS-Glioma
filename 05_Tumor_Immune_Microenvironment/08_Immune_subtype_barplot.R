# =============================================================================
# Script: Pan-Cancer Immune Subtype Distribution Across CuAS Groups
# Related Figures: Figure 4, Supplementary Figures 5-6
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(ggplot2)
library(ggsci)

# setwd("./")  # Set working directory to the folder containing input files
rt <- read.table("output.txt", sep = "\t", header = TRUE, check.names = FALSE)
rt <- rt[!is.na(rt$Immune_Subtype) & !is.na(rt$Strata), , drop = FALSE]

tableR <- table(rt$Immune_Subtype, rt$Strata)
print(fisher.test(tableR, simulate.p.value = TRUE))

cors <- pal_igv()(11)
tab_prop <- as.data.frame(prop.table(tableR, 2) * 100)

p_immune <- ggplot(tab_prop, aes(x = Var2, y = Freq, fill = Var1)) +
  geom_bar(stat = "identity", position = "stack", alpha = 0.7) +
  labs(title = "", x = "CuAS strata", y = "Proportion (%)", fill = "Immune subtype") +
  theme(
    legend.justification = "right",
    legend.position = "right",
    legend.key.height = unit(0.3, "cm"),
    panel.background = element_blank(),
    axis.line = element_line(size = 0.5, colour = "black")
  ) +
  scale_fill_manual(values = cors)

pdf(file = "barplot_immune_subtype.pdf", width = 6, height = 4)
print(p_immune)
dev.off()
