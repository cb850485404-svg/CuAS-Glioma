# =============================================================================
# Script: Proportion of GBM Cellular States in High- vs Low-CuAS Neoplastic Cells
# Related Figures: Figure 2, Supplementary Figure 3
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(ggplot2)
library(ggsci)

# setwd("./")  # Set working directory to the folder containing input files
rt <- read.table("output.txt", sep = "\t", header = TRUE, check.names = FALSE)
rt <- rt[rt$Cu_AS_strata_tumor %in% c("High", "Low"), , drop = FALSE]

tableR <- table(rt$Cu_AS_strata_tumor, rt$Subtype)
print(fisher.test(tableR))

cors <- pal_igv()(11)
tab_prop <- as.data.frame(prop.table(table(rt$Subtype, rt$Cu_AS_strata_tumor), 2) * 100)

p_prop <- ggplot(tab_prop, aes(x = Var2, y = Freq, fill = Var1)) +
  geom_bar(stat = "identity", position = "stack", alpha = 0.7) +
  labs(title = "", x = "CuAS strata", y = "Proportion (%)", fill = "Cellular state") +
  theme(
    legend.justification = "right",
    legend.position = "right",
    legend.key.height = unit(0.3, "cm"),
    panel.background = element_blank(),
    axis.line = element_line(size = 0.5, colour = "black")
  ) +
  scale_fill_manual(values = cors)

pdf(file = "barplot_scRNA_state_proportion.pdf", width = 4.5, height = 4)
print(p_prop)
dev.off()
