# =============================================================================
# Script: Proportion Comparison of Clinical Features Across CuAS Groups
# Related Figures: Figure 2, Supplementary Figure 3
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(ggplot2)
library(ggsci)

# setwd("./")  # Set working directory to the folder containing input files
cors <- pal_igv()(11)

plot_feature_proportion <- function(df, feature_col, strata_col = "Strata", out_pdf) {
  valid_df <- df[!is.na(df[[feature_col]]) & !is.na(df[[strata_col]]), , drop = FALSE]
  tableR <- table(valid_df[[feature_col]], valid_df[[strata_col]])
  print(fisher.test(tableR, simulate.p.value = ncol(tableR) * nrow(tableR) > 6))

  prop_tab <- as.data.frame(prop.table(tableR, 2) * 100)
  p <- ggplot(prop_tab, aes(x = Var2, y = Freq, fill = Var1)) +
    geom_bar(stat = "identity", position = "stack", alpha = 0.7) +
    labs(title = "", x = "CuAS strata", y = "Proportion (%)", fill = feature_col) +
    theme(
      legend.justification = "right",
      legend.position = "right",
      legend.key.height = unit(0.3, "cm"),
      panel.background = element_blank(),
      axis.line = element_line(size = 0.5, colour = "black")
    ) +
    scale_fill_manual(values = cors)

  pdf(file = out_pdf, width = 4.5, height = 4)
  print(p)
  dev.off()
}

rt <- read.table("merge.txt", sep = "\t", header = TRUE, check.names = FALSE)
if ("Cancer" %in% colnames(rt)) plot_feature_proportion(rt, "Cancer", "Strata", "barplot_cancer.pdf")
if ("Grade" %in% colnames(rt))  plot_feature_proportion(rt, "Grade", "Strata", "barplot_grade.pdf")

if (file.exists("MGMT.txt")) {
  rt_mgmt <- read.table("MGMT.txt", sep = "\t", header = TRUE, check.names = FALSE)
  plot_feature_proportion(rt_mgmt, "MGMT", "Strata", "barplot_MGMT.pdf")
} else if ("MGMT" %in% colnames(rt)) {
  plot_feature_proportion(rt, "MGMT", "Strata", "barplot_MGMT.pdf")
}

if (file.exists("IDH.txt")) {
  rt_idh <- read.table("IDH.txt", sep = "\t", header = TRUE, check.names = FALSE)
  plot_feature_proportion(rt_idh, "IDH", "Strata", "barplot_IDH.pdf")
} else if ("IDH" %in% colnames(rt)) {
  plot_feature_proportion(rt, "IDH", "Strata", "barplot_IDH.pdf")
}

if (file.exists("Gender.txt")) {
  rt_gender <- read.table("Gender.txt", sep = "\t", header = TRUE, check.names = FALSE)
  plot_feature_proportion(rt_gender, "Gender", "Strata", "barplot_Gender.pdf")
} else if ("Gender" %in% colnames(rt)) {
  plot_feature_proportion(rt, "Gender", "Strata", "barplot_Gender.pdf")
}
