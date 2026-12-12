# =============================================================================
# Script: Correlation and Boxplot of ESTIMATE Scores vs CuAS
# Related Figures: Figure 4, Supplementary Figures 5-6
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(ggplot2)
library(ggpubr)
library(cowplot)

# setwd("./")  # Set working directory to the folder containing input files
rt1 <- read.table("merge.txt", sep = "\t", header = TRUE, check.names = FALSE)

plot_estimate_feature <- function(df, score_col, out_pdf, cor_method = "spearman") {
  sub_df <- df[!is.na(df$Cu_AS) & !is.na(df[[score_col]]) & !is.na(df$Strata), , drop = FALSE]

  p1 <- ggscatter(
    sub_df,
    x = "Cu_AS",
    y = score_col,
    color = "Strata",
    palette = c(Low = "#3C6FAC", High = "grey60"),
    add = "reg.line",
    add.params = list(color = "red", fill = "grey50"),
    conf.int = TRUE
  ) +
    stat_cor(
      method = cor_method,
      label.x = min(sub_df$Cu_AS, na.rm = TRUE),
      label.y = max(sub_df[[score_col]], na.rm = TRUE)
    ) +
    theme_bw() +
    ylab(score_col) +
    xlab("Cu_AS") +
    theme(
      axis.text.x = element_text(hjust = 0.5, size = 10, color = "black"),
      axis.text.y = element_text(size = 10, color = "black"),
      axis.ticks = element_line(size = 0.2, color = "black"),
      axis.ticks.length = unit(0.2, "cm"),
      legend.position = "none",
      panel.background = element_blank(),
      axis.title = element_text(size = 10),
      axis.text = element_text(size = 10)
    )

  p2 <- ggplot(sub_df, aes(x = Strata, y = .data[[score_col]], fill = Strata)) +
    geom_boxplot(aes(col = Strata)) +
    scale_fill_manual(values = alpha(c("grey50", "#3C6FAC"), 0.8)) +
    scale_color_manual(values = c("grey50", "#3C6FAC")) +
    xlab("") +
    ylab("") +
    theme_bw() +
    theme(
      legend.position = "none",
      legend.title = element_blank(),
      axis.text.x = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks = element_blank(),
      panel.border = element_blank(),
      panel.grid = element_blank(),
      panel.background = element_blank(),
      axis.title = element_text(size = 10),
      axis.text = element_text(size = 10)
    ) +
    stat_compare_means(
      method = "wilcox.test",
      label = "p.signif",
      label.y = max(sub_df[[score_col]], na.rm = TRUE) * 0.95,
      label.x = 1.5,
      size = 8
    )

  combined_p <- plot_grid(
    p1, p2,
    labels = c("", ""),
    rel_widths = c(0.8, 0.2),
    axis = "tblr",
    align = "h",
    ncol = 2,
    scale = c(1, 1),
    greedy = TRUE
  )
  ggsave(filename = out_pdf, plot = combined_p, width = 5, height = 4)
}

plot_estimate_feature(rt1, "ImmuneScore",  "scatter_and_boxplot_ImmuneScore.pdf")
plot_estimate_feature(rt1, "StromalScore", "scatter_and_boxplot_StromalScore.pdf")
plot_estimate_feature(rt1, "TumorPurity",  "scatter_and_boxplot_TumorPurity.pdf")
