# =============================================================================
# Script: Spearman Correlation Between CuAS and Mitochondria/Copper Pathway GSVA Scores
# Related Figures: Supplementary Figure 7
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(data.table)
library(dplyr)
library(tidyr)
library(forcats)
library(ggplot2)

Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)

# setwd("./")  # Set working directory to the folder containing input files

# Pathway GSVA score matrix (rows = samples, columns = mitochondria/copper-related pathways)
tcga_gsva <- read.csv("ssGSEA_output.csv", row.names = 1, check.names = FALSE)

# CuAS vector matrix (1-row table with sample IDs as columns, or 2-column sample-to-CuAS table)
tcga_expr <- read.table("merge.txt", row.names = 1, header = TRUE, check.names = FALSE)
if (nrow(tcga_expr) == 1) {
  common_samples <- intersect(colnames(tcga_expr), rownames(tcga_gsva))
  tcga_gsva <- tcga_gsva[common_samples, , drop = FALSE]
  y <- as.numeric(tcga_expr[1, common_samples])
} else {
  common_samples <- intersect(rownames(tcga_expr), rownames(tcga_gsva))
  tcga_gsva <- tcga_gsva[common_samples, , drop = FALSE]
  y <- as.numeric(tcga_expr[common_samples, 1])
}

# Spearman rank correlation between CuAS and each pathway activity score
pathway_names <- colnames(tcga_gsva)
cor_df <- data.frame(
  symbol = pathway_names,
  correlation = NA_real_,
  pvalue = NA_real_,
  stringsAsFactors = FALSE
)

for (i in seq_along(pathway_names)) {
  test <- suppressWarnings(cor.test(as.numeric(tcga_gsva[, i]), y, method = "spearman"))
  cor_df$correlation[i] <- as.numeric(test$estimate)
  cor_df$pvalue[i] <- test$p.value
}

write.table(cor_df, file = "mitochondria_pathway_correlation.txt", sep = "\t", quote = FALSE, row.names = FALSE)

p_cor <- cor_df %>%
  filter(!is.na(pvalue) & pvalue < 0.05) %>%
  ggplot(aes(correlation, forcats::fct_reorder(symbol, correlation))) +
  geom_segment(aes(xend = 0, yend = symbol)) +
  geom_point(aes(col = pvalue, size = abs(correlation))) +
  scale_colour_gradientn(colours = c("#7fc97f", "#984ea3")) +
  scale_size_continuous(range = c(2, 8)) +
  theme_minimal() +
  xlab("Spearman correlation coefficient") +
  ylab(NULL)

ggsave("mitochondria_pathway_correlation.pdf", plot = p_cor, width = 10, height = 12)
