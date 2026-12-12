# =============================================================================
# Script: PCA Dimension Reduction and Bulk Cuproptosis Activity Score (CuAS) Calculation
# Related Figures: Figure 1, Supplementary Figures 1-2
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(ggplot2)

inputFile <- "input.txt"         # Rows = samples; Col 1 = group/subtype label; Cols 2..N = shared cuproptosis-related genes
coxFile <- "tcgaUniCox.txt"      # Output from 02_Univariate_Cox_regression.R (12 prognostic genes with HR)
outPlot <- "PCA.pdf"
# setwd("./")  # Set working directory to the folder containing input files

rt <- read.table(inputFile, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
data <- rt[, 2:ncol(rt), drop = FALSE]
Type <- rt[, 1]
var <- colnames(rt)[1]

# 1. Principal Component Analysis
data.pca <- prcomp(data, scale. = TRUE)
pcaPredict <- predict(data.pca)
PCA <- data.frame(PC1 = pcaPredict[, 1], PC2 = pcaPredict[, 2], Type = Type, row.names = rownames(rt))

col <- c("#F8766C", "#16C3C8")
if (length(levels(factor(Type))) > 2) {
  col <- rainbow(length(levels(factor(Type))))
}

pdf(file = outPlot, height = 4, width = 6)
p <- ggplot(data = PCA, aes(PC1, PC2)) +
  geom_point(aes(color = Type)) +
  scale_colour_manual(name = var, values = col) +
  theme_bw() +
  theme(
    plot.margin = unit(rep(1.5, 4), "lines"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )
print(p)
dev.off()
write.table(PCA, file = "PCA.txt", sep = "\t", quote = FALSE, row.names = TRUE)

# 2. Calculate Cuproptosis Activity Score (CuAS) and 80th-percentile cutoff grouping
# Formula (Wang et al., Front. Immunol. 2021):
#   CuAS = sum(Gene_{HR>1}) * (PC1 + PC2) - sum(Gene_{HR<1}) * (PC1 + PC2)
if (file.exists(coxFile)) {
  cox_tab <- read.table(coxFile, header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
  hr_pos_genes <- intersect(cox_tab$id[cox_tab$HR > 1], colnames(data))
  hr_neg_genes <- intersect(cox_tab$id[cox_tab$HR < 1], colnames(data))
} else {
  # Default 12 prognostic cuproptosis-related genes identified in the TCGA training cohort
  hr_pos_genes <- intersect(c("AOC1", "ARF1", "COX19", "FDX1", "MAP1LC3A", "MT1H", "MT1M", "NFE2L2", "SLC31A1"), colnames(data))
  hr_neg_genes <- intersect(c("ATP7B", "CYP1A1", "LIAS"), colnames(data))
}

pos_sum <- if (length(hr_pos_genes) > 0) rowSums(data[, hr_pos_genes, drop = FALSE], na.rm = TRUE) else 0
neg_sum <- if (length(hr_neg_genes) > 0) rowSums(data[, hr_neg_genes, drop = FALSE], na.rm = TRUE) else 0
net_expr <- pos_sum - neg_sum
pc_sum <- PCA$PC1 + PCA$PC2

# Anchor SVD eigenvector sign of (PC1 + PC2) so higher CuAS consistently reflects higher risk-gene expression across platforms
orient <- ifelse(cor(pc_sum, net_expr, method = "spearman", use = "complete.obs") < 0, -1, 1)
cuas_score <- orient * net_expr * pc_sum

# Stratify patients into High- and Low-CuAS groups using the 80th percentile cutoff
cutoff_80 <- as.numeric(quantile(cuas_score, probs = 0.80, na.rm = TRUE))
cuas_strata <- ifelse(cuas_score >= cutoff_80, "High", "Low")

score_out <- data.frame(
  id = rownames(data),
  Cu_AS = cuas_score,
  Strata = cuas_strata,
  stringsAsFactors = FALSE
)
write.table(score_out, file = "CuAS_score_and_strata.txt", sep = "\t", quote = FALSE, row.names = FALSE)
