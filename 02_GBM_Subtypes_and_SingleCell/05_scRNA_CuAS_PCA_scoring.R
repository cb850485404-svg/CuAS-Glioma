# =============================================================================
# Script: Single-Cell Cuproptosis Activity Score (CuAS) Calculation via PCA
# Related Figures: Figure 2, Supplementary Figure 3
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(ggplot2)

inputFile <- "input_PCA.txt"   # Rows = cells; Col 1 = cell cluster/type; Cols 2..N = normalized expression of detected cuproptosis-related genes
coxFile <- "tcgaUniCox.txt"    # Optional: 12 prognostic cuproptosis-related genes and HRs from bulk training model
outFile <- "PCA.pdf"
# setwd("./")  # Set working directory to the folder containing input files

rt <- read.table(inputFile, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
data <- rt[, 2:ncol(rt), drop = FALSE]
Type <- rt[, 1]
var <- colnames(rt)[1]

# 1. Single-cell PCA across detected cuproptosis-related genes
data.pca <- prcomp(data, scale. = TRUE)
pcaPredict <- predict(data.pca)
PCA <- data.frame(PC1 = pcaPredict[, 1], PC2 = pcaPredict[, 2], Type = Type, row.names = rownames(rt))

col <- c("#F8766C", "#16C3C8")
if (length(levels(factor(Type))) > 2) {
  col <- rainbow(length(levels(factor(Type))))
}

pdf(file = outFile, height = 4, width = 6)
p <- ggplot(data = PCA, aes(PC1, PC2)) +
  geom_point(aes(color = Type), size = 0.8) +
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

# 2. Compute single-cell Cuproptosis Activity Score (CuAS)
# Formula: CuAS = sum(Gene_{HR>1}) * (PC1 + PC2) - sum(Gene_{HR<1}) * (PC1 + PC2)
if (file.exists(coxFile)) {
  cox_tab <- read.table(coxFile, header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
  hr_pos_genes <- intersect(cox_tab$id[cox_tab$HR > 1], colnames(data))
  hr_neg_genes <- intersect(cox_tab$id[cox_tab$HR < 1], colnames(data))
} else {
  # Prognostic signature genes from TCGA model detected in GSE84465
  hr_pos_genes <- intersect(c("AOC1", "ARF1", "COX19", "FDX1", "MAP1LC3A", "MT1H", "MT1M", "NFE2L2", "SLC31A1"), colnames(data))
  hr_neg_genes <- intersect(c("ATP7B", "CYP1A1", "LIAS"), colnames(data))
}

pos_sum <- if (length(hr_pos_genes) > 0) rowSums(data[, hr_pos_genes, drop = FALSE], na.rm = TRUE) else 0
neg_sum <- if (length(hr_neg_genes) > 0) rowSums(data[, hr_neg_genes, drop = FALSE], na.rm = TRUE) else 0
net_expr <- pos_sum - neg_sum
pc_sum <- PCA$PC1 + PCA$PC2

# Anchor SVD eigenvector sign of (PC1 + PC2) to risk-gene expression direction
orient <- ifelse(cor(pc_sum, net_expr, method = "spearman", use = "complete.obs") < 0, -1, 1)
cuas_score <- orient * net_expr * pc_sum

# Stratify at the 80th percentile cutoff across all cells (and within neoplastic cells if labeled)
cutoff_all <- as.numeric(quantile(cuas_score, probs = 0.80, na.rm = TRUE))
strata_all <- ifelse(cuas_score >= cutoff_all, "High", "Low")

strata_tumor <- rep("Non-neoplastic", length(cuas_score))
is_tumor <- grepl("Neoplastic", as.character(Type), ignore.case = TRUE)
if (any(is_tumor)) {
  cutoff_tumor <- as.numeric(quantile(cuas_score[is_tumor], probs = 0.80, na.rm = TRUE))
  strata_tumor[is_tumor] <- ifelse(cuas_score[is_tumor] >= cutoff_tumor, "High", "Low")
}

sc_cuas_out <- data.frame(
  id = rownames(data),
  Cu_AS = cuas_score,
  Cu_AS_strata_all = strata_all,
  Cu_AS_strata_tumor = strata_tumor,
  stringsAsFactors = FALSE
)
write.table(sc_cuas_out, file = "CuAS.txt", sep = "\t", quote = FALSE, row.names = FALSE)
