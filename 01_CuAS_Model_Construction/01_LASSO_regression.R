# =============================================================================
# Script: LASSO Cox Regression and Coefficient Barplot for Cuproptosis Genes
# Related Figures: Figure 1, Supplementary Figures 1-2
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(glmnet)
library(survival)
library(ggpubr)

# setwd("./")  # Set working directory to the folder containing input files
set.seed(123)

# Input format (merge.txt): rows = samples, col 1 = futime (days), col 2 = fustat (0/1),
# cols 3..N = expression of cuproptosis-related genes shared across bulk cohorts
rt <- read.table("merge.txt", header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
if (max(rt$futime, na.rm = TRUE) > 100) {
  rt$futime <- rt$futime / 365
}

x <- as.matrix(rt[, 3:ncol(rt)])
y <- data.matrix(Surv(rt$futime, rt$fustat))
fit <- glmnet(x, y, family = "cox", maxit = 1000000)

pdf("lambda.pdf", width = 6, height = 5)
plot(fit, xvar = "lambda", label = TRUE)
dev.off()

cvfit <- cv.glmnet(x, y, family = "cox", maxit = 1000000)
pdf("min.pdf", width = 6, height = 5)
plot(cvfit)
abline(v = log(c(cvfit$lambda.min, cvfit$lambda.1se)), lty = "dashed")
dev.off()

# Extract cuproptosis-related genes with non-zero LASSO coefficients at lambda.min
coef_mat <- coef(fit, s = cvfit$lambda.min)
index <- which(as.numeric(coef_mat) != 0)
actCoef <- as.numeric(coef_mat)[index]
lassoGene <- row.names(coef_mat)[index]
geneCoef <- data.frame(Gene = lassoGene, Coef = actCoef, stringsAsFactors = FALSE)
write.table(geneCoef, file = "geneCoef.txt", sep = "\t", quote = FALSE, row.names = FALSE)

# Export expression matrix of LASSO-selected genes for downstream univariate Cox regression
lassoExp <- cbind(id = rownames(rt), rt[, c("futime", "fustat", lassoGene), drop = FALSE])
write.table(lassoExp, file = "output2.txt", sep = "\t", quote = FALSE, row.names = FALSE)

# Plot LASSO coefficient deviation barplot
plot_df <- data.frame(
  Name = geneCoef$Gene,
  Value = round(geneCoef$Coef, 4),
  stringsAsFactors = FALSE
)
plot_df$Regulate <- factor(ifelse(plot_df$Value < 0, "Down", "Up"), levels = c("Up", "Down"))

p_bar <- ggbarplot(
  plot_df,
  x = "Name",
  y = "Value",
  fill = "Regulate",
  color = "white",
  palette = "jco",
  sort.val = "desc",
  sort.by.groups = FALSE,
  x.text.angle = 90,
  xlab = "Gene",
  ylab = "LASSO coefficient",
  legend.title = "Direction",
  rotate = TRUE,
  ggtheme = theme_minimal()
)

pdf(file = "Deviation.pdf", width = 6, height = 8)
print(p_bar)
dev.off()
