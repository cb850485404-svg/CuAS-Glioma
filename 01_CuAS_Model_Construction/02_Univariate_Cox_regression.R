# =============================================================================
# Script: Univariate Cox Regression for Prognostic Cuproptosis-Related Genes
# Related Figures: Figure 1, Supplementary Figures 1-2
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(survival)

pFilter <- 0.05
# setwd("./")  # Set working directory to the folder containing input files

# Input format (output2.txt): col 1 = sample id, col 2 = futime, col 3 = fustat,
# cols 4..N = LASSO-selected cuproptosis-related genes
rt <- read.table("output2.txt", header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)

outTab <- data.frame()
sigGenes <- c("futime", "fustat")

for (i in colnames(rt[, 3:ncol(rt), drop = FALSE])) {
  cox <- coxph(Surv(futime, fustat) ~ rt[, i], data = rt)
  coxSummary <- summary(cox)
  coxP <- coxSummary$coefficients[, "Pr(>|z|)"]
  if (!is.na(coxP) && coxP < pFilter) {
    sigGenes <- c(sigGenes, i)
    outTab <- rbind(
      outTab,
      data.frame(
        id = i,
        HR = coxSummary$conf.int[, "exp(coef)"],
        HR.95L = coxSummary$conf.int[, "lower .95"],
        HR.95H = coxSummary$conf.int[, "upper .95"],
        pvalue = coxP,
        stringsAsFactors = FALSE
      )
    )
  }
}

write.table(outTab, file = "tcgaUniCox.txt", sep = "\t", row.names = FALSE, quote = FALSE)
uniSigExp <- rt[, sigGenes, drop = FALSE]
uniSigExp <- cbind(id = row.names(uniSigExp), uniSigExp)
write.table(uniSigExp, file = "tcgaUniSigExp.txt", sep = "\t", row.names = FALSE, quote = FALSE)

# Forest plot of prognostic cuproptosis-related genes
rt_cox <- read.table("tcgaUniCox.txt", header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
gene <- rownames(rt_cox)
hr <- sprintf("%.3f", rt_cox$HR)
hrLow <- sprintf("%.3f", rt_cox$HR.95L)
hrHigh <- sprintf("%.3f", rt_cox$HR.95H)
Hazard.ratio <- paste0(hr, "(", hrLow, "-", hrHigh, ")")
pVal <- ifelse(rt_cox$pvalue < 0.001, "<0.001", sprintf("%.3f", rt_cox$pvalue))

pdf(file = "forest.pdf", width = 6, height = 5)
n <- nrow(rt_cox)
nRow <- n + 1
ylim <- c(1, nRow)
layout(matrix(c(1, 2), ncol = 2), widths = c(3, 2))

xlim <- c(0, 3)
par(mar = c(4, 2.5, 2, 1))
plot(1, xlim = xlim, ylim = ylim, type = "n", axes = FALSE, xlab = "", ylab = "")
text.cex <- 0.8
text(0, n:1, gene, adj = 0, cex = text.cex)
text(1.5 - 0.5 * 0.2, n:1, pVal, adj = 1, cex = text.cex)
text(1.5 - 0.5 * 0.2, n + 1, "pvalue", cex = text.cex, font = 2, adj = 1)
text(3, n:1, Hazard.ratio, adj = 1, cex = text.cex)
text(3, n + 1, "Hazard ratio", cex = text.cex, font = 2, adj = 1)

par(mar = c(4, 1, 2, 1), mgp = c(2, 0.5, 0))
xlim <- c(0, 2)
plot(1, xlim = xlim, ylim = ylim, type = "n", axes = FALSE, ylab = "", xaxs = "i", xlab = "Hazard ratio")
arrows(as.numeric(hrLow), n:1, as.numeric(hrHigh), n:1, angle = 90, code = 3, length = 0.05, col = "darkblue", lwd = 2.5)
abline(v = 1, col = "black", lty = 2, lwd = 2)
boxcolor <- ifelse(as.numeric(hr) > 1, "red", "green")
points(as.numeric(hr), n:1, pch = 15, col = boxcolor, cex = 1.3)
axis(1)
dev.off()
