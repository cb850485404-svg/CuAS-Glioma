# =============================================================================
# Script: Kaplan-Meier Survival Analysis Between High- and Low-CuAS Groups
# Related Figures: Figure 1, Supplementary Figures 1-2
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(survival)
library(survminer)

clusterFile <- "cluster.txt"   # Sample ID and Strata (High / Low)
cliFile <- "clinical.txt"      # Sample ID, futime (days), and fustat (0/1)
# setwd("./")  # Set working directory to the folder containing input files

cluster <- read.table(clusterFile, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
cli <- read.table(cliFile, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
colnames(cli)[1:2] <- c("futime", "fustat")
if (max(cli$futime, na.rm = TRUE) > 100) {
  cli$futime <- cli$futime / 365
}

sameSample <- intersect(row.names(cluster), row.names(cli))
rt <- cbind(cli[sameSample, 1:2, drop = FALSE], cluster[sameSample, , drop = FALSE])

n_groups <- length(levels(factor(rt$Strata)))
diff <- survdiff(Surv(futime, fustat) ~ Strata, data = rt)
pValue <- 1 - pchisq(diff$chisq, df = n_groups - 1)
if (pValue < 0.001) {
  pValueLabel <- "p<0.001"
} else {
  pValueLabel <- paste0("p=", sprintf("%.03f", pValue))
}

fit <- survfit(Surv(futime, fustat) ~ Strata, data = rt)

bioCol <- c("#F8766D", "#16C3C8", "#FF0000", "#6E568C", "#7CC767", "#223D6C", "#D20A13", "#FFD121", "#088247", "#11AA4D")
bioCol <- bioCol[1:n_groups]

surPlot <- ggsurvplot(
  fit,
  data = rt,
  conf.int = FALSE,
  pval = pValueLabel,
  pval.size = 6,
  legend.title = "Strata",
  legend.labs = levels(factor(rt[, "Strata"])),
  legend = c(0.8, 0.8),
  font.legend = 10,
  xlab = "Time (years)",
  break.time.by = 1,
  palette = bioCol,
  surv.median.line = "hv",
  risk.table = TRUE,
  cumevents = FALSE,
  risk.table.height = 0.25
)

pdf(file = "survival.pdf", onefile = FALSE, width = 7, height = 5.5)
print(surPlot)
dev.off()
