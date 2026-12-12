# =============================================================================
# Script: Time-Dependent ROC Analysis for CuAS Prognostic Performance
# Related Figures: Figure 1, Supplementary Figures 1-2
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(survival)
library(survminer)
library(timeROC)

inputFile <- "input.txt"   # Columns: id, futime (years or days), fustat (0/1), Cu_AS, ...
outFile <- "ROC.pdf"
# setwd("./")  # Set working directory to the folder containing input files

rt <- read.table(inputFile, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)

# Convert survival time from days to years if provided in days
if (max(rt$futime, na.rm = TRUE) > 100) {
  rt$futime <- rt$futime / 365
}

bioCol <- rainbow(ncol(rt) - 2)

# Plot 1-year time-dependent ROC curves across prognostic markers
aucText <- c()
pdf(file = outFile, width = 6, height = 6)

i <- 3
ROC_rt <- timeROC(
  T = rt$futime,
  delta = rt$fustat,
  marker = rt[, i],
  cause = 1,
  weighting = "aalen",
  times = c(1),
  ROC = TRUE
)
plot(ROC_rt, time = 1, col = bioCol[i - 2], title = FALSE, lwd = 2)
aucText <- c(paste0(colnames(rt)[i], ", AUC=", sprintf("%.3f", ROC_rt$AUC[2])))
abline(0, 1)

if (ncol(rt) > 3) {
  for (i in 4:ncol(rt)) {
    ROC_rt <- timeROC(
      T = rt$futime,
      delta = rt$fustat,
      marker = rt[, i],
      cause = 1,
      weighting = "aalen",
      times = c(1),
      ROC = TRUE
    )
    plot(ROC_rt, time = 1, col = bioCol[i - 2], title = FALSE, lwd = 2, add = TRUE)
    aucText <- c(aucText, paste0(colnames(rt)[i], ", AUC=", sprintf("%.3f", ROC_rt$AUC[2])))
  }
}

legend("bottomright", aucText, lwd = 2, bty = "n", col = bioCol[1:(ncol(rt) - 2)])
dev.off()
