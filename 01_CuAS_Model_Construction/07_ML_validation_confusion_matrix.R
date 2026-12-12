# =============================================================================
# Script: Confusion Matrix Visualization and Fisher Exact Test for RF Validation
# Related Figures: Figure 1, Supplementary Figures 1-2
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================
# Note: Random Forest (RF, ntree = 100) classification was trained in the TCGA
# cohort (10-fold cross-validation) and evaluated on CGGA_325 and CGGA_693 in
# Weka v3.8.4 using the 42 shared cuproptosis-related genes as features and
# CuAS Strata (80th percentile High vs Low) as class labels. This script
# visualizes the resulting Weka 2x2 contingency matrices and computes Fisher's
# exact test p-values.

# setwd("./")  # Set working directory to the folder containing input files

plot_contingency_matrix <- function(tab_classify, pdf_file) {
  p.fisher <- fisher.test(tab_classify, workspace = 1e9)$p.value

  blue   <- "#204F8D"
  lblue  <- "#498EB9"
  dwhite <- "#B6D1E8"
  white  <- "#E6EAF7"

  pdf(pdf_file, width = 5, height = 5)
  par(bty = "n", mgp = c(2, 0.5, 0), mar = c(5.1, 6.1, 4.1, 2.1), tcl = -0.25, font.main = 3)
  par(xpd = NA)

  plot(
    c(0, ncol(tab_classify)),
    c(0, nrow(tab_classify)),
    col = "white",
    xlab = "",
    xaxt = "n",
    ylab = "",
    yaxt = "n"
  )
  title(paste("p-value = ", format(p.fisher, digits = 3, scientific = TRUE)), adj = 0, line = 0)

  # Draw y-axis (actual CuAS strata)
  axis(2, at = 0.5:(nrow(tab_classify) - 0.5), labels = FALSE)
  text(
    y = 0.5:(nrow(tab_classify) - 0.5),
    par("usr")[1],
    labels = rownames(tab_classify)[nrow(tab_classify):1],
    srt = 0,
    pos = 2,
    xpd = TRUE
  )
  mtext("actual", side = 2, line = 4.5)

  # Draw x-axis (RF-predicted CuAS strata)
  axis(1, at = 0.5:(ncol(tab_classify) - 0.5), labels = FALSE)
  text(
    x = 0.5:(ncol(tab_classify) - 0.5),
    par("usr")[1] - 0.2,
    labels = colnames(tab_classify),
    srt = 45,
    pos = 1,
    xpd = TRUE
  )
  mtext("predicted", side = 1, line = 3.5)

  # Map counts to linear color gradient
  input_matrix <- as.matrix(tab_classify)
  unq.value <- unique(sort(as.vector(input_matrix)))
  rbPal <- colorRampPalette(c(white, dwhite, lblue, blue))
  col.vec <- rbPal(max(unq.value) + 1)
  col.mat <- matrix(NA, byrow = TRUE, ncol = ncol(input_matrix), nrow = nrow(input_matrix))

  for (i in seq_len(nrow(col.mat))) {
    for (j in seq_len(ncol(col.mat))) {
      col.mat[i, j] <- col.vec[input_matrix[i, j] + 1]
    }
  }

  x_size <- ncol(input_matrix)
  y_size <- nrow(input_matrix)
  my_xleft <- rep(0:(x_size - 1), each = y_size)
  my_xright <- my_xleft + 1
  my_ybottom <- rep((y_size - 1):0, x_size)
  my_ytop <- my_ybottom + 1

  rect(
    xleft = my_xleft,
    ybottom = my_ybottom,
    xright = my_xright,
    ytop = my_ytop,
    col = col.mat,
    border = FALSE
  )
  text(my_xleft + 0.5, my_ybottom + 0.5, input_matrix, cex = 1.3)
  invisible(dev.off())

  return(p.fisher)
}

# 1. TCGA training cohort (10-fold cross-validation in Weka v3.8.4; n = 649)
tab_tcga <- data.frame(Low = c(498, 45), High = c(21, 85), row.names = c("Low", "High"))
plot_contingency_matrix(tab_tcga, "ContingencyTable_TCGA.pdf")

# 2. CGGA_325 validation cohort (trained on TCGA; n = 325)
tab_cgga325 <- data.frame(Low = c(200, 21), High = c(60, 44), row.names = c("Low", "High"))
plot_contingency_matrix(tab_cgga325, "ContingencyTable_CGGA_325.pdf")

# 3. CGGA_693 validation cohort (trained on TCGA; n = 693)
tab_cgga693 <- data.frame(Low = c(285, 24), High = c(270, 114), row.names = c("Low", "High"))
plot_contingency_matrix(tab_cgga693, "ContingencyTable_CGGA_693.pdf")
