# =============================================================================
# Script: Candidate Drug Prediction Using CTRP v2.0 and PRISM Databases (pRRophetic)
# Related Figures: Figure 6
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

library(tidyverse)
library(impute)       # KNN imputation for drug sensitivity matrices
library(pRRophetic)   # Drug sensitivity prediction via ridge regression
library(SimDesign)    # Suppress verbose console output during iterative prediction
library(ggplot2)
library(cowplot)

# setwd("./")  # Set working directory to the folder containing input files
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)

display.progress <- function(index, totalN, breakN = 20) {
  step_n <- max(1L, ceiling(totalN / breakN))
  if (index %% step_n == 0) {
    cat(paste0(round(index * 100 / totalN), "% "))
  }
}

pure.tumoexpr <- read.table("TCGA.TPM.txt", sep = "\t", row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
row.names(pure.tumoexpr) <- pure.tumoexpr[, 1]
pure.tumoexpr <- pure.tumoexpr[, -1, drop = FALSE]

Sinfo <- read.table("clinical.txt", sep = "\t", row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
row.names(Sinfo) <- Sinfo[, 1]
if (!("CuAS" %in% colnames(Sinfo)) && ("Cu_AS" %in% colnames(Sinfo))) {
  Sinfo$CuAS <- Sinfo$Cu_AS
}

# 1. Construct CTRP v2.0 AUC matrix and save to CTRP_AUC.txt (if raw table provided)
ctrp.ccl.anno <- read.table("CTRP_ccl_anno.txt", sep = "\t", row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
ctrp.cpd.anno <- read.delim("CTRP_cpd_anno.txt", sep = "\t", row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)

if (!file.exists("CTRP_AUC.txt") && file.exists("CTRP_AUC_raw.txt")) {
  auc <- read.table("CTRP_AUC_raw.txt", sep = "\t", row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
  auc$comb <- paste(auc$master_cpd_id, auc$master_ccl_id, sep = "-")
  auc <- apply(auc[, "area_under_curve", drop = FALSE], 2, function(x) tapply(x, INDEX = factor(auc$comb), FUN = max, na.rm = TRUE))
  auc <- as.data.frame(auc)
  auc$master_cpd_id <- sapply(strsplit(rownames(auc), "-", fixed = TRUE), "[", 1)
  auc$master_ccl_id <- sapply(strsplit(rownames(auc), "-", fixed = TRUE), "[", 2)
  auc <- reshape(auc, direction = "wide", timevar = "master_cpd_id", idvar = "master_ccl_id")
  colnames(auc) <- gsub("area_under_curve.", "", colnames(auc), fixed = TRUE)
  write.table(auc, "CTRP_AUC.txt", sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
}

# 2. Load CTRP v2.0 and PRISM Repurposing (19Q4) AUC matrices and preprocess
ctrp.auc <- read.table("CTRP_AUC.txt", sep = "\t", row.names = 1, check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
prism.auc <- read.delim("PRISM_AUC.txt", sep = "\t", row.names = 1, check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
prism.ccl.anno <- prism.auc[, 1:5]
prism.auc <- prism.auc[, -c(1:5)]

## a. Remove compounds with >20% missing values
ctrp.auc <- ctrp.auc[, apply(ctrp.auc, 2, function(x) sum(is.na(x))) < 0.2 * nrow(ctrp.auc)]
prism.auc <- prism.auc[, apply(prism.auc, 2, function(x) sum(is.na(x))) < 0.2 * nrow(prism.auc)]

## b. Exclude haematopoietic and lymphoid tissue cell lines from CTRP
rmccl <- paste0("CCL", na.omit(ctrp.ccl.anno[which(ctrp.ccl.anno$ccle_primary_site == "haematopoietic_and_lymphoid_tissue"), "master_ccl_id"]))
rownames(ctrp.auc) <- paste0("CCL", rownames(ctrp.auc))
ctrp.auc <- ctrp.auc[setdiff(rownames(ctrp.auc), rmccl), ]

## c. Impute remaining missing values using KNN and normalize AUC scale to [0, 1]
ctrp.auc.knn <- impute.knn(as.matrix(ctrp.auc))$data
prism.auc.knn <- impute.knn(as.matrix(prism.auc))$data
ctrp.auc.knn <- ctrp.auc.knn / ceiling(max(ctrp.auc.knn))
prism.auc.knn <- prism.auc.knn / ceiling(max(prism.auc.knn))

# 3. Load CCLE cell line RNA-seq TPM expression profiles and map Ensembl IDs to gene symbols
ccl.expr <- read.table("CCLE_RNAseq_rsem_genes_tpm_20180929.txt", sep = "\t", row.names = 1, check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
Ginfo <- read.table("overlapTable27.txt", sep = "\t", row.names = 1, check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)

ccl.expr <- ccl.expr[, -1]
rownames(ccl.expr) <- sapply(strsplit(rownames(ccl.expr), ".", fixed = TRUE), "[", 1)
comgene <- intersect(rownames(ccl.expr), rownames(Ginfo))
ccl.expr <- ccl.expr[comgene, ]
ccl.expr$gene <- Ginfo[comgene, "genename"]
ccl.expr <- ccl.expr[!duplicated(ccl.expr$gene), ]
rownames(ccl.expr) <- ccl.expr$gene
ccl.expr <- ccl.expr[, -ncol(ccl.expr)]

# 4. CTRP v2.0 ridge-regression drug response prediction
keepgene <- apply(ccl.expr, 1, mad) > 0.5
trainExpr <- log2(ccl.expr[keepgene, ] + 1)
colnames(trainExpr) <- sapply(strsplit(colnames(trainExpr), "_", fixed = TRUE), "[", 1)
trainPtype <- as.data.frame(ctrp.auc.knn)

ccl.name <- ccl.miss <- c()
for (i in rownames(trainPtype)) {
  clean_id <- gsub("CCL", "", i)
  if (!is.element(clean_id, ctrp.ccl.anno$master_ccl_id)) {
    ccl.miss <- c(ccl.miss, i)
    ccl.name <- c(ccl.name, i)
  } else {
    ccl.name <- c(ccl.name, ctrp.ccl.anno[which(ctrp.ccl.anno$master_ccl_id == clean_id)[1], "ccl_name"])
  }
}

cpd.name <- cpd.miss <- c()
for (i in colnames(trainPtype)) {
  if (!is.element(i, ctrp.cpd.anno$master_cpd_id)) {
    cpd.miss <- c(cpd.miss, i)
    cpd.name <- c(cpd.name, i)
  } else {
    cpd.name <- c(cpd.name, ctrp.cpd.anno[which(ctrp.cpd.anno$master_cpd_id == i)[1], "cpd_name"])
  }
}

rownames(trainPtype) <- ccl.name
trainPtype <- trainPtype[setdiff(rownames(trainPtype), ccl.miss), ]
colnames(trainPtype) <- cpd.name
trainPtype <- trainPtype[, setdiff(colnames(trainPtype), cpd.miss)]
comccl <- intersect(rownames(trainPtype), colnames(trainExpr))
trainExpr <- trainExpr[, comccl]
trainPtype <- trainPtype[comccl, ]

keepgene_test <- apply(pure.tumoexpr, 1, mad) > 0.5
testExpr <- log2(pure.tumoexpr[keepgene_test, ] + 1)
comgene_ctrp <- intersect(rownames(trainExpr), rownames(testExpr))
trainExpr <- as.matrix(trainExpr[comgene_ctrp, ])
testExpr <- as.matrix(testExpr[comgene_ctrp, ])

outTab <- NULL
for (i in seq_len(ncol(trainPtype))) {
  display.progress(index = i, totalN = ncol(trainPtype))
  d <- colnames(trainPtype)[i]
  tmp <- log2(as.vector(trainPtype[, d]) + 0.00001)
  ptypeOut <- quiet(calcPhenotype(
    trainingExprData = trainExpr,
    trainingPtype = tmp,
    testExprData = testExpr,
    powerTransformPhenotype = FALSE,
    selection = 1
  ))
  ptypeOut <- 2^ptypeOut - 0.00001
  outTab <- rbind.data.frame(outTab, ptypeOut)
}
dimnames(outTab) <- list(colnames(trainPtype), colnames(testExpr))
ctrp.pred.auc <- outTab

# 5. PRISM 19Q4 ridge-regression drug response prediction
keepgene <- apply(ccl.expr, 1, mad) > 0.5
trainExpr <- log2(ccl.expr[keepgene, ] + 1)
colnames(trainExpr) <- sapply(strsplit(colnames(trainExpr), "_", fixed = TRUE), "[", 1)
trainPtype <- as.data.frame(prism.auc.knn)
rownames(trainPtype) <- prism.ccl.anno[rownames(trainPtype), "cell_line_display_name"]
comccl <- intersect(rownames(trainPtype), colnames(trainExpr))
trainExpr <- trainExpr[, comccl]
trainPtype <- trainPtype[comccl, ]

testExpr <- log2(pure.tumoexpr[keepgene_test, ] + 1)
comgene_prism <- intersect(rownames(trainExpr), rownames(testExpr))
trainExpr <- as.matrix(trainExpr[comgene_prism, ])
testExpr <- as.matrix(testExpr[comgene_prism, ])

outTab <- NULL
for (i in seq_len(ncol(trainPtype))) {
  display.progress(index = i, totalN = ncol(trainPtype))
  d <- colnames(trainPtype)[i]
  tmp <- log2(as.vector(trainPtype[, d]) + 0.00001)
  ptypeOut <- quiet(calcPhenotype(
    trainingExprData = trainExpr,
    trainingPtype = tmp,
    testExprData = testExpr,
    powerTransformPhenotype = FALSE,
    selection = 1
  ))
  ptypeOut <- 2^ptypeOut - 0.00001
  outTab <- rbind.data.frame(outTab, ptypeOut)
}
dimnames(outTab) <- list(colnames(trainPtype), colnames(testExpr))
prism.pred.auc <- outTab

# 6. Screen candidate compounds targeting High-CuAS gliomas (80th percentile cutoff; log2FC > 0.08 & Spearman r < -0.30)
common_samples <- Reduce(intersect, list(rownames(Sinfo), colnames(ctrp.pred.auc), colnames(prism.pred.auc)))
Sinfo <- Sinfo[common_samples, , drop = FALSE]
cutoff_80 <- quantile(Sinfo$CuAS, probs = 0.80, na.rm = TRUE)
top_cuas <- Sinfo[Sinfo$CuAS >= cutoff_80, , drop = FALSE]
bot_cuas <- Sinfo[Sinfo$CuAS < cutoff_80, , drop = FALSE]

ctrp.log2fc <- vapply(rownames(ctrp.pred.auc), function(d) {
  a <- mean(as.numeric(ctrp.pred.auc[d, rownames(top_cuas)]), na.rm = TRUE)
  b <- mean(as.numeric(ctrp.pred.auc[d, rownames(bot_cuas)]), na.rm = TRUE)
  log2(b / a)
}, numeric(1))
candidate.ctrp <- ctrp.log2fc[ctrp.log2fc > 0.08]

prism.log2fc <- vapply(rownames(prism.pred.auc), function(d) {
  a <- mean(as.numeric(prism.pred.auc[d, rownames(top_cuas)]), na.rm = TRUE)
  b <- mean(as.numeric(prism.pred.auc[d, rownames(bot_cuas)]), na.rm = TRUE)
  log2(b / a)
}, numeric(1))
candidate.prism <- prism.log2fc[prism.log2fc > 0.08]

ctrp.cor <- ctrp.cor.p <- numeric(nrow(ctrp.pred.auc))
names(ctrp.cor) <- names(ctrp.cor.p) <- rownames(ctrp.pred.auc)
for (i in seq_len(nrow(ctrp.pred.auc))) {
  d <- rownames(ctrp.pred.auc)[i]
  res <- suppressWarnings(cor.test(as.numeric(ctrp.pred.auc[d, rownames(Sinfo)]), as.numeric(Sinfo$CuAS), method = "spearman"))
  ctrp.cor[i] <- as.numeric(res$estimate)
  ctrp.cor.p[i] <- res$p.value
}
candidate.ctrp2 <- ctrp.cor[ctrp.cor < -0.30]
ctrp.candidate <- intersect(names(candidate.ctrp), names(candidate.ctrp2))

prism.cor <- prism.cor.p <- numeric(nrow(prism.pred.auc))
names(prism.cor) <- names(prism.cor.p) <- rownames(prism.pred.auc)
for (i in seq_len(nrow(prism.pred.auc))) {
  d <- rownames(prism.pred.auc)[i]
  res <- suppressWarnings(cor.test(as.numeric(prism.pred.auc[d, rownames(Sinfo)]), as.numeric(Sinfo$CuAS), method = "spearman"))
  prism.cor[i] <- as.numeric(res$estimate)
  prism.cor.p[i] <- res$p.value
}
candidate.prism2 <- prism.cor[prism.cor < -0.30]
prism.candidate <- intersect(names(candidate.prism), names(candidate.prism2))

# 7. Plot correlation lollipop panels and predicted AUC boxplots
darkblue  <- "#0772B9"
lightblue <- "#48C8EF"
darkred   <- "#E61C65"
lightred  <- "#F9BDBF"

cor.data.ctrp <- data.frame(
  drug = ctrp.candidate,
  r = ctrp.cor[ctrp.candidate],
  p = -log10(ctrp.cor.p[ctrp.candidate] + 1e-16),
  stringsAsFactors = FALSE
)
p1 <- ggplot(data = cor.data.ctrp, aes(r, forcats::fct_reorder(drug, r, .desc = TRUE))) +
  geom_segment(aes(xend = 0, yend = drug), linetype = 2) +
  geom_point(aes(size = p), col = darkred) +
  scale_size_continuous(range = c(2, 8)) +
  scale_x_reverse(breaks = c(0, -0.3, -0.5), expand = expansion(mult = c(0.01, 0.1))) +
  theme_classic() +
  labs(x = "Correlation coefficient", y = "", size = bquote("-log"[10] ~ "(" ~ italic(P) ~ "-value)")) +
  theme(legend.position = "bottom", axis.line.y = element_blank())

cor.data.prism <- data.frame(
  drug = sapply(strsplit(prism.candidate, " (", fixed = TRUE), "[", 1),
  r = prism.cor[prism.candidate],
  p = -log10(prism.cor.p[prism.candidate] + 1e-16),
  stringsAsFactors = FALSE
)
p2 <- ggplot(data = cor.data.prism, aes(r, forcats::fct_reorder(drug, r, .desc = TRUE))) +
  geom_segment(aes(xend = 0, yend = drug), linetype = 2) +
  geom_point(aes(size = p), col = darkblue) +
  scale_size_continuous(range = c(2, 8)) +
  scale_x_reverse(breaks = c(0, -0.3, -0.5), expand = expansion(mult = c(0.01, 0.1))) +
  theme_classic() +
  labs(x = "Correlation coefficient", y = "", size = bquote("-log"[10] ~ "(" ~ italic(P) ~ "-value)")) +
  theme(legend.position = "bottom", axis.line.y = element_blank())

ctrp.boxdata <- NULL
for (d in ctrp.candidate) {
  a <- as.numeric(ctrp.pred.auc[d, rownames(top_cuas)])
  b <- as.numeric(ctrp.pred.auc[d, rownames(bot_cuas)])
  p_val <- wilcox.test(a, b)$p.value
  sig_sym <- as.character(cut(p_val, c(0, 0.001, 0.01, 0.05, 1), labels = c("***", "**", "*", "")))
  ctrp.boxdata <- rbind.data.frame(
    ctrp.boxdata,
    data.frame(
      drug = d,
      auc = c(a, b),
      p = p_val,
      s = sig_sym,
      group = rep(c("High CuAS", "Low CuAS"), c(nrow(top_cuas), nrow(bot_cuas))),
      stringsAsFactors = FALSE
    ),
    stringsAsFactors = FALSE
  )
}
ctrp.sig.df <- unique(ctrp.boxdata[, c("drug", "s")])
ctrp.sig.df$y <- max(ctrp.boxdata$auc, na.rm = TRUE)

p3 <- ggplot(ctrp.boxdata, aes(drug, auc, fill = group)) +
  geom_boxplot(aes(col = group), outlier.shape = NA) +
  geom_text(data = ctrp.sig.df, aes(x = drug, y = y, label = s), inherit.aes = FALSE) +
  scale_fill_manual(values = c(darkred, lightred)) +
  scale_color_manual(values = c(darkred, lightred)) +
  xlab(NULL) +
  ylab("Estimated AUC value") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 0.5, vjust = 0.5, size = 10),
    legend.position = "bottom",
    legend.title = element_blank()
  )
dat3 <- ggplot_build(p3)$data[[1]]
p3 <- p3 + geom_segment(data = dat3, aes(x = xmin, xend = xmax, y = middle, yend = middle), color = "white", inherit.aes = FALSE)

prism.boxdata <- NULL
for (d in prism.candidate) {
  a <- as.numeric(prism.pred.auc[d, rownames(top_cuas)])
  b <- as.numeric(prism.pred.auc[d, rownames(bot_cuas)])
  p_val <- wilcox.test(a, b)$p.value
  sig_sym <- as.character(cut(p_val, c(0, 0.001, 0.01, 0.05, 1), labels = c("***", "**", "*", "")))
  prism.boxdata <- rbind.data.frame(
    prism.boxdata,
    data.frame(
      drug = sapply(strsplit(d, " (", fixed = TRUE), "[", 1),
      auc = c(a, b),
      p = p_val,
      s = sig_sym,
      group = rep(c("High CuAS", "Low CuAS"), c(nrow(top_cuas), nrow(bot_cuas))),
      stringsAsFactors = FALSE
    ),
    stringsAsFactors = FALSE
  )
}
prism.sig.df <- unique(prism.boxdata[, c("drug", "s")])
prism.sig.df$y <- max(prism.boxdata$auc, na.rm = TRUE)

p4 <- ggplot(prism.boxdata, aes(drug, auc, fill = group)) +
  geom_boxplot(aes(col = group), outlier.shape = NA) +
  geom_text(data = prism.sig.df, aes(x = drug, y = y, label = s), inherit.aes = FALSE) +
  scale_fill_manual(values = c(darkblue, lightblue)) +
  scale_color_manual(values = c(darkblue, lightblue)) +
  xlab(NULL) +
  ylab("Estimated AUC value") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 0.5, vjust = 0.5, size = 10),
    legend.position = "bottom",
    legend.title = element_blank()
  )
dat4 <- ggplot_build(p4)$data[[1]]
p4 <- p4 + geom_segment(data = dat4, aes(x = xmin, xend = xmax, y = middle, yend = middle), color = "white", inherit.aes = FALSE)

combined_drug_plot <- plot_grid(p1, p3, p2, p4, ncol = 2, rel_widths = c(2, 2))
ggsave(filename = "drug_target.pdf", plot = combined_drug_plot, width = 10, height = 8)

save(ctrp.pred.auc, prism.pred.auc, ctrp.candidate, prism.candidate, file = "drug_predictions.RData")
