# =============================================================================
# Script: SCENIC Transcription Factor Regulatory Network Inference (100 Extreme CuAS Cells)
# Related Figures: Figure 2, Supplementary Figure 3
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

rm(list = ls())

library(Seurat)
library(dplyr)
library(future)
library(future.apply)
library(ggsci)
library(RcisTarget)
library(SCENIC)
library(AUCell)
library(GENIE3)
library(singleseqgset)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)

plan("multisession", workers = 4)
options(future.globals.maxSize = 60000 * 1024^2)

# setwd("./")  # Set working directory to the folder containing input files

# 1. Prepare neoplastic cells and select the 100 cells with the highest (n = 50) and lowest (n = 50) CuAS
sce.mergeTEN <- readRDS("sce.mergeTEN.rds")
if (file.exists("output.txt")) {
  rt <- read.table("output.txt", sep = "\t", header = TRUE, check.names = FALSE)
  sce.mergeTEN$cluster <- rt$cluster
  sce.mergeTEN$Cu_AS <- rt$Cu_AS
  sce.mergeTEN$Cu_AS_strata_tumor <- rt$Cu_AS_strata_tumor
}
Idents(sce.mergeTEN) <- sce.mergeTEN$cluster

neoplastic_all <- sce.mergeTEN[, Idents(sce.mergeTEN) %in% c("Neoplastic", "Neoplastic1")]
rm(sce.mergeTEN)
gc()

if (ncol(neoplastic_all) > 100) {
  ord_cuas <- order(neoplastic_all$Cu_AS, decreasing = TRUE)
  top50_cells <- colnames(neoplastic_all)[head(ord_cuas, 50)]
  bot50_cells <- colnames(neoplastic_all)[tail(ord_cuas, 50)]
  tumor <- neoplastic_all[, c(top50_cells, bot50_cells)]
  tumor$CellType <- factor(c(rep("High", length(top50_cells)), rep("Low", length(bot50_cells))), levels = c("High", "Low"))
} else {
  tumor <- neoplastic_all
  tumor$CellType <- factor(tumor$Cu_AS_strata_tumor, levels = c("High", "Low"))
}
Idents(tumor) <- tumor$CellType

dir.create("int", showWarnings = FALSE)
cellInfo <- data.frame(
  nUMI = tumor$nCount_RNA,
  nGene = tumor$nFeature_RNA,
  CellType = tumor$CellType,
  row.names = colnames(tumor)
)
saveRDS(cellInfo, file = "int/cellInfo.Rds")

colVars <- list(CellType = c("High" = "#FED439FF", "Low" = "#709AE1FF"))
saveRDS(colVars, file = "int/colVars.Rds")
saveRDS(tumor, file = "int/tumor.Rds")

# 2. Initialize SCENIC and infer TF-target co-expression modules and regulons
org <- "hgnc"
dbDir <- "./cisTarget_databases"  # Folder containing human hg19/hg38 RcisTarget feather databases
myDatasetTitle <- "SCENIC_tumor_100cells"
data(defaultDbNames)
dbs <- defaultDbNames[["hgnc"]]
scenicOptions <- initializeScenic(org = org, dbDir = dbDir, dbs = dbs, datasetTitle = myDatasetTitle, nCores = 4)

dc <- readRDS("int/tumor.Rds")
exprMat <- as.matrix(dc@assays$RNA@counts)

genesKept <- geneFiltering(
  exprMat,
  scenicOptions = scenicOptions,
  minCountsPerGene = 3 * 0.1 * ncol(exprMat),
  minSamples = ncol(exprMat) * 0.1
)
exprMat_filtered <- log2(exprMat[genesKept, , drop = FALSE] + 1)
rm(exprMat)

runCorrelation(exprMat_filtered, scenicOptions)
runGenie3(exprMat_filtered, scenicOptions)
save(exprMat_filtered, scenicOptions, file = "input_GENIE3_tumor.Rdata")

scenicOptions@settings$nCores <- 1
runSCENIC_1_coexNetwork2modules(scenicOptions)
runSCENIC_2_createRegulons(scenicOptions)
runSCENIC_3_scoreCells(scenicOptions, exprMat_filtered)
save.image(file = "tumor_SCENIC.Rdata")

# 3. Extract regulon AUCell activity matrix and identify top 10 activated and top 10 inhibited TFs
regulonAUC <- loadInt(scenicOptions, "aucell_regulonAUC")
regulonAUC <- regulonAUC[onlyNonDuplicatedExtended(rownames(regulonAUC)), ]
auc_mat <- as.matrix(getAUC(regulonAUC))

group <- factor(tumor$CellType[colnames(auc_mat)], levels = c("High", "Low"))
names(group) <- colnames(auc_mat)

logfc.data <- logFC(cluster.ids = group, expr.mat = auc_mat)
logfc <- as.data.frame(do.call(cbind, logfc.data[[2]]))

tf_high <- row.names(logfc[order(logfc$High, decreasing = TRUE), , drop = FALSE])[1:10]
tf_low  <- row.names(logfc[order(logfc$Low, decreasing = TRUE), , drop = FALSE])[1:10]
genes <- unique(c(tf_high, tf_low))

cluster_info <- sort(group)
mat <- auc_mat[genes, names(cluster_info), drop = FALSE]

annotation_col <- data.frame(
  Cell_group = cluster_info,
  Site = tumor$tissue_type[names(cluster_info)],
  row.names = names(cluster_info)
)
ann_colors <- list(
  Cell_group = c("High" = "#FED439FF", "Low" = "#709AE1FF"),
  Site = c("Normal" = "navyblue", "Tumor" = "firebrick")
)

pdf(file = "TF_Heatmap.pdf", width = 6, height = 8)
ht_tf <- ComplexHeatmap::pheatmap(
  mat,
  color = colorRamp2(c(-2.5, 0, 2.5), c("#003366", "white", "#993333")),
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  border_color = NA,
  show_colnames = FALSE,
  fontsize = 8,
  scale = "row",
  use_raster = FALSE
)
ComplexHeatmap::draw(ht_tf)
dev.off()

save.image(file = "tumor_100_cells_SCENIC.Rdata")
