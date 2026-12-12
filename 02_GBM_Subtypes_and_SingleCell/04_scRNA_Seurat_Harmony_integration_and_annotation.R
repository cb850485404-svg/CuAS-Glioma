# =============================================================================
# Script: Single-Cell RNA-seq Integration (GSE84465), Harmony Batch Correction,
#         SingleR Annotation, and t-SNE Visualization
# Related Figures: Figure 2, Supplementary Figure 3
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

# setwd("./")  # Set working directory to the folder containing input files
rm(list = ls())

library(Seurat)       # v4.0.5
library(dplyr)
library(future)
library(future.apply)
library(DoubletFinder)
library(limma)
library(harmony)
library(tidyverse)
library(SingleR)
library(celldex)
library(ggsci)
library(RColorBrewer)
library(ComplexHeatmap)
library(msigdbr)
library(stringr)

plan("multisession", workers = 4)
options(future.globals.maxSize = 10000 * 1024^2)

# 1. Load GSE84465 GBM single-cell expression matrices (4 patients: BT_S2, BT_S1, BT_S4, BT_S6)
read_sample_seurat <- function(file_path, sample_id) {
  srr <- read.table(file_path, header = TRUE, sep = "\t", check.names = FALSE)
  srr <- as.matrix(srr)
  rownames(srr) <- srr[, 1]
  exp_mat <- srr[, 2:ncol(srr), drop = FALSE]
  num_mat <- matrix(
    as.numeric(as.matrix(exp_mat)),
    nrow = nrow(exp_mat),
    dimnames = list(rownames(exp_mat), colnames(exp_mat))
  )
  num_mat <- avereps(num_mat)
  obj <- CreateSeuratObject(counts = num_mat, project = "seurat", min.cells = 3, min.features = 50, names.delim = "_")
  obj@meta.data$orig.ident <- sample_id
  return(obj)
}

pbmc1 <- read_sample_seurat("BT_S2.txt", "BT_S2")
pbmc2 <- read_sample_seurat("BT_S1.txt", "BT_S1")
pbmc3 <- read_sample_seurat("BT_S4.txt", "BT_S4")
pbmc4 <- read_sample_seurat("BT_S6.txt", "BT_S6")

sce.mergeTEN <- merge(pbmc1, y = c(pbmc2, pbmc3, pbmc4), project = "scTEN")
rm(pbmc1, pbmc2, pbmc3, pbmc4)
gc()

# 2. Quality control, normalization, cell-cycle regression, and Harmony integration
sce.mergeTEN[["percent.mt"]] <- PercentageFeatureSet(object = sce.mergeTEN, pattern = "^MT-")
sce.mergeTEN <- CellCycleScoring(
  sce.mergeTEN,
  s.features = cc.genes$s.genes,
  g2m.features = cc.genes$g2m.genes,
  set.ident = TRUE
)

sce.mergeTEN <- subset(
  sce.mergeTEN,
  subset = nFeature_RNA > 200 & nFeature_RNA < 10000 & percent.mt < 20 & nCount_RNA > 100 & nCount_RNA < 150000
)
sce.mergeTEN <- NormalizeData(sce.mergeTEN, verbose = TRUE)
sce.mergeTEN <- FindVariableFeatures(sce.mergeTEN, selection.method = "vst", nfeatures = 2000)
sce.mergeTEN <- ScaleData(sce.mergeTEN, vars.to.regress = c("percent.mt", "S.Score", "G2M.Score"), verbose = TRUE)
sce.mergeTEN <- RunPCA(sce.mergeTEN, verbose = TRUE, npcs = 50)
sce.mergeTEN <- RunHarmony(sce.mergeTEN, group.by.vars = c("orig.ident"), plot_convergence = TRUE)

# Clustering and non-linear dimensional reduction on Harmony embeddings
sce.mergeTEN <- sce.mergeTEN %>%
  FindNeighbors(reduction = "harmony", dims = 1:30) %>%
  FindClusters(resolution = 2) %>%
  RunUMAP(reduction = "harmony", dims = 1:30) %>%
  RunTSNE(reduction = "harmony", dims = 1:30)

sce.mergeTEN$tissue_type <- "Tumor"

sce.mergeTEN.markers <- FindAllMarkers(sce.mergeTEN, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(sce.mergeTEN.markers, "sce.mergeTEN.markers.csv")

# Inspect canonical astrocyte/glial markers
FeaturePlot(sce.mergeTEN, features = c("GFAP", "MT1G", "CXCL14", "ETNPPL", "SPARCL1"), reduction = "tsne", label = TRUE)

# 3. Cell-type annotation combining Darmanis et al. prior annotations and SingleR immune/stromal refinement
sc_data <- as.matrix(sce.mergeTEN@assays$RNA@counts)
hpca.se <- HumanPrimaryCellAtlasData()
pred.hesc <- SingleR(test = sc_data, ref = hpca.se, assay.type.test = 1, labels = hpca.se$label.main)
write.table(pred.hesc, file = "preprocessed_samples.txt", sep = "\t", quote = FALSE, row.names = TRUE)
write.table(pred.hesc$labels, file = "Annotation.txt", sep = "\t", quote = FALSE, row.names = TRUE)

sce.mergeTEN$cluster <- pred.hesc$labels
Idents(sce.mergeTEN) <- sce.mergeTEN$cluster

pdf(file = "TSNE_Annotation.pdf", width = 7, height = 5)
print(DimPlot(sce.mergeTEN, reduction = "tsne", label = FALSE, pt.size = 1.5))
dev.off()

# 4. Doublet detection with DoubletFinder
sce.mergeTEN_db <- sce.mergeTEN
sweep.res.list <- paramSweep_v3(sce.mergeTEN_db, PCs = 1:30)
sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
pK_value <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))
annotations <- sce.mergeTEN_db@meta.data$RNA_snn_res.2
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.075 * nrow(sce.mergeTEN_db@meta.data))
nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))
pN_value <- 0.25

sce.mergeTEN_db <- doubletFinder_v3(sce.mergeTEN_db, PCs = 1:30, pN = pN_value, pK = pK_value, nExp = nExp_poi.adj, reuse.pANN = FALSE)
df_col <- grep("^DF\\.classifications_", colnames(sce.mergeTEN_db@meta.data), value = TRUE)[1]
sce.mergeTEN$doublets <- sce.mergeTEN_db@meta.data[[df_col]]
rm(sce.mergeTEN_db)

pdf(file = "TSNE_Sample.pdf", width = 6, height = 5)
print(DimPlot(sce.mergeTEN, reduction = "tsne", group.by = "orig.ident", label = FALSE, pt.size = 1.5))
dev.off()

# Export processed metadata and expression matrices for single-cell CuAS PCA scoring (Script 05)
saveRDS(sce.mergeTEN, file = "sce.mergeTEN.rds")
write.table(sce.mergeTEN@meta.data, file = "Metadata.txt", sep = "\t", quote = FALSE, row.names = TRUE)
write.table(sce.mergeTEN@assays$RNA@counts, file = "expression_initial.txt", sep = "\t", quote = FALSE, row.names = TRUE)
write.table(sce.mergeTEN@assays$RNA@data, file = "expression_adjust.txt", sep = "\t", quote = FALSE, row.names = TRUE)

# 5. Integrate computed single-cell CuAS scores and GBM cellular state annotations (after running Scripts 05 & 06)
if (file.exists("output.txt")) {
  rt <- read.table("output.txt", sep = "\t", header = TRUE, check.names = FALSE)
  sce.mergeTEN$Cu_AS <- rt$Cu_AS
  sce.mergeTEN$Subtype <- rt$Subtype
  sce.mergeTEN$Group <- rt$Group
  sce.mergeTEN$Cu_AS_strata_all <- rt$Cu_AS_strata_all
  sce.mergeTEN$Cu_AS_strata_tumor <- rt$Cu_AS_strata_tumor
  sce.mergeTEN$cluster <- rt$cluster
  Idents(sce.mergeTEN) <- sce.mergeTEN$cluster
  saveRDS(sce.mergeTEN, file = "sce.mergeTEN.rds")

  pdf(file = "TSNE_CuAS.pdf", width = 6, height = 5)
  print(FeaturePlot(sce.mergeTEN, features = c("Cu_AS"), reduction = "tsne", label = FALSE, pt.size = 1.5))
  dev.off()

  pdf(file = "TSNE_Group.pdf", width = 6, height = 5)
  print(DimPlot(sce.mergeTEN, reduction = "tsne", group.by = "Group", label = FALSE, pt.size = 1.5))
  dev.off()

  pdf(file = "TSNE_Subtype.pdf", width = 6, height = 5)
  print(DimPlot(sce.mergeTEN, reduction = "tsne", group.by = "Subtype", label = FALSE, pt.size = 1.5))
  dev.off()

  pdf(file = "TSNE_CuAS_tumor.pdf", width = 6, height = 5)
  print(DimPlot(sce.mergeTEN, reduction = "tsne", group.by = "Cu_AS_strata_tumor", label = FALSE, pt.size = 1.5))
  dev.off()

  # Differential expression between High- and Low-CuAS neoplastic cells
  tumor_cells <- subset(sce.mergeTEN, subset = Cu_AS_strata_tumor %in% c("High", "Low"))
  Idents(tumor_cells) <- tumor_cells$Cu_AS_strata_tumor
  diff_cuas <- FindMarkers(tumor_cells, ident.1 = "High", ident.2 = "Low", only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0.25)
  write.table(diff_cuas, file = "diff.txt", sep = "\t", quote = FALSE, row.names = TRUE)
}

# 6. Marker gene visualization across annotated cell types
Idents(sce.mergeTEN) <- sce.mergeTEN$cluster
markers <- FindAllMarkers(sce.mergeTEN, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(markers, "markers.csv")

cors <- pal_igv()(13)
features <- intersect(c("EGFR", "ERMN", "APOD", "CCL3", "CCK", "COL3A1", "LYZ", "AGXT2L1", "GPNMB"), rownames(sce.mergeTEN))

pdf(file = "featuregene_vlnplot.pdf", width = 10, height = 8)
print(VlnPlot(sce.mergeTEN, features = features, cols = cors, pt.size = 0))
dev.off()

pdf(file = "featuregene_dotplot.pdf", width = 10, height = 5)
print(DotPlot(sce.mergeTEN, features = features, cols = c("grey", "darkblue")))
dev.off()

genemeanMatrix <- AverageExpression(sce.mergeTEN)$RNA
geneMatrix <- genemeanMatrix[features, , drop = FALSE]
annotation_col <- data.frame(CellType = factor(colnames(geneMatrix), levels = colnames(geneMatrix)))
rownames(annotation_col) <- colnames(geneMatrix)

pdf(file = "featuregene_complexheatmap.pdf", width = 6, height = 6)
ht_markers <- ComplexHeatmap::pheatmap(
  as.matrix(geneMatrix),
  annotation_col = annotation_col,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  scale = "row",
  color = colorRampPalette(rev(brewer.pal(n = 11, name = "RdYlBu")))(50)
)
ComplexHeatmap::draw(ht_markers)
dev.off()

saveRDS(sce.mergeTEN, file = "sce.mergeTEN.rds")
