# =============================================================================
# Script: Monocle Pseudotime Trajectory Analysis Grouped by CuAS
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
library(monocle)
library(ggsci)
library(msigdbr)
library(clusterProfiler)
library(enrichplot)

plan("multisession", workers = 4)
options(future.globals.maxSize = 15000 * 1024^2)

# setwd("./")  # Set working directory to the folder containing input files
sce.mergeTEN <- readRDS("./sce.mergeTEN.rds")

# Subset neoplastic cells
tumor <- sce.mergeTEN[, Idents(sce.mergeTEN) %in% c("Neoplastic")]
rm(sce.mergeTEN)
gc()

Idents(tumor) <- tumor$Cu_AS_strata_tumor
tumor <- FindVariableFeatures(tumor)

expr_matrix <- as.matrix(tumor@assays$RNA@counts)
gene_ann <- data.frame(
  gene_short_name = row.names(expr_matrix),
  row.names = row.names(expr_matrix)
)
sample_ann <- tumor@meta.data

fd <- new("AnnotatedDataFrame", data = gene_ann)
pd <- new("AnnotatedDataFrame", data = sample_ann)
sc_cds_2 <- newCellDataSet(
  expr_matrix,
  phenoData = pd,
  featureData = fd,
  expressionFamily = negbinomial.size(),
  lowerDetectionLimit = 0.01
)
sc_cds_2 <- estimateSizeFactors(sc_cds_2)
sc_cds_2 <- estimateDispersions(sc_cds_2)

sc_cds_2 <- detectGenes(sc_cds_2, min_expr = 1)
expressed_genes <- row.names(subset(fData(sc_cds_2), num_cells_expressed >= 5))

# Order cells using differentially expressed genes between CuAS strata
diff_test_res <- differentialGeneTest(
  sc_cds_2[expressed_genes, ],
  fullModelFormulaStr = "~Cu_AS_strata_tumor",
  cores = 4,
  verbose = TRUE
)
ordering_genes <- row.names(subset(diff_test_res, qval < 1e-2))

sc_cds2 <- setOrderingFilter(sc_cds_2, ordering_genes)
sc_cds2 <- reduceDimension(sc_cds2, max_components = 2, num_dim = 6, reduction_method = "DDRTree")
sc_cds2 <- orderCells(sc_cds2)

pdf(file = "monocle_CuAS_strata.pdf", width = 6, height = 5)
print(plot_cell_trajectory(sc_cds2, color_by = "Cu_AS_strata_tumor", show_branch_points = TRUE))
dev.off()

pdf(file = "monocle_CuAS_State.pdf", width = 6, height = 5)
print(plot_cell_trajectory(sc_cds2, color_by = "State", show_branch_points = TRUE))
dev.off()

pdf(file = "monocle_CuAS_Pseudotime.pdf", width = 6, height = 5)
print(plot_cell_trajectory(sc_cds2, color_by = "Pseudotime", show_branch_points = TRUE))
dev.off()

pdf(file = "monocle_CuAS_Score.pdf", width = 6, height = 5)
print(plot_cell_trajectory(sc_cds2, color_by = "Cu_AS", show_branch_points = TRUE))
dev.off()

# Identify genes dynamically regulated along pseudotime
diff_pseudo <- differentialGeneTest(
  sc_cds2[expressed_genes, ],
  fullModelFormulaStr = "~sm.ns(Pseudotime)",
  cores = 4
)
sig_gene_names <- row.names(subset(diff_pseudo, qval < 0.05))

pdf(file = "monocle_CuAS_pseudotime_heatmap.pdf", width = 7, height = 8)
pseudoplot <- plot_pseudotime_heatmap(
  sc_cds2[sig_gene_names, ],
  num_clusters = 2,
  cores = 4,
  show_rownames = FALSE,
  return_heatmap = TRUE
)
dev.off()

# Functional enrichment of up- and down-regulated pseudotime gene clusters
clusters <- cutree(pseudoplot$tree_row, k = 2)
clustering <- data.frame(Gene_Clusters = as.character(clusters), row.names = names(clusters), stringsAsFactors = FALSE)

m_t2g_C5 <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "BP") %>%
  dplyr::select(gs_name, gene_symbol)

gene1 <- rownames(clustering)[clustering$Gene_Clusters == "1"]
em_group1 <- enricher(gene1, TERM2GENE = m_t2g_C5)
pdf(file = "GO_group1.pdf", width = 7, height = 7)
print(dotplot(em_group1, showCategory = 10))
dev.off()
write.csv(as.data.frame(em_group1), file = "heatmap_cluster1_enrichment.csv")

gene2 <- rownames(clustering)[clustering$Gene_Clusters == "2"]
em_group2 <- enricher(gene2, TERM2GENE = m_t2g_C5)
pdf(file = "GO_group2.pdf", width = 7, height = 7)
print(dotplot(em_group2, showCategory = 10))
dev.off()
write.csv(as.data.frame(em_group2), file = "heatmap_cluster2_enrichment.csv")

saveRDS(tumor, file = "./CuAS_pseudotime_tumor.rds")
