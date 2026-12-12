# =============================================================================
# Script: CellChat Intercellular Communication Analysis Between Neoplastic and Immune Cells
# Related Figures: Figure 5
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
library(stringr)
library(CellChat)
library(ComplexHeatmap)

plan("multisession", workers = 4)
options(future.globals.maxSize = 60000 * 1024^2)
# setwd("./")  # Set working directory to the folder containing input files

# 1. Load single-cell dataset and subset major CNS and myeloid populations
sce.mergeTEN <- readRDS("./sce.mergeTEN.rds")
if (file.exists("output.txt")) {
  rt <- read.table("output.txt", sep = "\t", header = TRUE, check.names = FALSE)
  sce.mergeTEN$cluster <- rt$cluster
}
Idents(sce.mergeTEN) <- sce.mergeTEN$cluster

exclude_minor <- c("HSC_-G-CSF", "B_cell", "Chondrocytes", "NK_cell")
sce.mergeTEN <- sce.mergeTEN[, !(Idents(sce.mergeTEN) %in% exclude_minor)]

data_input <- GetAssayData(sce.mergeTEN, assay = "RNA", slot = "data")
cell_levels <- c(
  "Low_neoplastic", "Oligodendrocyte", "High_Neoplastic", "OPC",
  "Macrophage", "Neuron", "Vascular", "Monocyte", "Astrocyte", "DC"
)
present_levels <- intersect(cell_levels, unique(as.character(sce.mergeTEN$cluster)))
meta <- data.frame(
  group = factor(as.character(sce.mergeTEN$cluster), levels = present_levels),
  row.names = rownames(sce.mergeTEN@meta.data)
)

glioma_cellchat <- createCellChat(object = data_input, meta = meta, group.by = "group")
saveRDS(glioma_cellchat, file = "allcellchat_1.rds")

# 2. Infer intercellular communication probabilities and pathway-level networks
glioma_cellchat@DB <- CellChatDB.human
gc()
glioma_cellchat <- subsetData(glioma_cellchat)
glioma_cellchat <- identifyOverExpressedGenes(glioma_cellchat)
glioma_cellchat <- identifyOverExpressedInteractions(glioma_cellchat)
glioma_cellchat <- computeCommunProb(glioma_cellchat, raw.use = TRUE)
glioma_cellchat <- filterCommunication(glioma_cellchat, min.cells = 1)
glioma_cellchat <- computeCommunProbPathway(glioma_cellchat)
glioma_cellchat <- netAnalysis_computeCentrality(glioma_cellchat, slot.name = "netP")
glioma_cellchat <- aggregateNet(glioma_cellchat)
saveRDS(glioma_cellchat, file = "allcellchat_1.rds")

groupSize <- as.numeric(table(glioma_cellchat@idents))

# 3. Global interaction counts and interaction strength circle plots
pdf(file = "Interaction_count_all.pdf", width = 7, height = 7)
netVisual_circle(
  glioma_cellchat@net$count,
  arrow.size = 0.01,
  vertex.weight = groupSize,
  weight.scale = TRUE,
  label.edge = FALSE,
  title.name = "Number of interactions"
)
dev.off()

pdf(file = "Interaction_weights_all.pdf", width = 7, height = 7)
netVisual_circle(
  glioma_cellchat@net$weight,
  arrow.size = 0.01,
  vertex.weight = groupSize,
  weight.scale = TRUE,
  label.edge = FALSE,
  title.name = "Interaction weights/strength"
)
dev.off()

# Outgoing interaction counts and weights from Low_neoplastic (idx 1) vs High_Neoplastic (idx 3)
mat_count <- glioma_cellchat@net$count
mat_weight <- glioma_cellchat@net$weight
low_idx <- which(rownames(mat_count) == "Low_neoplastic")
high_idx <- which(rownames(mat_count) == "High_Neoplastic")

if (length(low_idx) == 1 && length(high_idx) == 1) {
  pdf(file = "Interaction_count_low.pdf", width = 7, height = 7)
  mat2 <- matrix(0, nrow = nrow(mat_count), ncol = ncol(mat_count), dimnames = dimnames(mat_count))
  mat2[low_idx, ] <- mat_count[low_idx, ]
  netVisual_circle(mat2, vertex.weight = groupSize, arrow.size = 0.2, weight.scale = TRUE, edge.weight.max = max(mat_count), title.name = rownames(mat_count)[low_idx])
  dev.off()

  pdf(file = "Interaction_count_high.pdf", width = 7, height = 7)
  mat2 <- matrix(0, nrow = nrow(mat_count), ncol = ncol(mat_count), dimnames = dimnames(mat_count))
  mat2[high_idx, ] <- mat_count[high_idx, ]
  netVisual_circle(mat2, vertex.weight = groupSize, arrow.size = 0.2, weight.scale = TRUE, edge.weight.max = max(mat_count), title.name = rownames(mat_count)[high_idx])
  dev.off()

  pdf(file = "Interaction_weight_low.pdf", width = 7, height = 7)
  mat2 <- matrix(0, nrow = nrow(mat_weight), ncol = ncol(mat_weight), dimnames = dimnames(mat_weight))
  mat2[low_idx, ] <- mat_weight[low_idx, ]
  netVisual_circle(mat2, vertex.weight = groupSize, arrow.size = 0.2, weight.scale = TRUE, edge.weight.max = max(mat_weight), title.name = rownames(mat_weight)[low_idx])
  dev.off()

  pdf(file = "Interaction_weight_high.pdf", width = 7, height = 7)
  mat2 <- matrix(0, nrow = nrow(mat_weight), ncol = ncol(mat_weight), dimnames = dimnames(mat_weight))
  mat2[high_idx, ] <- mat_weight[high_idx, ]
  netVisual_circle(mat2, vertex.weight = groupSize, arrow.size = 0.2, weight.scale = TRUE, edge.weight.max = max(mat_weight), title.name = rownames(mat_weight)[high_idx])
  dev.off()
}

# Export full inferred ligand-receptor communication table
df.net <- subsetCommunication(glioma_cellchat)
write.table(df.net, file = "df.net.txt", sep = "\t", quote = FALSE, row.names = FALSE)

# 4. Visualize the 5 key CuAS-associated signaling pathways
key_pathways <- c("SPP1", "PROS", "ICAM", "CSF", "ANNEXIN")
for (pw in intersect(key_pathways, glioma_cellchat@netP$pathways)) {
  pdf(file = paste0(pw, ".pdf"), width = 7, height = 7)
  netVisual_aggregate(glioma_cellchat, signaling = pw, layout = "circle")
  dev.off()

  pdf(file = paste0(pw, "_signalingRole_heatmap.pdf"), width = 8, height = 2.5)
  netAnalysis_signalingRole_network(glioma_cellchat, signaling = pw, width = 15, height = 2.5, font.size = 10)
  dev.off()
}

# 5. Ligand-receptor bubble plots between neoplastic strata and myeloid cells
myeloid_idx <- which(levels(glioma_cellchat@idents) %in% c("Macrophage", "Monocyte", "DC"))
neoplastic_idx <- which(levels(glioma_cellchat@idents) %in% c("Low_neoplastic", "High_Neoplastic"))

if (length(myeloid_idx) > 0 && length(neoplastic_idx) > 0) {
  pdf(file = "Immune_to_Neoplastic_bubble.pdf", width = 7, height = 15)
  print(netVisual_bubble(glioma_cellchat, sources.use = myeloid_idx, targets.use = neoplastic_idx, remove.isolate = FALSE))
  dev.off()

  pdf(file = "Neoplastic_to_Immune_bubble.pdf", width = 7, height = 25)
  print(netVisual_bubble(glioma_cellchat, sources.use = neoplastic_idx, targets.use = myeloid_idx, remove.isolate = FALSE))
  dev.off()
}

# 6. Incoming and outgoing signaling role summary heatmaps
pdf(file = "incoming_and_outgoing_signaling.pdf", width = 15, height = 10)
ht1 <- netAnalysis_signalingRole_heatmap(glioma_cellchat, pattern = "incoming", height = 20)
ht2 <- netAnalysis_signalingRole_heatmap(glioma_cellchat, pattern = "outgoing", height = 20)
ht3 <- netAnalysis_signalingRole_heatmap(glioma_cellchat, pattern = "all", height = 20)
ComplexHeatmap::draw(ht3 + ht1 + ht2)
dev.off()
