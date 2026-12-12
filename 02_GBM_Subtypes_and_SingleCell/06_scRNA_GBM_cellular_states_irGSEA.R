# =============================================================================
# Script: Single-Cell GBM Cellular State Scoring (MES, AC, OPC, NPC) via irGSEA
# Related Figures: Figure 2, Supplementary Figure 3
# Article: A Cuproptosis Activation Scoring model predicts neoplasm-immunity
#          interactions and personalized treatments in glioma
# Journal: Computers in Biology and Medicine, Vol. 148 (2022), 105924
# DOI:     10.1016/j.compbiomed.2022.105924
# =============================================================================

# setwd("./")  # Set working directory to the folder containing input files

library(Seurat)
library(UCell)
library(irGSEA)
library(S4Vectors)

sce.mergeTEN <- readRDS("sce.mergeTEN.rds")

# Neftel et al. (Cell 2019) GBM cellular state gene signatures
markers <- list()
markers$MES <- c("HILPDA", "ADM", "DDIT3", "NDRG1", "HERPUD1", "DNAJB9", "TRIB3", "AKAP12", "SQSTM1", "ATF3", "NRN1", "SLC2A1", "BNIP3", "INSIG2", "IGFBP3", "PPP1R15A", "PLOD2", "GBE1", "SLC2A3", "FTL", "WARS", "ERO1L", "XPOT", "HSPA5", "GDF15", "EPAS1", "LDHA", "P4HA1", "SERTAD1", "PFKP", "PGK1", "EGLN3", "SLC6A6", "CA9", "BNIP3L", "RPL21", "TRAM1", "UFM1", "ASNS", "GOLT1B", "ANGPTL4", "SLC39A14", "CDKN1A", "HSPA9", "CHI3L1", "ANXA2", "ANXA1", "CD44", "VIM", "MT2A", "C1S", "NAMPT", "EFEMP1", "C1R", "SOD2", "IFITM3", "TIMP1", "SPP1", "A2M", "S100A11", "MT1X", "S100A10", "FN1", "LGALS1", "S100A16", "CLIC1", "MGST1", "RCAN1", "TAGLN2", "NPC2", "SERPING1", "C8orf4", "EMP1", "APOE", "CTSB", "C3", "LGALS3", "MT1E", "EMP3", "SERPINA3", "ACTN1", "PRDX6", "IGFBP7", "SERPINE1", "PLP2", "MGP", "CLIC4", "GFPT2", "GSN", "NNMT", "TUBA1C", "GJA1", "TNFRSF1A", "WWTR1")
markers$AC  <- c("AGT", "ANXA5", "AQP4", "ATP1A2", "ATP1B2", "CLU", "CST3", "EDNRB", "F3", "FABP7", "GATM", "GFAP", "HEY1", "HOPX", "METTL7B", "MLC1", "MT3", "NDRG2", "PLTP", "PMP2", "PMP22", "PON2", "PPAP2B", "PRCP", "PTPRZ1", "RAMP1", "S100B", "SLC1A3", "SPARC", "SPARCL1", "TSPAN7", "TTYH1")
markers$OPC <- c("PLP1", "GPR17", "FIBIN", "LHFPL3", "OLIG1", "PSAT1", "SCRG1", "OMG", "APOD", "SIRT2", "THY1", "PHYHIPL", "SOX2-OT", "NKAIN4", "LPPR1", "VCAN", "DBI", "CNP", "TNS3", "LIMA1", "CA10", "PCDHGC3", "CNTN1", "SCD5", "P2RX7", "CADM2", "FGF12", "TMEM206", "NEU4", "FXYD6", "RNF13", "RTKN", "GPM6B", "LMF1", "ALCAM", "PGRMC1", "HRASLS", "BCAS1", "RAB31", "PLLP", "FABP5", "NLGN3", "SERINC5", "EPB41L2", "GPR37L1")
markers$NPC <- c("DLL3", "DLL1", "HES6", "MARCKSL1", "TCF12", "BEX1", "MAP2", "PTPRS", "NPPA", "BCAN", "MEST", "ASCL1", "BTG2", "NXPH1", "PFN2", "SCG3", "MYT1", "CHD7", "GPR56", "TUBA1A", "PCBP4", "ETV1", "SHD", "TNR", "AMOTL2", "HIP1", "ABAT", "GRIK2", "TSPAN13", "ELMO1", "GLCCI1", "SEZ6L", "LRRN1", "SEZ6", "STMN2", "CD24", "RND3", "HMP19", "TUBB3", "MIAT", "DCX", "NSG1", "ELAVL4", "MLLT11", "DLX6-AS1", "SOX11", "NREP", "FNBP1L", "TAGLN3", "STMN4", "DLX5", "SOX4", "MAP1B", "RBFOX2", "IGFBPL1", "STMN1", "HN1", "TMEM161B-AS1", "DPYSL3", "SEPT3", "PKIA", "ATP1B1", "DYNC1I1", "CD200", "SNAP25", "PAK3", "NDRG4", "KIF5A", "UCHL1", "ENO2", "KIF5C", "DDAH2", "TUBB2A", "LBH", "LOC150568", "TCF4", "GNG3", "NFIB", "DPYSL5", "CRABP1", "DBN1", "NFIX", "CEP170", "BLCAP")

# Score single-cell GBM cellular states (MES, AC, OPC, NPC) via irGSEA
Idents(sce.mergeTEN) <- sce.mergeTEN$RNA_snn_res.2
sce.mergeTEN <- irGSEA.score(
  object = sce.mergeTEN,
  assay = "RNA",
  slot = "data",
  seeds = 123,
  ncores = 1,
  min.cells = 3,
  min.feature = 0,
  msigdb = FALSE,
  custom = TRUE,
  geneset = markers,
  method = c("UCell", "singscore"),
  kcdf = "Gaussian"
)

# Visualize single-cell GBM cellular state density on t-SNE
scatterplot <- irGSEA.density.scatterplot(
  object = sce.mergeTEN,
  method = "singscore",
  show.geneset = c("MES", "AC", "OPC", "NPC"),
  reduction = "tsne"
)
pdf(file = "irGSEA_density_tsne.pdf", width = 10, height = 8)
print(scatterplot)
dev.off()

# Assign each cell to the GBM cellular state with the highest singscore
score_mat <- as.matrix(GetAssayData(sce.mergeTEN, assay = "singscore", slot = "data"))
assigned_states <- rownames(score_mat)[apply(score_mat, 2, which.max)]
state_df <- data.frame(
  Cell = colnames(score_mat),
  Subtype = assigned_states,
  stringsAsFactors = FALSE
)
write.table(state_df, file = "V_attribute_final.txt", sep = "\t", quote = FALSE, row.names = FALSE)
