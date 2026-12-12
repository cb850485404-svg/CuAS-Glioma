# Analysis Code for "A Cuproptosis Activation Scoring model predicts neoplasm-immunity interactions and personalized treatments in glioma"

**Journal:** *Computers in Biology and Medicine*, Volume 148, September 2022, 105924  
**DOI:** [10.1016/j.compbiomed.2022.105924](https://doi.org/10.1016/j.compbiomed.2022.105924)  
**Authors:** Bo Chen, Xiaoxi Zhou, Liting Yang, Hongshu Zhou, Ming Meng, Liyang Zhang\*, Jian Li\*  
**Affiliation:** Department of Neurosurgery, Xiangya Hospital, Central South University, Changsha, Hunan, China

---

## Overview

This repository contains the complete R bioinformatics analysis pipeline used for bulk-tumor and single-cell transcriptomic modeling, glioblastoma (GBM) subtype classification, functional enrichment, pseudotime trajectory and SCENIC transcription factor regulon inference, immune microenvironment characterization, intercellular communication inference, and candidate therapeutic compound prediction in our published glioma cuproptosis study.

> **Data Availability & Public Sources:** All datasets analyzed in this study are publicly accessible:
> - **Bulk RNA-seq & clinical cohorts:** TCGA-GBMLGG ([https://portal.gdc.cancer.gov/](https://portal.gdc.cancer.gov/)), CGGA `mRNAseq_325`, and CGGA `mRNAseq_693` ([http://www.cgga.org.cn](http://www.cgga.org.cn)).
> - **Single-cell RNA-seq dataset:** Darmanis et al., 3,589 cells from 4 human GBM samples (GEO: `GSE84465`). Single-cell GBM cellular state signatures (`AC-like`, `MES-like`, `NPC-like`, `OPC-like`) were adopted from Neftel et al. (*Cell*, 2019).
> - **Gene sets & drug sensitivity databases:** Cuproptosis-related candidate genes (49 unique genes merged from Tsvetkov et al., *Science* 2022 and MSigDB v7.0 `GOBP_CELLULAR_COPPER_ION_HOMEOSTASIS` / `GOBP_CELLULAR_RESPONSE_TO_COPPER_ION`, of which 42 genes are shared across all three bulk expression platforms), MSigDB pathway collections (v7.0 `c2.cp.kegg` / `c5.all` and v7.5.1 mitochondrial/copper GMTs), CCLE RNA-seq TPM (`20180929`), CTRP v2.0, and DepMap PRISM Repurposing Secondary Screen (`19Q4`).

---

## Directory Structure & Mapping to Manuscript Figures

| Folder | Scripts Included | Corresponding Manuscript Figures |
| :--- | :--- | :--- |
| `01_CuAS_Model_Construction/` | `01` LASSO Cox regression & coefficient barplot; `02` Univariate Cox regression & forest plot (12 prognostic genes); `03` PCA dimension reduction, `CuAS` calculation, & 80th-percentile stratification; `04` Clinical & gene expression heatmap; `05` Kaplan-Meier survival analysis; `06` Time-dependent ROC analysis; `07` Random Forest (Weka v3.8.4) contingency matrix & Fisher's exact test | **Figure 1**, **Supplementary Figures 1-2** |
| `02_GBM_Subtypes_and_SingleCell/` | `01` Bulk GBM subtype ssGSEA (`CL`/`MES`/`PN`); `02` Bulk `CuAS` violin/boxplot across GBM subtypes; `03` Clinical trait proportion barplots; `04` `GSE84465` Seurat/Harmony integration, SingleR annotation, DoubletFinder, & t-SNE/marker plots; `05` Single-cell `CuAS` PCA calculation; `06` Single-cell GBM cellular state scoring (`irGSEA`); `07` Cellular state proportions by `CuAS` | **Figure 2**, **Supplementary Figure 3** |
| `03_Functional_Enrichment/` | `01` Bulk DEG screening (`limma::avereps` + Wilcoxon FDR); `02` Gene Symbol to Entrez ID conversion; `03` Bulk GO enrichment; `04-05` Bulk GSEA & curve visualization; `06-07` Bulk GO/KEGG GSVA scoring & heatmaps; `08` Spearman correlation with mitochondria/copper pathways; `09-11` Single-cell GO (`GOplot` circle/chord/lollipop), KEGG, & GSEA | **Figure 3**, **Supplementary Figures 4, 7** |
| `04_Pseudotime_and_SCENIC/` | `01-02` Monocle2 pseudotime trajectories, dynamic heatmaps, & cluster GO enrichment (`CuAS` strata & GBM cellular states); `03` SCENIC transcription factor regulon inference on the 100 extreme-`CuAS` neoplastic cells (top 50 High + bottom 50 Low; 20 differential TFs) | **Figure 2**, **Supplementary Figure 3** |
| `05_Tumor_Immune_Microenvironment/` | `01-02` xCell 64-cell infiltration estimation & heatmap; `03-04` ESTIMATE purity/stromal/immune scoring & correlation/boxplots; `05-06` MCP-counter 10-lineage estimation & boxplots; `07` PD-L1 (`CD274`) expression comparison; `08` Six pan-cancer immune subtype proportions | **Figure 4**, **Supplementary Figures 5-6** |
| `06_CellChat_Intercellular_Communication/` | `01` CellChat intercellular signaling network & ligand-receptor communication analysis between High-/Low-`CuAS` neoplastic cells and myeloid immunocytes (`SPP1`, `PROS`, `ICAM`, `CSF`, `ANNEXIN`) | **Figure 5** |
| `07_Drug_Sensitivity_Prediction/` | `01` FPKM-to-TPM matrix conversion; `02` Ridge-regression drug sensitivity (AUC) prediction and candidate screening (`log2FC > 0.08`, Spearman `r < -0.30`) across CTRP v2.0 (6 drugs) and PRISM 19Q4 (7 drugs) | **Figure 6** |

---

## CuAS Model Summary

1. **Feature Selection:** Starting from the shared cuproptosis-related expression profile in the TCGA training cohort, LASSO-penalized Cox regression (`01_LASSO_regression.R`, `set.seed(123)`) selected 15 genes with non-zero coefficients at `lambda.min`, followed by univariate Cox regression (`02_Univariate_Cox_regression.R`, `P < 0.05`) yielding 12 prognostic cuproptosis-related genes:
   - **Risk genes (`HR > 1`, 9 genes):** `AOC1`, `ARF1`, `COX19`, `FDX1`, `MAP1LC3A`, `MT1H`, `MT1M`, `NFE2L2`, `SLC31A1`
   - **Protective genes (`HR < 1`, 3 genes):** `ATP7B`, `CYP1A1`, `LIAS`
2. **CuAS Formula & Stratification (`03_PCA_and_CuAS_calculation.R` & `05_scRNA_CuAS_PCA_scoring.R`):**
   $$\text{CuAS} = \sum_{g \in \text{HR}>1} \text{Expr}_g \times (\text{PC1} + \text{PC2}) - \sum_{g \in \text{HR}<1} \text{Expr}_g \times (\text{PC1} + \text{PC2})$$
   where `PC1` and `PC2` are the first two sample principal component coordinates derived from `prcomp(..., scale. = TRUE)` across the cuproptosis-related gene set (with eigenvector sign anchored positively to net risk-gene expression). Samples/neoplastic cells at or above the **80th percentile** of `CuAS` are classified into the `High` CuAS group, and those below into the `Low` CuAS group.
3. **External Grouping Validation:** Random Forest validation (`ntree = 100`, 10-fold CV in TCGA and external prediction on CGGA325 and CGGA693) was executed in **Weka v3.8.4**, and contingency tables were evaluated via two-sided Fisher's exact tests (`07_ML_validation_confusion_matrix.R`).

---

## Software Environment & Key Dependencies

Analyses were conducted in **R (v4.1.2)** and **Weka (v3.8.4)**. Key R/Bioconductor packages include:
- **Modeling & Survival:** `glmnet`, `survival`, `survminer`, `timeROC`, `pheatmap`, `ggplot2`, `ggpubr`, `ggsci`, `reshape2`
- **Single-Cell & Regulatory Networks:** `Seurat` (v4.0.5), `harmony`, `SingleR`, `celldex`, `DoubletFinder`, `UCell`, `irGSEA`, `monocle` (v2), `SCENIC`, `RcisTarget`, `AUCell`, `GENIE3`, `singleseqgset`, `CellChat`, `ComplexHeatmap`, `circlize`
- **Enrichment & Microenvironment:** `limma`, `clusterProfiler`, `org.Hs.eg.db`, `enrichplot`, `GOplot`, `GSVA`, `GSEABase`, `msigdbr`, `xCell`, `MCPcounter`, `estimate`
- **Drug Sensitivity Prediction:** `tidyverse`, `impute`, `pRRophetic`, `SimDesign`, `cowplot`, `forcats`

## Usage Notes

1. Download the public datasets listed above and place the formatted input tables (tab-delimited `.txt` / `.csv` matrices as documented in the header comments of each script) into the working directory of the corresponding module.
2. Set your R working directory (`setwd(...)`) to the module folder containing your local input files before running each script sequentially (`01_...`, `02_...`, etc.).
3. For inquiries regarding intermediate processed matrices or code details, please contact the corresponding authors: Liyang Zhang (`zhangliyang@csu.edu.cn`) or Jian Li (`lj.nrsg@csu.edu.cn`).
