---
editor_options: 
  markdown: 
    wrap: 72
---

# PBMC3k scRNA-seq (Seurat + Random Forest)

Small project to practice single-cell RNA-seq quality control,
clustering,\
manual cell type annotation and a simple machine-learning classifier in
R\
using the Seurat **PBMC3k** dataset.

## Data source

The data come from the `SeuratData` package (**`pbmc3k`** dataset),
which contains 10x Genomics scRNA-seq counts for \~3k peripheral blood
mononuclear cells (PBMC) from a healthy human donor.

In this project the dataset is:

-   loaded via `SeuratData::LoadData("pbmc3k")`
-   stored as a Seurat object
-   processed through a basic analysis pipeline (QC → clustering →
    annotation → ML).

------------------------------------------------------------------------

## Repository structure

### Data

-   `data/raw/pbmc3k_raw.rds`\
    Original Seurat object as loaded from `SeuratData` (no filtering).

-   `data/processed/pbmc3k_qc_norm_clustered.rds`\
    Processed object after QC filtering, normalization, PCA, graph-based
    clustering\
    and UMAP embedding.

-   `data/processed/pbmc3k_annotated.rds`\
    Same object with a manual cell type annotation stored in
    `celltype_manual`.

-   `data/processed/rf_celltype_model.rds`\
    Random forest model trained to predict cell types from PCA
    embeddings.

Optionally (if `scripts/99_export_tables_to_excel.R` is used):

-   `results/tables/01_qc_stats.xlsx`\
    QC tables before/after filtering as an Excel workbook.

-   `results/tables/02_markers.xlsx`\
    Marker gene tables (all markers + top 5 per cluster) as an Excel
    workbook.

### Scripts

-   `scripts/01_data_qc_clustering.R` – **QC, filtering, normalization,
    PCA, clustering and UMAP**
    -   Load PBMC3k from `SeuratData` and save a raw copy to
        `data/raw/`.
    -   Compute QC metrics per cell:
        -   number of detected genes (`nFeature_RNA`)
        -   total counts (`nCount_RNA`)
        -   mitochondrial percentage (`percent.mt`)
    -   Apply QC filters:
        -   `200 < nFeature_RNA < 2500`
        -   `percent.mt < 5`
    -   Normalize data, select 2,000 variable features, scale and run
        PCA.
    -   Build a nearest-neighbour graph on the first 10 PCs and perform
        clustering (`FindNeighbors`, `FindClusters`, resolution = 0.5).
    -   Run UMAP on the first 10 PCs.
    -   Save:
        -   filtered and processed object →
            `data/processed/pbmc3k_qc_norm_clustered.rds`
        -   QC violin plots:
            -   `results/figures/01_qc_violin_before_filtering.png`
            -   `results/figures/01_qc_violin_after_filtering.png`
        -   QC tables:
            -   `results/tables/01_qc_stats_before_filtering.tsv`
            -   `results/tables/01_qc_stats_after_filtering.tsv`
        -   variable feature plot:
            -   `results/figures/01_variable_features.png`
        -   PCA diagnostics:
            -   `results/figures/01_pca_elbow.png`
            -   `results/figures/01_pca_cells.png`
        -   UMAP by cluster:
            -   `results/figures/01_umap_clusters.png`
-   `scripts/02_markers_annotation.R` – **marker genes and manual cell
    type annotation**
    -   Load `pbmc3k_qc_norm_clustered.rds`.
    -   Run `FindAllMarkers()` to detect marker genes for each Seurat
        cluster.
    -   Save:
        -   all markers → `results/tables/02_markers_all_clusters.tsv`
        -   top 5 markers per cluster →
            `results/tables/02_top5_markers_per_cluster.tsv`
    -   Optional heatmap of top markers:
        -   `results/figures/02_markers_heatmap.png`
    -   Use canonical immune markers to manually assign cluster labels
        (Naive CD4 T, Memory CD4 T, CD8 T, B cells, NK cells, monocytes,
        dendritic cells, platelets).
    -   Save UMAP coloured by annotated cell type:
        -   `results/figures/02_umap_celltypes.png`
    -   Save annotated object:
        -   `data/processed/pbmc3k_annotated.rds`
-   `scripts/03_ml_celltype_classifier.R` – **random forest classifier
    on PCA embeddings**
    -   Load `pbmc3k_annotated.rds`.
    -   Extract PCA embeddings (PC1–PC10) as features.
    -   Split cells into train (70%) and test (30%) sets.
    -   Train a random forest model to predict `celltype_manual`.
    -   Evaluate on the test set and save:
        -   confusion matrix →
            `results/tables/03_ml_rf_confusion_matrix.txt`
        -   per-cell predictions (PCs, true label, predicted label) →\
            `results/tables/03_ml_rf_predictions.tsv`
        -   variable importance for each PC →\
            `results/tables/03_ml_rf_variable_importance.tsv`
    -   Add predicted labels to Seurat metadata and plot:
        -   UMAP with true vs predicted cell types on test cells →\
            `results/figures/03_umap_true_vs_rf_pred.png`
    -   Save model object:
        -   `data/processed/rf_celltype_model.rds`
-   `scripts/04_summary_and_stats.R` – **summary tables and plots**
    -   Summarise cell type composition across all cells.
    -   Summarise random forest performance per cell type (test set).
    -   Save:
        -   cell type composition table →
            `results/tables/04_celltype_composition.tsv`
        -   RF performance by cell type →
            `results/tables/04_rf_performance_by_celltype.tsv`
        -   barplot of cell type composition →\
            `results/figures/04_celltype_composition.png`
        -   barplot of RF accuracy by cell type →\
            `results/figures/04_rf_accuracy_by_celltype.png`
-   `scripts/99_export_tables_to_excel.R` – **optional Excel export**
    -   Read selected TSV tables (QC, markers).
    -   Export them as `.xlsx` workbooks using `writexl`.

------------------------------------------------------------------------

## Quality control

### QC metrics and filtering

For each cell we computed:

-   `nFeature_RNA` – number of detected genes
-   `nCount_RNA` – total UMI counts
-   `percent.mt` – fraction of reads mapping to mitochondrial genes

We then applied standard PBMC3k filters:

-   `200 < nFeature_RNA < 2500`
-   `percent.mt < 5`

Starting from **2,700** cells, **2,638** high-quality cells were
retained after QC.

QC plots:

-   `results/figures/01_qc_violin_before_filtering.png`
-   `results/figures/01_qc_violin_after_filtering.png`

QC tables:

-   `results/tables/01_qc_stats_before_filtering.tsv`
-   `results/tables/01_qc_stats_after_filtering.tsv`

### PCA, clustering and UMAP

After filtering:

-   Log-normalization (`NormalizeData`)
-   2,000 variable genes selected with the `vst` method
-   Data scaled and PCA run on variable features
-   Nearest-neighbour graph and clustering (`FindNeighbors`,
    `FindClusters`) using the first 10 PCs and resolution **0.5**
-   UMAP computed on the same 10 PCs

This resulted in **9 clusters** (`seurat_clusters` 0–8).

Key plots:

-   PCA elbow plot → `results/figures/01_pca_elbow.png`
-   PCA embedding (cells coloured by cluster) →
    `results/figures/01_pca_cells.png`
-   UMAP coloured by Seurat cluster →
    `results/figures/01_umap_clusters.png`

------------------------------------------------------------------------

## Marker genes and cell type annotation

Marker genes were identified with:

-   `FindAllMarkers(pbmc, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)`

The full marker list and the top 5 markers per cluster are stored in:

-   `results/tables/02_markers_all_clusters.tsv`
-   `results/tables/02_top5_markers_per_cluster.tsv`

A heatmap of top markers (if generated) is saved as:

-   `results/figures/02_markers_heatmap.png`

Clusters were annotated into major PBMC populations using known markers:

-   Naive / Memory CD4 T cells – **IL7R, CCR7, S100A4**
-   CD8 T cells – **CD8A, CD8B**
-   B cells – **MS4A1, CD79A**
-   NK cells – **NKG7, GNLY**
-   CD14+ monocytes – **LST1, S100A8, S100A9**
-   FCGR3A+ monocytes – **FCGR3A, MS4A7**
-   Dendritic cells – **FCER1A, CST3**
-   Platelets – **PPBP, PF4**

Final cell type composition (2,638 cells):

-   **Naive CD4 T** – 684 cells (25.9%)
-   **Memory CD4 T** – 481 cells (18.2%)
-   **CD14+ Monocytes** – 476 cells (18.0%)
-   **B cells** – 344 cells (13.0%)
-   **CD8 T** – 291 cells (11.0%)
-   **NK cells** – 162 cells (6.1%)
-   **FCGR3A+ Monocytes** – 155 cells (5.9%)
-   **Dendritic cells** – 32 cells (1.2%)
-   **Platelets** – 13 cells (0.5%)

UMAP with manual cell type labels:

-   `results/figures/02_umap_celltypes.png`

------------------------------------------------------------------------

## Random forest classifier (PC1–PC10)

To connect the unsupervised clustering with a simple supervised model,
we trained a **random forest classifier** to predict the manual cell
type (`celltype_manual`) using the first 10 PCs as features.

-   Features: PC1–PC10 from the PCA embedding
-   Label: `celltype_manual`
-   Train/test split: 70% / 30%

On the held-out test set (**787 cells**), the model achieved:

-   **Overall accuracy**: **0.964** (96.4%)

Per-cell-type test accuracy:

-   **B cells** – 1.000 (103/103)
-   **Platelets** – 1.000 (3/3)
-   **Memory CD4 T** – 0.993 (143/144)
-   **Naive CD4 T** – 0.980 (201/205)
-   **NK cells** – 0.958 (46/48)
-   **FCGR3A+ Monocytes** – 0.957 (44/46)
-   **CD8 T** – 0.943 (82/87)
-   **CD14+ Monocytes** – 0.915 (130/142)
-   **Dendritic cells** – 0.778 (7/9)

The full confusion matrix is available in:

-   `results/tables/03_ml_rf_confusion_matrix.txt`

Additional outputs:

-   Test-set predictions → `results/tables/03_ml_rf_predictions.tsv`
-   Variable importance for PCs →
    `results/tables/03_ml_rf_variable_importance.tsv`
-   UMAP with true vs RF-predicted labels (test cells only) →\
    `results/figures/03_umap_true_vs_rf_pred.png`
-   Accuracy by cell type (barplot) →
    `results/figures/04_rf_accuracy_by_celltype.png`

------------------------------------------------------------------------

## Summary

-   This repository implements a complete Seurat workflow on the PBMC3k
    dataset: QC, filtering, normalization, PCA, clustering and
    marker-based annotation of major PBMC populations.
-   A simple random forest classifier trained on PCA embeddings achieves
    high accuracy (\~96% overall) when predicting the manual cell type,
    with slightly lower performance on rare dendritic cells.
-   The project serves as a compact, fully scripted example of how to
    combine a standard scRNA-seq analysis with a basic supervised
    machine-learning model for cell type prediction.

------------------------------------------------------------------------

## How to run

-   Open the project in RStudio (`scrna-seq_ex1.Rproj`).

-   Make sure the following packages are installed:\
    `Seurat`, `SeuratData`, `tidyverse`, `patchwork`, `plyr`, `caret`,\
    `randomForest`, `pROC`, `writexl`, `remotes`.

To install them (including `SeuratData` from GitHub), run in R:

`install.packages(c( "Seurat", "tidyverse", "patchwork", "plyr", "caret", "randomForest", "pROC", "writexl", "remotes" ))`

`remotes::install_github("satijalab/seurat-data")`

-   Run

`scripts/01_data_qc_clustering.R` – load PBMC3k, QC, filtering,
normalization, PCA, clustering and UMAP.

`scripts/02_markers_annotation.R` – marker detection, manual cell type
annotation and UMAP by cell type.

`scripts/03_ml_celltype_classifier.R` – train/evaluate random forest on
PC1–PC10 and generate true vs predicted UMAP.

`scripts/04_summary_and_stats.R` – summary tables and barplots for cell
type composition and RF accuracy.

(optional) `scripts/99_export_tables_to_excel.R` – export selected TSV
tables to Excel workbooks.
