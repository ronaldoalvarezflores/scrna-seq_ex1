# 01_data_qc_clustering.R

# Goal:
# - Download/load PBMC3k dataset
# - Perform basic QC and filtering
# - Normalize data and find variable features
# - Run PCA, neighbors, clustering and UMAP
# - Save QC plots and Seurat object for next steps


# Load libraries 

library(Seurat)
library(SeuratData)
library(tidyverse)
library(patchwork)

# Create folders if they do not exist 

dir.create("data", showWarnings = FALSE)
dir.create("data/raw", showWarnings = FALSE)
dir.create("data/processed", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)
dir.create("results/figures", showWarnings = FALSE)
dir.create("results/tables", showWarnings = FALSE)

# Ensure PBMC3k dataset is installed 

installed_ds <- tryCatch(
  SeuratData::InstalledData(),
  error = function(e) NULL
)

if (is.null(installed_ds) || !"pbmc3k" %in% installed_ds$Dataset) {
  SeuratData::InstallData("pbmc3k")
}

# Load PBMC3k Seurat object 

pbmc3k <- SeuratData::LoadData("pbmc3k")
pbmc3k <- UpdateSeuratObject(pbmc3k)

print(pbmc3k)

# Save a raw copy 

saveRDS(pbmc3k, file = "data/raw/pbmc3k_raw.rds")


# QC metrics 

# Calculate percent of mitochondrial genes per cell
pbmc3k[["percent.mt"]] <- PercentageFeatureSet(pbmc3k, pattern = "^MT-")

# Violin plots for QC metrics (before filtering)
vln_qc_before <- VlnPlot(
  pbmc3k,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  ncol = 3,
  pt.size = 0.1
)

ggsave(
  filename = "results/figures/01_qc_violin_before_filtering.png",
  plot = vln_qc_before,
  width = 9,
  height = 4
)

# You can also inspect basic stats
qc_stats_before <- pbmc3k@meta.data %>%
  as_tibble(rownames = "cell_id") %>%
  select(cell_id, nFeature_RNA, nCount_RNA, percent.mt)

write_tsv(
  qc_stats_before,
  "results/tables/01_qc_stats_before_filtering.tsv"
)

# Filtering cells 
# Typical thresholds for PBMC 3k (can be tuned):
# - Keep cells with 200 < nFeature_RNA < 2500
# - Keep cells with percent.mt < 5

pbmc3k_filtered <- subset(
  pbmc3k,
  subset = nFeature_RNA > 200 &
    nFeature_RNA < 2500 &
    percent.mt < 5
)

# QC violin plots after filtering
vln_qc_after <- VlnPlot(
  pbmc3k_filtered,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  ncol = 3,
  pt.size = 0.1
)

ggsave(
  filename = "results/figures/01_qc_violin_after_filtering.png",
  plot = vln_qc_after,
  width = 9,
  height = 4
)

# Save filtered QC stats
qc_stats_after <- pbmc3k_filtered@meta.data %>%
  as_tibble(rownames = "cell_id") %>%
  select(cell_id, nFeature_RNA, nCount_RNA, percent.mt)

write_tsv(
  qc_stats_after,
  "results/tables/01_qc_stats_after_filtering.tsv"
)

# Normalization and variable features 

pbmc3k_filtered <- NormalizeData(pbmc3k_filtered)

pbmc3k_filtered <- FindVariableFeatures(
  pbmc3k_filtered,
  selection.method = "vst",
  nfeatures = 2000
)

# Optionally, inspect the top 10 variable genes
top10_var <- head(VariableFeatures(pbmc3k_filtered), 10)
print(top10_var)

# Plot variable features (optional)
plot1 <- VariableFeaturePlot(pbmc3k_filtered)
plot2 <- LabelPoints(
  plot = plot1,
  points = top10_var,
  repel = TRUE
)

ggsave(
  filename = "results/figures/01_variable_features.png",
  plot = plot1 + plot2,
  width = 8,
  height = 4
)

# Scaling 

pbmc3k_filtered <- ScaleData(
  pbmc3k_filtered,
  features = VariableFeatures(pbmc3k_filtered)
)

# PCA 

pbmc3k_filtered <- RunPCA(
  pbmc3k_filtered,
  features = VariableFeatures(pbmc3k_filtered)
)

# PCA diagnostic plots
png("results/figures/01_pca_elbow.png", width = 800, height = 600)
ElbowPlot(pbmc3k_filtered)
dev.off()

p_pca <- DimPlot(pbmc3k_filtered, reduction = "pca")
ggsave(
  filename = "results/figures/01_pca_cells.png",
  plot = p_pca,
  width = 6,
  height = 5
)

# Neighbors, clustering and UMAP 
set.seed(1234)

# Use the first 10 PCs as a starting point (you can adjust later if needed)
pbmc3k_filtered <- FindNeighbors(pbmc3k_filtered, dims = 1:10)
pbmc3k_filtered <- FindClusters(pbmc3k_filtered, resolution = 0.5)

pbmc3k_filtered <- RunUMAP(pbmc3k_filtered, dims = 1:10)

# UMAP colored by Seurat clusters
p_umap_clusters <- DimPlot(
  pbmc3k_filtered,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE
)

ggsave(
  filename = "results/figures/01_umap_clusters.png",
  plot = p_umap_clusters,
  width = 6,
  height = 5
)

# Save processed object 

saveRDS(
  pbmc3k_filtered,
  file = "data/processed/pbmc3k_qc_norm_clustered.rds"
)

message("Done: QC, normalization, PCA, clustering and UMAP completed.")
