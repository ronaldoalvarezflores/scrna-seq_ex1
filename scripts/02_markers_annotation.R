# 02_markers_annotation.R
#
# Goal:
# - Load processed PBMC3k object
# - Find marker genes for each cluster
# - Inspect top markers per cluster
# - Manually assign cell type labels based on known markers
# - Save marker tables and UMAP with cell type labels


# Load libraries 

library(Seurat)
library(tidyverse)
library(patchwork)
library(plyr)      # for mapvalues()

# Load processed Seurat object 

pbmc <- readRDS("data/processed/pbmc3k_qc_norm_clustered.rds")

print(pbmc)


# Find markers for each cluster

# Ensure that identities are set to Seurat clusters
Idents(pbmc) <- "seurat_clusters"

# This can take some time depending on your machine
markers <- FindAllMarkers(
  pbmc,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

markers_tbl <- as_tibble(markers)

# Save full marker table
write_tsv(
  markers_tbl,
  "results/tables/02_markers_all_clusters.tsv"
)

# Choose the logFC column name depending on Seurat version
logfc_col <- if ("avg_log2FC" %in% colnames(markers_tbl)) {
  "avg_log2FC"
} else {
  "avg_logFC"
}

# Get top 5 markers per cluster
top_markers <- markers_tbl %>%
  group_by(cluster) %>%
  slice_max(order_by = .data[[logfc_col]], n = 5)

write_tsv(
  top_markers,
  "results/tables/02_top5_markers_per_cluster.tsv"
)

print(top_markers)


# Optional: heatmap of top markers

top_genes <- unique(top_markers$gene)

# Avoid plotting an enormous heatmap if there are too many genes
if (length(top_genes) <= 200) {
  p_heatmap <- DoHeatmap(
    pbmc,
    features = top_genes,
    group.by = "seurat_clusters"
  ) + NoLegend()
  
  ggsave(
    filename = "results/figures/02_markers_heatmap.png",
    plot = p_heatmap,
    width = 8,
    height = 6
  )
}


# Manual cell type annotation

# IMPORTANT:
# - The mapping below is based on the Seurat PBMC3k tutorial.
# - You should open the top markers table and adjust labels if necessary.
# - Check known markers for immune cell types:
#   * T cells: CD3D, CD3E, IL7R
#   * CD4 T: IL7R, CCR7
#   * CD8 T: CD8A, CD8B
#   * B cells: MS4A1 (CD20), CD79A
#   * NK cells: NKG7, GNLY
#   * Monocytes: LST1, S100A8, S100A9, LGALS3
#   * Dendritic cells: FCER1A, CST3
#   * Platelets: PPBP, PF4

cluster_ids <- levels(pbmc$seurat_clusters)
print(cluster_ids)

# Example mapping (adjust if your cluster numbers differ)
cluster2celltype <- c(
  "0" = "Naive CD4 T",
  "1" = "Memory CD4 T",
  "2" = "CD14+ Monocytes",
  "3" = "B cells",
  "4" = "CD8 T",
  "5" = "NK cells",
  "6" = "FCGR3A+ Monocytes",
  "7" = "Dendritic cells",
  "8" = "Platelets"
)

# Keep only labels for existing clusters
cluster2celltype <- cluster2celltype[cluster_ids]

pbmc$celltype_manual <- plyr::mapvalues(
  x    = pbmc$seurat_clusters,
  from = names(cluster2celltype),
  to   = unname(cluster2celltype)
)

# UMAP with cell type labels 

p_umap_celltypes <- DimPlot(
  pbmc,
  reduction = "umap",
  group.by = "celltype_manual",
  label = TRUE,
  repel = TRUE,     # use ggrepel to avoid overlapping labels
  label.size = 4    # increase label size
) # + NoLegend()    # uncomment if you want to remove the legend

ggsave(
  filename = "results/figures/02_umap_celltypes.png",
  plot = p_umap_celltypes,
  width = 7,
  height = 5
)


# Save annotated object 

saveRDS(
  pbmc,
  file = "data/processed/pbmc3k_annotated.rds"
)

message("Done: marker detection and manual cell type annotation completed.")