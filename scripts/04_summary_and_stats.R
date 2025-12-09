# 04_summary_and_stats.R
#
# Goal:
# - Summarize cell type composition in the annotated PBMC object
# - Summarize random forest performance by cell type
# - Save tables and barplots

# Load libraries

library(Seurat)
library(tidyverse)   # for readr + ggplot2

# Load annotated Seurat object

pbmc <- readRDS("data/processed/pbmc3k_annotated.rds")

meta_df <- pbmc@meta.data

# Decide which column to use as cell type
if ("celltype_manual" %in% colnames(meta_df)) {
  celltypes <- meta_df$celltype_manual
} else if ("seurat_clusters" %in% colnames(meta_df)) {
  celltypes <- meta_df$seurat_clusters
} else {
  stop("No 'celltype_manual' or 'seurat_clusters' column found in metadata.")
}

# Convert to factor and build a summary table (base R)

celltypes <- factor(celltypes)
tab <- as.data.frame(table(celltype = celltypes))

colnames(tab) <- c("celltype", "n")
tab <- tab[order(tab$n, decreasing = TRUE), ]
tab$freq <- tab$n / sum(tab$n)
tab$perc <- 100 * tab$freq

# Save cell type composition as TSV

readr::write_tsv(
  tab,
  "results/tables/04_celltype_composition.tsv"
)

# Barplot of cell type composition

p_comp <- ggplot(tab, aes(x = celltype, y = n)) +
  geom_col() +
  coord_flip() +
  xlab("Cell type") +
  ylab("Number of cells") +
  ggtitle("Cell type composition (all cells)") +
  theme_bw()

ggsave(
  filename = "results/figures/04_celltype_composition.png",
  plot = p_comp,
  width = 7,
  height = 5
)

# Random forest performance by cell type (test set)

# Load predictions from script 03

predictions <- readr::read_tsv("results/tables/03_ml_rf_predictions.tsv")

# Ensure celltype and pred are factors with the same levels

predictions$celltype <- factor(predictions$celltype)
predictions$pred <- factor(predictions$pred, levels = levels(predictions$celltype))

types <- levels(predictions$celltype)

# Build performance table using base R

perf_list <- lapply(types, function(ct) {
  idx <- predictions$celltype == ct
  n_cells <- sum(idx)
  n_correct <- sum(predictions$pred[idx] == ct)
  accuracy <- if (n_cells > 0) n_correct / n_cells else NA_real_
  data.frame(
    celltype = ct,
    n_cells = n_cells,
    n_correct = n_correct,
    accuracy = accuracy,
    stringsAsFactors = FALSE
  )
})

rf_perf_by_type <- do.call(rbind, perf_list)
rf_perf_by_type <- rf_perf_by_type[order(rf_perf_by_type$accuracy, decreasing = TRUE), ]

# Save performance table

readr::write_tsv(
  rf_perf_by_type,
  "results/tables/04_rf_performance_by_celltype.tsv"
)

# Barplot of accuracy by cell type

p_acc <- ggplot(rf_perf_by_type, aes(x = celltype, y = accuracy)) +
  geom_col() +
  coord_flip() +
  ylim(0, 1) +
  xlab("Cell type") +
  ylab("Accuracy (test set)") +
  ggtitle("Random forest accuracy by cell type") +
  theme_bw()

ggsave(
  filename = "results/figures/04_rf_accuracy_by_celltype.png",
  plot = p_acc,
  width = 7,
  height = 5
)

message("Done: summary tables and plots saved.")
