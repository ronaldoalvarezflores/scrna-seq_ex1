# 03_ml_celltype_classifier.R
#
# Goal:
# - Load annotated PBMC3k object
# - Use PCA embeddings as features
# - Train a random forest classifier to predict cell types
# - Evaluate performance (confusion matrix)
# - Save predictions, feature importance and UMAP plots

# Load libraries

library(Seurat)
library(tidyverse)
library(caret)
library(randomForest)
library(patchwork)

# Load annotated Seurat object

pbmc <- readRDS("data/processed/pbmc3k_annotated.rds")

print(pbmc)

# Build feature matrix from PCA embeddings

# Extract PCA embeddings (cells x PCs)
pca_emb <- Embeddings(pbmc, reduction = "pca")

# Use first 10 PCs as features (you can change this number)
pc_df <- as.data.frame(pca_emb[, 1:10])

# Add cell type labels
pc_df$celltype <- pbmc$celltype_manual[rownames(pc_df)]

# Remove cells with missing labels (if any)
pc_df <- pc_df %>%
  filter(!is.na(celltype))

pc_df$celltype <- droplevels(pc_df$celltype)

# Train / test split

set.seed(1234)

train_idx <- caret::createDataPartition(
  y = pc_df$celltype,
  p = 0.7,
  list = FALSE
)

train_df <- pc_df[train_idx, ]
test_df  <- pc_df[-train_idx, ]

# Random forest classifier

# celltype is the response, PC1–PC10 are predictors
rf_model <- randomForest(
  celltype ~ .,
  data = train_df,
  importance = TRUE
)

print(rf_model)

# Predictions and evaluation

test_df$pred <- predict(
  rf_model,
  newdata = test_df,
  type = "class"
)

# Confusion matrix
cm <- caret::confusionMatrix(
  data = test_df$pred,
  reference = test_df$celltype
)

print(cm)

# Save confusion matrix as text file
capture.output(
  cm,
  file = "results/tables/03_ml_rf_confusion_matrix.txt"
)

# Save predictions table
predictions_tbl <- test_df %>%
  as_tibble(rownames = "cell_id")

write_tsv(
  predictions_tbl,
  "results/tables/03_ml_rf_predictions.tsv"
)

# Variable importance

imp <- randomForest::importance(rf_model)
imp_df <- as_tibble(imp, rownames = "PC")

write_tsv(
  imp_df,
  "results/tables/03_ml_rf_variable_importance.tsv"
)

# Add RF predictions to Seurat metadata

# Create a character vector with NA for all cells
rf_pred_vec <- rep(NA_character_, ncol(pbmc))
names(rf_pred_vec) <- colnames(pbmc)

# Fill predictions for test cells
rf_pred_vec[rownames(test_df)] <- as.character(test_df$pred)

# Build metadata data.frame and add it to Seurat object
meta_df <- data.frame(
  celltype_rf_pred = rf_pred_vec,
  row.names = names(rf_pred_vec)
)

pbmc <- AddMetaData(
  object   = pbmc,
  metadata = meta_df
)

# Convert to factor with same levels as true labels
pbmc$celltype_rf_pred <- factor(
  pbmc$celltype_rf_pred,
  levels = levels(pbmc$celltype_manual)
)

# UMAP: true vs predicted cell types (only test cells)

# Vector with test cell IDs
test_cells <- rownames(test_df)

# UMAP with true labels (test set only)
p_true <- DimPlot(
  pbmc,
  reduction = "umap",
  group.by = "celltype_manual",
  cells = test_cells,
  label = TRUE,
  repel = TRUE
) + ggtitle("True cell types (test set)")

# UMAP with RF predicted labels (test set only)
p_pred <- DimPlot(
  pbmc,
  reduction = "umap",
  group.by = "celltype_rf_pred",
  cells = test_cells,
  label = TRUE,
  repel = TRUE
) + ggtitle("RF predicted cell types (test set)")

p_combined <- p_true + p_pred

ggsave(
  filename = "results/figures/03_umap_true_vs_rf_pred.png",
  plot = p_combined,
  width = 12,
  height = 5
)

# Save model object

saveRDS(
  rf_model,
  file = "data/processed/rf_celltype_model.rds"
)

message("Done: random forest training, evaluation and plots completed.")
