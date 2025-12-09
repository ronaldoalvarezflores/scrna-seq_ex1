# 99_export_tables_to_excel.R
#
# Goal:
# - Read TSV tables produced by previous scripts
# - Export them as Excel files for easier viewing

library(tidyverse)
library(writexl)

# QC tables (before / after filtering)

qc_before <- read_tsv("results/tables/01_qc_stats_before_filtering.tsv")
qc_after  <- read_tsv("results/tables/01_qc_stats_after_filtering.tsv")

write_xlsx(
  list(
    qc_before = qc_before,
    qc_after  = qc_after
  ),
  path = "results/tables/01_qc_stats.xlsx"
)

# Marker tables (all markers and top5 per cluster)

markers_all <- read_tsv("results/tables/02_markers_all_clusters.tsv")
markers_top <- read_tsv("results/tables/02_top5_markers_per_cluster.tsv")

write_xlsx(
  list(
    markers_all = markers_all,
    markers_top5 = markers_top
  ),
  path = "results/tables/02_markers.xlsx"
)

message("Done: exported TSV tables to Excel files.")
