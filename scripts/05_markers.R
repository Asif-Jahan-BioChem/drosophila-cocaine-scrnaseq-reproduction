# 05_markers.R : marker genes for each cluster

## Part A: load
source("config/config.R")
library(Seurat)
library(dplyr)
set.seed(cfg$seed)
obj <- readRDS(file.path(cfg$obj_dir, "04_clustered.rds"))
DefaultAssay(obj) <- "RNA"
obj <- JoinLayers(obj)
gc()

## Part B: find markers
markers <- FindAllMarkers(obj, only.pos = TRUE,
                          min.pct = cfg$markers$min_pct,
                          logfc.threshold = cfg$markers$logfc)
markers <- filter(markers, p_val_adj < cfg$markers$p_adj)
write.csv(markers, file.path(cfg$tab_dir, "05_markers_all.csv"),
          row.names = FALSE)

## Part C: top 8 per cluster
top <- markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 8) %>%
  summarise(genes = paste(gene, collapse = ", "))
print(as.data.frame(top), right = FALSE)
write.csv(top, file.path(cfg$tab_dir, "05_markers_top8.csv"),
          row.names = FALSE)

## Part D: dot plot of known markers
library(ggplot2)
known <- c("elav", "nSyb", "repo", "VAChT", "VGlut1", "Gad1", "ple", "DAT",
           "SerT", "ey", "prt", "alrm", "Gat", "Eaat1", "ninaC", "trp", "Pdh")
p <- DotPlot(obj, features = intersect(known, rownames(obj))) +
  RotatedAxis()
ggsave(file.path(cfg$fig_dir, "05_dotplot_known.png"), p,
       width = 10, height = 9, dpi = 150)
p
