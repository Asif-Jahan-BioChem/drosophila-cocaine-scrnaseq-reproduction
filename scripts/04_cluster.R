# 04_cluster.R : clustering at resolution 0.8

## Part A: load
source("config/config.R")
library(Seurat)
library(ggplot2)
set.seed(cfg$seed)
obj <- readRDS(file.path(cfg$obj_dir, "03_pca.rds"))

## Part B: cluster
obj <- FindNeighbors(obj, reduction = "pca", dims = 1:cfg$n_pcs)
obj <- FindClusters(obj, resolution = cfg$cluster$resolution,
                    random.seed = cfg$seed)
length(levels(Idents(obj)))
table(Idents(obj))

## Part C: plot
p <- DimPlot(obj, reduction = "umap", label = TRUE, repel = TRUE) + NoLegend()
ggsave(file.path(cfg$fig_dir, "04_umap_clusters.png"), p,
       width = 9, height = 7, dpi = 150)
p

## Part D: save
saveRDS(obj, file.path(cfg$obj_dir, "04_clustered.rds"))
