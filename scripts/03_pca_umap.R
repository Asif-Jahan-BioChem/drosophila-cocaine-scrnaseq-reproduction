# 03_pca_umap.R : PCA and elbow plot

## Part A: load
source("config/config.R")
library(Seurat)
library(ggplot2)
set.seed(cfg$seed)
obj <- readRDS(file.path(cfg$obj_dir, "02_sct.rds"))

## Part B: PCA
obj <- RunPCA(obj, npcs = 50, verbose = FALSE)
p <- ElbowPlot(obj, ndims = 50)
ggsave(file.path(cfg$fig_dir, "03_elbow.png"), p,
       width = 8, height = 5, dpi = 150)
p

## Part C: do samples separate on the first two PCs?
DimPlot(obj, reduction = "pca", group.by = "sample")

## Part D: save
saveRDS(obj, file.path(cfg$obj_dir, "03_pca.rds"))


## Part E: UMAP
source("config/config.R")   # reload n_pcs
obj <- RunUMAP(obj, reduction = "pca", dims = 1:cfg$n_pcs,
               seed.use = cfg$seed)
p <- DimPlot(obj, reduction = "umap", group.by = "sample")
ggsave(file.path(cfg$fig_dir, "03_umap_by_sample.png"), p,
       width = 9, height = 6, dpi = 150)
p
p2 <- DimPlot(obj, reduction = "umap", split.by = "sample", ncol = 4) +
  NoLegend()
ggsave(file.path(cfg$fig_dir, "03_umap_split.png"), p2,
       width = 14, height = 7, dpi = 150)
saveRDS(obj, file.path(cfg$obj_dir, "03_pca.rds"))
