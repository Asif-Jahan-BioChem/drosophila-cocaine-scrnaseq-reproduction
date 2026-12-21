# 01_load_and_qc.R : load 8 samples and inspect QC

## Part A: setup
source("config/config.R")
library(Seurat)
library(ggplot2)
set.seed(cfg$seed)
samples <- list.files(cfg$raw_dir)
samples

## Part B: read each sample
objs <- lapply(samples, function(s) {
  o <- CreateSeuratObject(Read10X(file.path(cfg$raw_dir, s)), project = s)
  n <- cfg$downsample_per_sample
  if (!is.na(n)) o <- o[, sample(ncol(o), min(n, ncol(o)))]
  info <- strsplit(s, "_")[[1]]
  o$sample <- s
  o$sex <- info[1]
  o$treatment <- info[2]
  o
})

## Part C: merge and remove rarely detected genes
obj <- merge(objs[[1]], y = objs[-1], add.cell.ids = samples)
obj <- JoinLayers(obj)
rm(objs); gc()
n_cells <- Matrix::rowSums(LayerData(obj, layer = "counts") > 0)
obj <- subset(obj, features = names(n_cells)[n_cells >= cfg$qc$min_cells_per_gene])
dim(obj)
table(obj$sample)

## Part D: QC metrics and plot
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = cfg$qc$mito_pattern)
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = cfg$qc$ribo_pattern)
p <- VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA",
                               "percent.mt", "percent.ribo"),
             group.by = "sample", pt.size = 0, ncol = 2)
ggsave(file.path(cfg$fig_dir, "01_qc_violin_prefilter.png"), p,
       width = 12, height = 9, dpi = 150)
p
summary(obj@meta.data[, c("nFeature_RNA", "percent.mt", "percent.ribo")])

## Part E: save checkpoint
saveRDS(obj, file.path(cfg$obj_dir, "01_merged_unfiltered.rds"))


## Part F: how many cells would each cutoff remove?
aggregate(cbind(low_genes  = nFeature_RNA < 300,
                high_genes = nFeature_RNA > 2500,
                mt_over_5  = percent.mt > 5,
                mt_over_10 = percent.mt > 10,
                mt_over_20 = percent.mt > 20) ~ sample,
          data = obj@meta.data, FUN = sum)

## Part G: filter cells and save
source("config/config.R")   # reload the new cutoff
before <- table(obj$sample)
obj <- subset(obj, subset = nFeature_RNA >= cfg$qc$min_features &
                nFeature_RNA <= cfg$qc$max_features &
                percent.mt <= cfg$qc$max_percent_mt)
after <- table(obj$sample)
data.frame(sample = names(before), before = as.vector(before),
           after = as.vector(after[names(before)]))
dim(obj)
saveRDS(obj, file.path(cfg$obj_dir, "01_filtered.rds"))
