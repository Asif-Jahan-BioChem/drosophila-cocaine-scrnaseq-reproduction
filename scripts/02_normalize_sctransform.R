# 02_normalize_sctransform.R : LogNormalize, then SCTransform

## Part A: load filtered cells
source("config/config.R")
library(Seurat)
set.seed(cfg$seed)
options(future.globals.maxSize = 2 * 1024^3)
obj <- readRDS(file.path(cfg$obj_dir, "01_filtered.rds"))
dim(obj)

## Part B: LogNormalize
obj <- NormalizeData(obj, scale.factor = cfg$norm$scale_factor)
obj <- FindVariableFeatures(obj, nfeatures = 2000)
head(VariableFeatures(obj), 10)

## Part C: SCTransform, sample by sample
obj[["RNA"]] <- split(obj[["RNA"]], f = obj$sample)
obj <- SCTransform(obj, vars.to.regress = "percent.mt",
                   conserve.memory = TRUE, verbose = TRUE)
gc()

## Part D: check and save
Assays(obj)
DefaultAssay(obj)
length(VariableFeatures(obj))
saveRDS(obj, file.path(cfg$obj_dir, "02_sct.rds"))
