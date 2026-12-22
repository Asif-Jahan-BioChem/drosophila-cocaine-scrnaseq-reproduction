# 06b_pseudobulk_deseq2.R : compare samples, not cells

## Part A: load
source("config/config.R")
library(Seurat)
if (!requireNamespace("DESeq2", quietly = TRUE))
  BiocManager::install("DESeq2", update = FALSE, ask = FALSE)
library(DESeq2)
obj <- readRDS(file.path(cfg$obj_dir, "04_clustered.rds"))
obj <- JoinLayers(obj, assay = "RNA")
counts <- LayerData(obj, assay = "RNA", layer = "counts")
cluster <- Idents(obj)
sample <- obj$sample
rm(obj); gc()

## Part B: function
run_pb <- function(cl, sex_keep, label) {
  s <- sort(unique(sample))
  if (!is.null(sex_keep)) s <- s[startsWith(s, sex_keep)]
  cells <- lapply(s, function(i) which(cluster == cl & sample == i))
  if (any(lengths(cells) < 10)) return(NULL)   # too few cells
  pb <- sapply(cells, function(k) Matrix::rowSums(counts[, k, drop = FALSE]))
  colnames(pb) <- s
  pb <- pb[rowSums(pb) >= 10, ]
  info <- do.call(rbind, strsplit(s, "_"))
  meta <- data.frame(sex = info[, 1], row.names = s,
                     treatment = factor(info[, 2], levels = c("Sucrose", "Cocaine")))
  design <- if (is.null(sex_keep)) ~ sex + treatment else ~ treatment
  dds <- DESeq(DESeqDataSetFromMatrix(pb, meta, design), quiet = TRUE)
  r <- as.data.frame(results(dds,
                             contrast = c("treatment", "Cocaine", "Sucrose")))
  cbind(analysis = label, cluster = cl, gene = rownames(r), r)
}

## Part C: run and count
runs <- list(combined = NULL, male = "Male", female = "Female")
for (label in names(runs)) {
  out <- do.call(rbind, lapply(levels(cluster), run_pb,
                               sex_keep = runs[[label]], label = label))
  write.csv(out, file.path(cfg$tab_dir, paste0("06b_pb_", label, ".csv")),
            row.names = FALSE)
  sig <- out[which(out$padj < 0.05 & abs(out$log2FoldChange) > cfg$de$logfc_venn), ]
  cat(label, ": clusters tested =", length(unique(out$cluster)),
      "| unique DEGs =", length(unique(sig$gene)), "\n")
}
