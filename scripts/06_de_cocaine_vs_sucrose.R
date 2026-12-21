# 06_de_cocaine_vs_sucrose.R : per-cluster MAST (combined, male, female)

## Part A: load
source("config/config.R")
library(Seurat)
set.seed(cfg$seed)
obj <- readRDS(file.path(cfg$obj_dir, "04_clustered.rds"))
DefaultAssay(obj) <- "RNA"
obj[["SCT"]] <- NULL          # frees memory; the saved file is unchanged
obj <- JoinLayers(obj)
gc()

## Part B: function
run_de <- function(x, label) {
  res <- lapply(levels(Idents(x)), function(cl) {
    message(label, ": cluster ", cl)
    r <- tryCatch(
      FindMarkers(x, ident.1 = "Cocaine", ident.2 = "Sucrose",
                  group.by = "treatment", subset.ident = cl,
                  test.use = cfg$de$test,
                  logfc.threshold = 0.25, min.pct = 0.1),
      error = function(e) { message("skipped: ", conditionMessage(e)); NULL })
    if (is.null(r) || nrow(r) == 0) return(NULL)
    cbind(analysis = label, cluster = cl, gene = rownames(r), r)
  })
  out <- do.call(rbind, res)
  write.csv(out, file.path(cfg$tab_dir, paste0("06_de_", label, ".csv")),
            row.names = FALSE)
  out
}

## Part C: run
combined <- run_de(obj, "combined")
male     <- run_de(subset(obj, subset = sex == "Male"), "male")
female   <- run_de(subset(obj, subset = sex == "Female"), "female")

## Part D: count significant genes
count_deg <- function(d, lfc) {
  length(unique(d$gene[d$p_val_adj < cfg$de$p_adj & abs(d$avg_log2FC) > lfc]))
}
res <- list(combined = combined, male = male, female = female)
data.frame(analysis = names(res),
           logFC_0.5 = sapply(res, count_deg, lfc = cfg$de$logfc_venn),
           logFC_1   = sapply(res, count_deg, lfc = cfg$de$logfc_strong))
