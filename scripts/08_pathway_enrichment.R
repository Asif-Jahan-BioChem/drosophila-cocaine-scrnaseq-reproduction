# 08_pathway_enrichment.R : GO and Reactome for male-only, female-only, shared

## Part A: load (enrichment-only session: never load Seurat here)
.libPaths(c(path.expand("~/R/enrich-lib"), .libPaths()))
source("config/config.R")
library(clusterProfiler)
library(org.Dm.eg.db)
ov <- read.csv(file.path(cfg$tab_dir, "07_male_female_overlap.csv"))
universe <- readLines(file.path(cfg$tab_dir, "08_gene_universe.txt"))
groups <- split(ov$gene, ov$group)
lengths(groups)

## Part B: GO biological process
go <- lapply(names(groups), function(g) {
  r <- enrichGO(groups[[g]], OrgDb = org.Dm.eg.db, keyType = "SYMBOL",
                ont = "BP", universe = universe,
                pAdjustMethod = "BH", qvalueCutoff = 0.05)
  if (!is.null(r) && nrow(as.data.frame(r)) > 0) {
    write.csv(as.data.frame(r),
              file.path(cfg$tab_dir, paste0("08_go_", g, ".csv")),
              row.names = FALSE)
  }
  r
})
names(go) <- names(groups)
sapply(go, function(r) if (is.null(r)) 0 else nrow(as.data.frame(r)))
for (g in names(go))
  if (!is.null(go[[g]]) && nrow(as.data.frame(go[[g]])) > 0) {
    cat("\n", g, "\n")
    print(head(as.data.frame(go[[g]])[, c("Description", "p.adjust")], 5))
  }

## Part C: Reactome
conv <- bitr(universe, "SYMBOL", "ENTREZID", OrgDb = org.Dm.eg.db)
rea <- lapply(names(groups), function(g) {
  ids <- conv$ENTREZID[conv$SYMBOL %in% groups[[g]]]
  tryCatch(ReactomePA::enrichPathway(ids, organism = "fly",
                                     universe = conv$ENTREZID, pvalueCutoff = 0.05),
           error = function(e) NULL)
})
names(rea) <- names(groups)
sapply(rea, function(r) if (is.null(r)) 0 else nrow(as.data.frame(r)))
