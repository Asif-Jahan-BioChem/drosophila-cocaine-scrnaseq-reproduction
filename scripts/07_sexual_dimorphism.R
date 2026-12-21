# 07_sexual_dimorphism.R : which cocaine-responsive genes differ by sex?

## Part A: load
source("config/config.R")
sig_genes <- function(file, p_col, lfc_col) {
  d <- read.csv(file.path(cfg$tab_dir, file))
  keep <- which(d[[p_col]] < cfg$de$p_adj &
                  abs(d[[lfc_col]]) > cfg$de$logfc_venn)
  unique(d$gene[keep])
}

## Part B: overlap (MAST)
male   <- sig_genes("06_de_male.csv",   "p_val_adj", "avg_log2FC")
female <- sig_genes("06_de_female.csv", "p_val_adj", "avg_log2FC")
groups <- list(male_only   = setdiff(male, female),
               female_only = setdiff(female, male),
               shared      = intersect(male, female))
lengths(groups)

## Part C: save and view shared genes
out <- data.frame(group = rep(names(groups), lengths(groups)),
                  gene = unlist(groups, use.names = FALSE))
write.csv(out, file.path(cfg$tab_dir, "07_male_female_overlap.csv"),
          row.names = FALSE)
head(sort(groups$shared), 40)
