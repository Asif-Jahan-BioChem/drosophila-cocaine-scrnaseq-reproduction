# 09_figures.R : DEG heatmaps (like Fig 3A/B) and DEGs per cluster by sex

source("config/config.R")
library(ggplot2)

rd <- function(label) read.csv(file.path(cfg$tab_dir, paste0("06_de_", label, ".csv")))
sig <- function(d, lfc) d[d$p_val_adj < cfg$de$p_adj & abs(d$avg_log2FC) > lfc, ]

## Part A: heatmaps of strong DEGs, one per sex
for (label in c("male", "female")) {
  d <- sig(rd(label), cfg$de$logfc_strong)
  d$direction <- ifelse(d$avg_log2FC > 0, "Up in cocaine", "Down in cocaine")
  first_cl <- tapply(as.integer(d$cluster), d$gene, min)
  d$gene <- factor(d$gene, levels = names(sort(first_cl)))
  d$cluster <- factor(d$cluster, levels = rev(sort(unique(as.integer(d$cluster)))))
  p <- ggplot(d, aes(gene, cluster, fill = direction)) +
    geom_tile(colour = "grey85") +
    scale_fill_manual(values = c("Up in cocaine" = "#d6008f",
                                 "Down in cocaine" = "#00b7c3")) +
    labs(x = NULL, y = "Cluster", fill = NULL,
         title = paste(label, ": strong DEGs (|ln FC| > 1, adj. p < 0.05)")) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6))
  ggsave(file.path(cfg$fig_dir, paste0("09_heatmap_", label, ".png")), p,
         width = max(6, 0.2 * nlevels(d$gene) + 2), height = 6, dpi = 150)
  cat(label, ": genes =", nlevels(d$gene), "\n")
}

## Part B: DEGs per cluster, male vs female
counts <- do.call(rbind, lapply(c("male", "female"), function(label) {
  d <- sig(rd(label), cfg$de$logfc_venn)
  data.frame(sex = label, table(cluster = d$cluster))
}))
counts$cluster <- factor(counts$cluster, levels = sort(unique(as.integer(as.character(counts$cluster)))))
p2 <- ggplot(counts, aes(cluster, Freq, fill = sex)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c(male = "#3b6fb6", female = "#e0603c")) +
  labs(y = "DEGs (|ln FC| > 0.5, adj. p < 0.05)", x = "Cluster") +
  theme_minimal()
ggsave(file.path(cfg$fig_dir, "09_degs_per_cluster.png"), p2,
       width = 10, height = 5, dpi = 150)
