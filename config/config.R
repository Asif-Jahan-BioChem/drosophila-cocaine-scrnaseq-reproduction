# Central settings. Run scripts from the project root.
cfg <- list(
  raw_dir = "data/raw",
  obj_dir = "results/objects",
  tab_dir = "results/tables",
  fig_dir = "results/figures",
  seed = 42,

  qc = list(
    min_cells_per_gene = 5,
    min_features = 300,
    max_features = 2500,
    mito_pattern = "^mt:",
    ribo_pattern = "^Rp[SL]",
    max_percent_mt = 10   # our addition, from test-run QC
  ),

  norm = list(scale_factor = 1e4),
  n_pcs = 30,             # chosen from test-run elbow plot
  cluster = list(resolution = 0.8),

  markers = list(min_pct = 0.25, logfc = 0.5 / log(2), p_adj = 0.05),
  de = list(test = "MAST", logfc_strong = 1.0 / log(2), logfc_venn = 0.5 / log(2), p_adj = 0.05),

  # NA = all cells; e.g. 3000 per sample for test runs on this laptop
  downsample_per_sample = NA
)

for (d in c(cfg$obj_dir, cfg$tab_dir, cfg$fig_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
