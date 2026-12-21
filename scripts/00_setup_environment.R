# 00_setup_environment.R : install missing packages (R 4.3.3)

## Part A: package source
codename <- sub("VERSION_CODENAME=", "",
                grep("^VERSION_CODENAME=", readLines("/etc/os-release"), value = TRUE))
options(
  repos = c(CRAN = sprintf(
    "https://packagemanager.posit.co/cran/__linux__/%s/2024-04-20", codename)),
  HTTPUserAgent = sprintf("R/%s R (%s)", getRversion(),
                          paste(getRversion(), R.version$platform, R.version$arch, R.version$os)),
  timeout = 1200, Ncpus = 2
)

## Part B: CRAN packages
need <- function(p) p[!p %in% rownames(installed.packages())]
install.packages(need(c("Seurat", "SeuratObject", "sctransform", "renv")))

## Part C: Bioconductor packages
BiocManager::install(need(c("glmGamPoi", "MAST", "ReactomePA", "org.Dm.eg.db")),
                     update = FALSE, ask = FALSE)

## Part C2: this Seurat setup needs ggplot2 3.5.2 (not 4.x)
install.packages("ggplot2", repos = sprintf(
  "https://packagemanager.posit.co/cran/__linux__/%s/2025-06-01", codename))

## Part D: check
pkgs <- c("Seurat", "SeuratObject", "sctransform", "glmGamPoi", "MAST",
          "ReactomePA", "org.Dm.eg.db", "renv")
sapply(pkgs, requireNamespace, quietly = TRUE)

## Part E: separate library for script 08 (needs ggplot2 >= 4.0)
## Run this in a fresh R session where Seurat has NOT been loaded.
dir.create("~/R/enrich-lib", recursive = TRUE, showWarnings = FALSE)
install.packages("ggplot2", lib = path.expand("~/R/enrich-lib"),
  repos = "https://packagemanager.posit.co/cran/__linux__/noble/latest")
