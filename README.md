# Drosophila brain on cocaine at single-cell resolution: a reproduction

Independent reproduction of Baker et al. (2021), Genome Research 31:1927-1937
([doi:10.1101/gr.268037.120](https://doi.org/10.1101/gr.268037.120)),
using Seurat on GEO dataset GSE152495 (8 libraries: sex x treatment x 2 replicates).

Course project: BMP 03.

## Status
- [x] 01 Load data and QC
- [x] 02 Normalisation, PCA, UMAP, clustering
- [x] 03 Markers and cluster annotation
- [x] 04 Differential expression
- [x] 05 Sexual dimorphism comparison
- [x] 06 Pathway enrichment

## Paper vs. this reproduction
| Metric | Paper | This repo |
|---|---|---|
| Cells after QC | 86,224 | TBD |
| Clusters (res 0.8) | 36 | TBD |
| DEGs, males | 691 | TBD |
| DEGs, females | 322 | TBD |

## Data
Raw data is not stored here. Download GSE152495 from GEO and place each
sample folder under `data/raw/`.

## Author
Asif Jahan ([@Asif-Jahan-BioChem](https://github.com/Asif-Jahan-BioChem))

## License
MIT, see [LICENSE](LICENSE).

## Running the enrichment step
Script 08 needs ggplot2 >= 4.0, while the Seurat scripts (01-07) need
ggplot2 3.5.2. Script 08 therefore uses a second library, `~/R/enrich-lib`
(see Part E of `scripts/00_setup_environment.R`). Run 08 in a fresh R
session without loading Seurat.

## Notes on this version
The pipeline (scripts 01-09) was run end to end on a subset of 3,000 cells
per sample because of limited laptop memory (7.6 GB RAM). Results from this
subset are not directly comparable with the paper's numbers, so the table
above is still to be filled in from a full-data run.

Differences from the paper: samples are not integrated; DE uses MAST on
log-normalised RNA values rather than SCT residuals; a pseudobulk DESeq2
check (script 06b) was added; fold-change cutoffs are in natural-log units
as in the paper.

## Results preview (test run: 3,000 cells per sample)
These figures come from the downsampled run described above and are not
comparable with the paper's numbers.

**UMAP coloured by sample**

![UMAP by sample](results/figures/03_umap_by_sample.png)

**Clusters at resolution 0.8 (31 clusters)**

![Clusters](results/figures/04_umap_clusters.png)

**Known marker genes per cluster**

![Marker dot plot](results/figures/05_dotplot_known.png)

**Strong DEGs after cocaine (|ln FC| > 1), males and females**

![Male heatmap](results/figures/09_heatmap_male.png)
![Female heatmap](results/figures/09_heatmap_female.png)

**DEGs per cluster, males vs females**

![DEGs per cluster](results/figures/09_degs_per_cluster.png)

Note: Female_Cocaine_2 has higher mitochondrial % and sequencing depth than
the other female samples, so the female results should be treated with caution.
