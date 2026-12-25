# Paired annotation sensitivity in GSE164378

We compared eight broad cell types across two follow-up visits in eight donors. Both annotation methods gave the same direction for all 16 contrasts. When disputed cells could switch independently between methods, **7 contrasts could reverse** and 9 retained their direction.

![Day 7 dendritic cell sensitivity and donor differences](results/DC_day7.png)

## Data and quality checks

The analysis uses the 3-prime metadata and raw antibody-derived tag (ADT) counts from GSM5008738 in [GEO series GSE164378](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164378). The Seurat object contains only an ADT assay. GEO codes visits as 0, 2 and 7, while [Hao et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8238499/) describe days 0, 3 and 7. We retain the original codes and call time 2 the early follow-up.

All 161,764 barcodes were unique and matched. Matrix column sums and metadata totals correlated at 0.9991. Only 2,536 matched exactly, with a median difference of -22 counts across all cells. The reason remains unclear. We preserve the metadata totals in `geo_total` and normalize using matrix column sums. See [input checksums](results/inputs.csv) and [quality checks](results/qc.csv).

## Reproduce the analysis

Run the following in `analysis/GSE164378`. Tested with R 4.6.2 and SeuratObject 5.4.0. The first run downloads approximately 1.47 GB from GEO. Set the environment variable `SC_CACHE` to change the default cache directory, `data/`. Scripts replace matching files under `results/`.

```r
install.packages(c("SeuratObject", "remotes"))
remotes::install_github("yihengp2/scAnnoCheck")
library(scAnnoCheck)
library(SeuratObject)
source("prepare.R")
obj <- readRDS(file.path(Sys.getenv("SC_CACHE", "data"), "obj.rds"))
fit <- anno_seurat(obj, label = "celltype.l1", sample = "donor", group = "time",
                   case = 7, control = 0, target = "DC", candidates = "pred", paired = TRUE)
print(fit)
anno_bounds(fit, c(83, 84, 597))
fit$plan
plot(fit, max_budget = 597)
source("analyse.R")
source("verify_blocks.R")
source("figures.R", encoding = "UTF-8")
```

For your own object, use the corresponding metadata column names. The function only reads metadata. Pass one or more alternative label columns to `candidates`, or use `NULL` to allow unrestricted changes. Paired mode requires both visits for every donor and pools cells within each donor and visit. Caps apply separately to each donor-visit. Each cell has weight 1 divided by the product of the number of donors and the cell count for that donor-visit. Each target is analyzed separately.

## Model and validation

For each held-out donor, we excluded all visits and trained a multi-output ridge regression on the other seven donors using the eight published `celltype.l1` classes. Each of 228 features was transformed as `log1p(10000 * count / cell_total)`. The model used mean squared loss over training cells, an unpenalized intercept and a fixed ridge coefficient of 0.01. The two highest scores determine `pred` and `second`. The scores are uncalibrated. Cell-weighted agreement was 96.98%. The published labels also use protein information, so agreement cannot establish accuracy against an independent standard.

We averaged follow-up minus baseline proportions across donors. Starting from published labels, each cell could switch to its ADT prediction. The maximum relevant budget equals the number of cells with disputed target membership. In a secondary analysis, cells could switch from their first to second ADT choice under the same budget.

For each contrast, we also enumerated all 65,536 ways to choose one annotation source for each of 16 donor-visits. All 1,048,576 checks fell within the corresponding cell-level bounds. This verifies computations under these constraints. It does not establish real-world coverage, statistical significance or causality.

## Results

- [contrasts.csv](results/contrasts.csv) contains both estimates, disagreement counts, thresholds, bounds, secondary results and donor agreement counts. Effects and bounds are proportions. `minimum_pct` is a percentage. `Inf` indicates no feasible solution.
- [blocks.csv](results/blocks.csv) summarizes whole-sample switches. `changed` counts combinations that lose the original direction. `block_minimum` counts the fewest target membership edits among such combinations. Combination counts do not estimate probabilities.
- The scripts also generate `labels.csv`, `counts.csv`, `paired.csv`, `plans.csv` and `curves.csv` for individual labels, sample counts, paired differences, example optimal plans and plotting data. `confusion.csv` and `agreement.csv` compare the two sources.
