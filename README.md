# scAnnoCheck 0.2.0

How many cell labels would have to change to erase or reverse a difference in cell abundance? scAnnoCheck computes that minimum and the range of differences attainable under a specified edit budget. It compares one cell type with all other cells and gives each sample equal weight within its group.

## Installation

The core functions require R 4.1 or later and use base R. The optional Seurat interface requires SeuratObject. For a private repository, authenticate with GitHub before installing.

```r
install.packages(c("remotes", "SeuratObject"))
remotes::install_github("yihengp2/scAnnoCheck")
library(scAnnoCheck)
```

To install a local source archive, run `install.packages("scAnnoCheck_0.2.0.tar.gz", repos = NULL, type = "source")`. To try just the count-based functions from the repository root, run `source("R/core.R")`.

## Four-sample example

```r
d <- data.frame(
  sample = 1:4, group = c("C", "C", "D", "D"),
  total = c(1000, 2000, 1000, 2000), observed = c(100, 240, 180, 400)
)
d$loss <- d$observed
d$gain <- d$total - d$observed
fit <- anno_check(d, case = "D")
print(fit)
fit$plan
anno_bounds(fit, 159:161)
plot(fit, max_budget = 300)
anno_check(d, "D", cap = floor(0.02 * d$total))
```

Group D has an 8 percentage point higher mean target proportion than group C. With unrestricted changes, 160 edits can erase this difference and 161 can reverse it.

| Field | Interpretation |
| --- | --- |
| `loss`, `gain` | Number of cells that can leave or enter the target class in each sample |
| `cap` | Maximum edits per sample, in row order |
| `budget` | Integer limit across all samples, e.g. `floor(fit$total * 0.03)` |
| `effect`, `lower`, `upper` | Case minus control and attainable limits in proportion units. Multiply by 100 for percentage points. |
| `minimum`, `reversal` | Fewest edits to lose the original sign or reach the opposite sign. An unreachable threshold is `Inf`. For a zero baseline the values are 0 and `NA`. |
| `plan$change` | Signed change in target counts for one optimal solution. It does not identify which labels are incorrect. |

## Cell-level candidates

```r
d <- anno_counts(sample = c("A","A","B","B"), group = c("C","C","D","D"),
                 label = c("x","y","x","x"), target = "x",
                 candidates = list(NULL,"x","y",NULL))
anno_check(d, case = "D")
```

Each list entry supplies alternatives for one cell. An empty entry locks that cell. Omitting the entire list allows any change. A cell can always keep its original label.

## Paired Seurat example

[Rebuild the GSE164378 object and reproduce the analysis](analysis/GSE164378/README.md). The example uses the published labels and an alternative prediction from protein counts.

```r
fit <- anno_seurat(obj, label = "celltype.l1", sample = "donor", group = "time",
                   case = 7, control = 0, target = "DC", candidates = "pred", paired = TRUE)
anno_bounds(fit, c(0, 83, 84))
plot(fit, max_budget = 597)
```

![Sensitivity of 16 paired contrasts in GSE164378](analysis/GSE164378/results/overview.png)

## Assumptions and interpretation

Each edit costs one unit. Cells can change independently and sample totals stay fixed. Each endpoint is attainable, although discrete counts can leave gaps between endpoints. Different targets may reach their extrema under different assignments. The core solver does not enforce joint cluster edits.

If the true labels satisfy all constraints, the bounds contain the true sample contrast. This guarantee is conditional. It gives no population confidence level, P value or estimate of annotation accuracy.

## Reproduce the simulations

```r
source(system.file("scripts", "run.R", package = "scAnnoCheck"), encoding = "UTF-8")
```

The script writes to `results/` in the working directory and replaces files with matching names.

- **Exhaustive checks** (`oracle.csv`, seed 7103). For 500 small cases, enumerate all feasible net changes per sample. Opposing changes consume budget without changing the contrast. Check both endpoints, both thresholds and the optimal plan with absolute tolerance 1e-12.
- **Cohorts** (`simulations.csv`, seed 20261224). Each of 500 cohorts has 20 donors with 500 to 3,000 cells each. Control and case proportions are centered at 0.12 and 0.16 with Gaussian variation of SD 0.16 on the logit scale. False negative rates are 10% and 4%, and false positive rates are 1% and 4%, respectively. `truth` uses simulated true labels. `minimum_primary` refers to the primary scenario.
- **Scenarios** (`summary.csv`). The primary scenario allows all incorrect labels and about 8% of correct ones to change. Comparisons allow all edits, reduce the budget to a quarter, or permit edits to about 20% of errors and 0.5% of correct labels. Except for the reduced budget, the limit equals the known error count. The summary reports containment and mean width.
- **Examples**. `example_plan.csv`, `curve.csv` and `validation.png` describe the first cohort. `four_samples.csv` covers the example above. `sensitivity.png` illustrates the package plot method.
